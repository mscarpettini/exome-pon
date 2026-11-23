import csv
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

from exome_pon import panel
from exome_pon.counts import read_counts
from exome_pon.methods import bootstrap_counts


EXAMPLE = Path(__file__).resolve().parents[1] / "example"
QUERY = EXAMPLE / "counts/QUERY.counts.tsv"
EXPECTED = json.loads((EXAMPLE / "expected.json").read_text())


def ranked(tmp_path, metric="fft_corr_mid"):
    path = tmp_path / f"{metric}.tsv"
    panel.select(QUERY, EXAMPLE / "controls.tsv", 2, metric, path)
    return path


def read_table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.parametrize("metric,expected", [("fft_corr_mid", "spectral_order"), ("pearson", "pearson_order")])
def test_rank_matches_thesis_and_excludes_query(tmp_path, metric, expected):
    rows = read_table(ranked(tmp_path, metric))
    assert [row["sample_id"] for row in rows] == EXPECTED[expected]
    assert [row["selected"] for row in rows] == ["1", "1", "0"]
    for row in rows:
        assert row["query_id"] == "QUERY"
        assert row["metric"] == metric
        assert (tmp_path / row["path"]).is_file()
        for score, value in EXPECTED["scores"][row["sample_id"]].items():
            assert float(row[score]) == pytest.approx(value, abs=1e-12, rel=0)


def test_enrich_matches_thesis_and_preserves_dictionary_and_grid(tmp_path):
    ranking = ranked(tmp_path)
    out = tmp_path / "elsewhere" / "run"
    panel.enrich(ranking, 2, 10, 2026, out)
    run = json.loads((out / "manifest.json").read_text())
    assert [d["sample_id"] for d in run["donors"]] == ["SHIFT", "CLOSE"]
    assert all((out / d["path"]).is_file() for d in run["donors"])
    assert (out / run["panel"]).resolve() == ranking
    assert (run["query_id"], run["draws"], run["seed"], run["n_synthetic"]) == ("QUERY", 10, 2026, 2)
    assert run["version"] and run["numpy_version"]
    template = read_counts(QUERY)
    for item in run["synthetic"]:
        sample = read_counts(out / item["path"])
        assert sample.sample == item["sample_id"]
        assert sample.sq_lines == template.sq_lines
        assert sample.intervals == template.intervals
        assert sample.values.tolist() == EXPECTED["counts"][sample.sample]
        assert (out / item["path"]).read_text().splitlines()[-1].split("\t")[-1].isdigit()
    other = tmp_path / "repeat"
    panel.enrich(ranking, 2, 10, 2026, other)
    for item in run["synthetic"]:
        assert (other / item["path"]).read_bytes() == (out / item["path"]).read_bytes()
    with pytest.raises(FileExistsError):
        panel.enrich(ranking, 1, 5, 0, out)


def make_candidate(tmp_path, sample, body):
    path = tmp_path / f"{sample}.tsv"
    path.write_text(
        f"@SQ\tSN:chr2\tLN:50000\n@SQ\tSN:chr10\tLN:60000\n@RG\tID:{sample}\tSM:{sample}\n"
        + "CONTIG\tSTART\tEND\tCOUNT\n" + "\n".join(body) + "\n"
    )
    return path


@pytest.mark.parametrize("body,reason", [
    (["chr2\t1\t50\t3"], "interval grid"),
    (["chr2\t1\t50\t3", "chr2\t1\t50\t4"], "duplicate"),
    (["chr2\t101\t150\t2", "chr2\t1\t50\t2"], "out-of-order"),
    (["chr2\t1\t50\t2", "chr2\t50\t100\t2"], "overlapping"),
    (["chr2\tbad\t50\t3"], "invalid number"),
    (["chr2\t0\t50\t3"], "invalid interval"),
    (["chr2\t1\t50\t-1"], "invalid count"),
    (["chr2\t1\t50\tnan"], "invalid count"),
])
def test_bad_controls_never_write_a_ranking(tmp_path, body, reason):
    make_candidate(tmp_path, "BAD", body)
    manifest = tmp_path / "controls.tsv"
    manifest.write_text("sample_id\tpath\nBAD\tBAD.tsv\n")
    out = tmp_path / "rank.tsv"
    with pytest.raises(ValueError, match=reason):
        panel.select(QUERY, manifest, 1, "pearson", out)
    assert not out.exists()


def test_dictionary_mismatch_and_sample_alias(tmp_path):
    other = tmp_path / "copy.tsv"
    other.write_text(QUERY.read_text().replace("SM:QUERY", "SM:COPY").replace("LN:60000", "LN:60001"))
    manifest = tmp_path / "controls.tsv"
    manifest.write_text("sample_id\tpath\nCOPY\tcopy.tsv\n")
    with pytest.raises(ValueError, match="dictionary differs"):
        panel.select(QUERY, manifest, 1, "pearson", tmp_path / "rank.tsv")
    manifest.write_text(f"sample_id\tpath\nALIAS\t{QUERY}\n")
    with pytest.raises(ValueError, match="manifest ID"):
        panel.select(QUERY, manifest, 1, "pearson", tmp_path / "rank.tsv")


def test_short_panel_allows_pearson_and_retains_unused_contigs(tmp_path):
    rows = ["chr2\t1\t50\t2", "chr2\t101\t150\t8"]
    case = make_candidate(tmp_path, "CASE", rows)
    make_candidate(tmp_path, "DONOR", rows)
    controls = tmp_path / "controls.tsv"
    controls.write_text("sample_id\tpath\nDONOR\tDONOR.tsv\n")
    ranking = tmp_path / "rank.tsv"
    panel.select(case, controls, 1, "pearson", ranking)
    assert read_table(ranking)[0]["fft_corr_mid"] == "NA"
    out = tmp_path / "enriched"
    panel.enrich(ranking, 1, 3, 0, out)
    copy = read_counts(out / "BOOTSTRAP_000.counts.tsv")
    assert copy.values.tolist() == [2, 8]
    assert copy.contigs == {"chr2": 50000, "chr10": 60000}
    with pytest.raises(ValueError, match="only 0"):
        panel.select(case, controls, 1, "fft_corr_mid", tmp_path / "spectral.tsv")
    with controls.open("a") as handle:
        handle.write("DONOR\tDONOR.tsv\n")
    with pytest.raises(ValueError, match="duplicate sample_id"):
        panel.select(case, controls, 1, "pearson", tmp_path / "duplicate.tsv")


def test_undefined_scores_and_stable_ties(tmp_path):
    lines = [line for line in QUERY.read_text().splitlines() if line.startswith("chr")]
    for sample in ("B", "A"):
        make_candidate(tmp_path, sample, lines)
    make_candidate(tmp_path, "FLAT", [line.rsplit("\t", 1)[0] + "\t42" for line in lines])
    controls = tmp_path / "c.tsv"
    controls.write_text("sample_id\tpath\nFLAT\tFLAT.tsv\nB\tB.tsv\nA\tA.tsv\n")
    out = tmp_path / "rank.tsv"
    panel.select(QUERY, controls, 1, "fft_corr_mid", out)
    rows = read_table(out)
    assert [r["sample_id"] for r in rows] == ["A", "B", "FLAT"]
    assert rows[-1]["fft_corr_mid"] == rows[-1]["pearson"] == "NA"
    assert [r["selected"] for r in rows] == ["1", "0", "0"]
    with pytest.raises(ValueError, match="only 2"):
        panel.select(QUERY, controls, 3, "fft_corr_mid", tmp_path / "new")
    before = out.read_bytes()
    with pytest.raises(FileExistsError):
        panel.select(QUERY, controls, 2, "pearson", out)
    assert out.read_bytes() == before


def test_even_rounding_and_independent_draws_across_chunks():
    donors = np.tile([[2.5, 3.5], [6.5, 9.5], [12.5, 7.5]], (1, 6000))
    order = np.arange(donors.shape[1])[::-1]
    rng = np.random.default_rng(92)
    expected = np.empty(donors.shape[1])
    for i in order:
        sampled = rng.choice(donors[:, i], size=7, replace=True)
        expected[i] = np.rint(np.sum(sampled / 7))
    assert np.array_equal(bootstrap_counts(donors, order, 7, 92), expected)
    assert bootstrap_counts(donors[:1, :2], np.arange(2), 1, 7).tolist() == [2, 4]


def test_enrich_rejects_query_and_cleans_up_interrupted_run(tmp_path, monkeypatch):
    ranking = ranked(tmp_path)
    edited = tmp_path / "edited.tsv"
    edited.write_text(ranking.read_text().replace("\tQUERY\t", "\tSHIFT\t"))
    out = tmp_path / "new"
    with pytest.raises(ValueError, match="cannot be a donor"):
        panel.enrich(edited, 2, 10, 0, out)

    original = panel.write_counts

    def interrupt_second(path, sample, template, values):
        if sample == "BOOTSTRAP_001":
            raise OSError("interrupted")
        original(path, sample, template, values)

    monkeypatch.setattr(panel, "write_counts", interrupt_second)
    with pytest.raises(OSError, match="interrupted"):
        panel.enrich(ranking, 2, 10, 0, out)
    assert not out.exists()


def test_cli_gives_actionable_error(tmp_path):
    result = subprocess.run(["exome-pon", "select", "--query", str(QUERY), "--controls",
                             str(EXAMPLE / "controls.tsv"), "--k", "4", "--out", str(tmp_path / "rank")],
                            text=True, capture_output=True)
    assert result.returncode == 2
    assert "only 3 have a defined" in result.stderr
    assert "Traceback" not in result.stderr
