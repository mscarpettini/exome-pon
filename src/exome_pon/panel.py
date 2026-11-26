"""Select a panel from count files and generate reproducible synthetic profiles."""

import csv
import json
import math
import os
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .counts import read_counts, write_counts
from .methods import bootstrap_counts, correlation, spectral_profile


def manifest_rows(path: Path, required: tuple[str, ...]):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required).issubset(fields):
            raise ValueError(f"{path}: expected distinct columns including {', '.join(required)}")
        seen = set()
        for row in reader:
            if None in row or not all(row.get(field) for field in required):
                raise ValueError(f"{path}: incomplete or malformed row {reader.line_num}")
            sample = row["sample_id"]
            if sample in seen:
                raise ValueError(f"{path}: duplicate sample_id {sample}")
            seen.add(sample)
            yield row, (path.parent / row["path"]).resolve()


def load_named(sample, path):
    counts = read_counts(path)
    if counts.sample != sample:
        raise ValueError(f"{path}: @RG SM {counts.sample!r} differs from manifest ID {sample!r}")
    return counts


def select(query: Path, controls: Path, k: int, metric: str, out: Path) -> None:
    """Rank controls against a query count TSV and write a new ranking TSV.

    Read candidates from the controls manifest and exclude the query sample ID.
    Report both correlations and mark the top k by the chosen metric
    (fft_corr_mid or pearson). Ties are ordered by ascending sample ID.
    Undefined scores appear as NA. A candidate needs a defined score for the
    chosen metric to qualify.

    Raise ValueError for invalid inputs, incompatible grids or too few eligible
    controls, and FileExistsError if the output path already exists.
    """
    if k < 1:
        raise ValueError("k must be positive")
    case = read_counts(query)
    spectrum = spectral_profile(case.values)
    rows = []
    for row, path in manifest_rows(controls, ("sample_id", "path")):
        candidate = load_named(row["sample_id"], path)
        if candidate.sample == case.sample:
            continue
        case.check_grid(candidate, path)
        rows.append({
            "sample_id": candidate.sample, "path": os.path.relpath(path, out.parent),
            "query_id": case.sample,
            "fft_corr_mid": correlation(spectrum, spectral_profile(candidate.values)),
            "pearson": correlation(case.values, candidate.values),
        })
    valid = sum(math.isfinite(row[metric]) for row in rows)
    if valid < k:
        raise ValueError(f"requested {k} controls but only {valid} have a defined {metric} score")
    rows.sort(key=lambda row: (-row[metric] if math.isfinite(row[metric]) else math.inf,
                               row["sample_id"]))
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        table = Path(tmp) / "ranking.tsv"
        with table.open("w", encoding="utf-8", newline="") as handle:
            fields = ["sample_id", "path", "query_id", "fft_corr_mid", "pearson", "metric", "selected"]
            writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for i, row in enumerate(rows):
                for score in ("fft_corr_mid", "pearson"):
                    if not math.isfinite(row[score]):
                        row[score] = "NA"
                writer.writerow({**row, "metric": metric, "selected": int(i < k)})
        os.link(table, out)  # Atomically publish a complete file and protect existing results.


def enrich(panel: Path, number: int, draws: int, seed: int, out: Path) -> None:
    """Write bootstrap profiles and a run manifest to a new output directory.

    Use rows marked selected=1 in a single query's ranking TSV, in row order.
    For each of the ``number`` profiles, sample ``draws`` donor counts per
    interval. The run seed determines each profile's seed. The manifest
    records donors, output files, seeds, parameters and software versions.

    Raise ValueError for an invalid panel or sampling parameters, including
    a query among the donors or incompatible donor grids. An existing output
    directory raises FileExistsError.
    """
    if min(number, draws) < 1 or seed < 0:
        raise ValueError("number and draws must be positive and seed must be nonnegative")
    if out.exists():
        raise FileExistsError(f"output already exists: {out}")

    template = None
    vectors = []
    donors = []
    queries = set()
    sample_ids = set()
    for row, path in manifest_rows(panel, ("sample_id", "path", "query_id", "selected")):
        sample = row["sample_id"]
        sample_ids.add(sample)
        queries.add(row["query_id"])
        if row["selected"] not in {"0", "1"}:
            raise ValueError(f"{panel}: selected must be 0 or 1")
        if row["selected"] == "1":
            if sample == row["query_id"]:
                raise ValueError(f"{panel}: query {sample} cannot be a donor")
            counts = load_named(sample, path)
            if template is None:
                template = counts
            else:
                template.check_grid(counts, path)
            vectors.append(counts.values)
            donors.append({"sample_id": sample, "path": os.path.relpath(path, out)})
    if template is None or len(queries) != 1:
        raise ValueError(f"{panel}: expected selected donors for exactly one query")
    ids = [f"BOOTSTRAP_{i:03d}" for i in range(number)]
    if set(ids) & (queries | sample_ids):
        raise ValueError("a generated sample ID collides with an input ID")

    donor_matrix = np.stack(vectors)
    # The thesis draws in lexical contig order (chr10 before chr2). Changing
    # that order would assign the same seeded draws to different intervals.
    order = np.asarray(sorted(range(len(template.intervals)), key=template.intervals.__getitem__))
    rng = np.random.default_rng(seed)
    run = {
        "version": version("exome-pon"), "numpy_version": np.__version__,
        "query_id": queries.pop(), "panel": os.path.relpath(panel, out),
        "seed": seed, "draws": draws, "n_synthetic": number, "donors": donors, "synthetic": [],
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        staged = Path(tmp) / "run"
        staged.mkdir()
        for sample in ids:
            child_seed = int(rng.integers(0, 2**31 - 1))
            values = bootstrap_counts(donor_matrix, order, draws, child_seed)
            filename = f"{sample}.counts.tsv"
            write_counts(staged / filename, sample, template, values)
            run["synthetic"].append({"sample_id": sample, "path": filename, "seed": child_seed})
        (staged / "manifest.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
        staged.rename(out)
