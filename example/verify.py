"""Compare demo outputs with values computed by the original thesis programs."""

import csv
import json
import math
import sys
from pathlib import Path


def check(condition, message):
    if not condition:
        raise SystemExit(f"Demo verification failed: {message}")


def main(out):
    expected = json.loads(Path(__file__).with_name("expected.json").read_text())
    for metric, key in [("fft_corr_mid", "spectral_order"), ("pearson", "pearson_order")]:
        with (out / f"{metric}.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        order = [row["sample_id"] for row in rows]
        check(order == expected[key], f"{metric} ranking")
        check([r["sample_id"] for r in rows if r["selected"] == "1"] == order[:2], "top two")
        for row in rows:
            sample = row["sample_id"]
            for score, value in expected["scores"][sample].items():
                check(math.isclose(float(row[score]), value, rel_tol=0, abs_tol=1e-12), f"{sample}/{score}")
        print(f"{metric}: {' > '.join(order)}")

    root = out / "enriched"
    run = json.loads((root / "manifest.json").read_text())
    check([d["sample_id"] for d in run["donors"]] == expected["spectral_order"][:2], "donors")
    check([s["sample_id"] for s in run["synthetic"]] == list(expected["counts"]), "synthetic IDs")
    for item in run["synthetic"]:
        with (root / item["path"]).open() as handle:
            table = csv.DictReader((line for line in handle if not line.startswith("@")), delimiter="\t")
            values = [int(row["COUNT"]) for row in table]
        check(values == expected["counts"][item["sample_id"]], item["sample_id"])
    print(f"Both rankings and all 100 synthetic counts match the reference. Outputs: {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
