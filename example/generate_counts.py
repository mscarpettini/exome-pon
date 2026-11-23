"""Regenerate the fictional example inputs using only the Python standard library."""

from math import cos, pi, sin
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    n = 50
    query = [
        round(90 + 22 * sin(2 * pi * 8 * i / n) + 17 * cos(2 * pi * 13 * i / n)
              + 7 * cos(2 * pi * 3 * i / n))
        for i in range(n)
    ]
    samples = {
        "QUERY": query,
        "CLOSE": [v + (9 * i % 17) - 8 for i, v in enumerate(query)],
        "SHIFT": query[-3:] + query[:-3],
        "OTHER": [round(60 + 15 * sin(2 * pi * 11 * i / n)) for i in range(n)],
    }
    for sample, values in samples.items():
        lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr2\tLN:50000",
                 "@SQ\tSN:chr10\tLN:60000", f"@RG\tID:{sample}\tSM:{sample}",
                 "CONTIG\tSTART\tEND\tCOUNT"]
        for i, count in enumerate(values):
            contig = "chr2" if i < n // 2 else "chr10"
            start = 1 + (i % (n // 2)) * 100
            lines.append(f"{contig}\t{start}\t{start + 49}\t{count}")
        (root / "counts" / f"{sample}.counts.tsv").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
