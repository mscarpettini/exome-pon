"""Read aligned, GATK-style interval counts and preserve their sequence dictionary."""

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Counts:
    """One sample's counts aligned to its ordered intervals and SAM dictionary."""

    sample: str
    sq_lines: list[str]
    contigs: dict[str, int]
    intervals: list[tuple[str, int, int]]
    values: np.ndarray

    def check_grid(self, other: "Counts", path: Path) -> None:
        """Raise ValueError if contig names, lengths, order or interval rows differ."""
        if list(self.contigs.items()) != list(other.contigs.items()):
            raise ValueError(f"{path}: sequence dictionary differs from {self.sample}")
        if self.intervals != other.intervals:
            raise ValueError(f"{path}: interval grid or row order differs from {self.sample}")


def read_counts(path: Path) -> Counts:
    """Read a single-sample GATK TSV, preserving its @SQ records and row order.

    Expect a sample name in @RG and nonoverlapping, 1-based inclusive
    intervals sorted by dictionary order and coordinate. Malformed headers,
    invalid counts or invalid interval rows raise ValueError.
    """
    samples = set()
    sq_lines = []
    contigs = {}
    intervals = []
    values = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line.startswith("@"):
                break
            fields = line.split("\t")
            tags = dict(field.split(":", 1) for field in fields[1:] if ":" in field)
            if fields[0] == "@SQ":
                name = tags.get("SN")
                try:
                    length = int(tags.get("LN", 0))
                except ValueError as error:
                    raise ValueError(f"{path}: invalid @SQ length for {name}") from error
                if not name or name in contigs or length < 1:
                    raise ValueError(f"{path}: invalid or duplicate @SQ record")
                contigs[name] = length
                sq_lines.append(line)
            elif fields[0] == "@RG" and tags.get("SM"):
                samples.add(tags["SM"])
        else:
            raise ValueError(f"{path}: missing count table")
        if line.split("\t") != ["CONTIG", "START", "END", "COUNT"]:
            raise ValueError(f"{path}: expected CONTIG, START, END, COUNT in a TSV")
        if not contigs or len(samples) != 1:
            raise ValueError(f"{path}: expected a sequence dictionary and one @RG sample name (SM)")
        order = {name: i for i, name in enumerate(contigs)}
        previous = (-1, 0, 0)
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) != 4:
                raise ValueError(f"{path}: expected four fields at count row {len(values) + 1}")
            name, start_text, end_text, count_text = row
            try:
                start, end = int(start_text), int(end_text)
                count = float(count_text)
            except ValueError as error:
                raise ValueError(f"{path}: invalid number at count row {len(values) + 1}") from error
            if name not in contigs or not 1 <= start <= end <= contigs[name]:
                raise ValueError(f"{path}: invalid interval {name}:{start}-{end}")
            key = (order[name], start, end)
            if key <= previous:
                raise ValueError(f"{path}: duplicate or out-of-order interval {name}:{start}-{end}")
            if key[0] == previous[0] and start <= previous[2]:
                raise ValueError(f"{path}: overlapping intervals at {name}:{start}-{end}")
            if not 0 <= count <= 2**31 - 1:
                raise ValueError(f"{path}: invalid count at {name}:{start}-{end}")
            intervals.append((name, start, end))
            values.append(count)
            previous = key
    if not values:
        raise ValueError(f"{path}: empty count table")
    return Counts(samples.pop(), sq_lines, contigs, intervals, np.asarray(values))


def write_counts(path: Path, sample: str, template: Counts, values: np.ndarray) -> None:
    """Write a GATK TSV given one integer count per template interval.

    Copy the complete @SQ records in dictionary order, keep the template's
    interval coordinates and use sample for the new read group's ID and SM.
    """
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("@HD\tVN:1.6\tSO:coordinate\n")
        for line in template.sq_lines:
            handle.write(line + "\n")
        handle.write(f"@RG\tID:{sample}\tSM:{sample}\nCONTIG\tSTART\tEND\tCOUNT\n")
        for (contig, start, end), count in zip(template.intervals, values, strict=True):
            handle.write(f"{contig}\t{start}\t{end}\t{count}\n")
