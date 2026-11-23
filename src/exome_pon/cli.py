"""Command-line interface for exome-pon."""

import argparse
import csv
from importlib.metadata import version
from pathlib import Path

from .panel import enrich, select


def main():
    parser = argparse.ArgumentParser(prog="exome-pon", description=__doc__)
    parser.add_argument("--version", action="version", version=version("exome-pon"))
    commands = parser.add_subparsers(dest="command", required=True)

    match = commands.add_parser("select", help="Rank controls and mark the top k")
    match.add_argument("--query", type=Path, required=True, help="GATK count TSV for the query")
    match.add_argument("--controls", type=Path, required=True, help="TSV with sample_id and path")
    match.add_argument("--k", type=int, required=True, help="Number of controls to select")
    match.add_argument("--metric", choices=["fft_corr_mid", "pearson"], default="fft_corr_mid")
    match.add_argument("--out", type=Path, required=True, help="New ranking TSV")

    boot = commands.add_parser("enrich", help="Bootstrap the selected controls by interval")
    boot.add_argument("--panel", type=Path, required=True, help="Ranking TSV produced by select")
    boot.add_argument("--n-synthetic", type=int, required=True, help="Number of profiles to generate")
    boot.add_argument("--draws", type=int, default=10, help="Draws per interval (default 10)")
    boot.add_argument("--seed", type=int, required=True, help="Nonnegative bootstrap seed")
    boot.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    try:
        if args.command == "select":
            select(args.query, args.controls, args.k, args.metric, args.out)
        else:
            enrich(args.panel, args.n_synthetic, args.draws, args.seed, args.out)
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(2, f"exome-pon: {error}\n")
