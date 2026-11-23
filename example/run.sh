#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd "$(dirname "$0")" && pwd)
out=${1:-demo}

for metric in fft_corr_mid pearson; do
    exome-pon select --query "$example_dir/counts/QUERY.counts.tsv" \
        --controls "$example_dir/controls.tsv" --k 2 --metric "$metric" \
        --out "$out/$metric.tsv"
done
exome-pon enrich --panel "$out/fft_corr_mid.tsv" --n-synthetic 2 \
    --draws 10 --seed 2026 --out "$out/enriched"
python "$example_dir/verify.py" "$out"
