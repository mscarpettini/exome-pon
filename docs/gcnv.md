# Paired GATK-gCNV experiment

Use a real exome cohort to test whether enrichment changes calls for one held-out case. Choose the eligible controls, draw count, seed and panel sizes before evaluating the case. Keep the same genome build, filtered interval list, GATK version and calling/filtering parameters in both arms. If interval filtering uses sample counts, derive the list once from the training controls. Screen the donors for other libraries from the held-out person.

The commands below follow the single-shard interfaces used in the thesis with GATK 4.2.5.0. They assume Bash, Python 3 and a GATK environment containing its matching gCNV kernel. The example uses autosomal intervals and diploid reference copy number. For a sex-chromosome analysis, supply appropriate contig ploidy priors and configure allosomal contigs during postprocessing. For larger runs use the same shard boundaries in both arms. [Broad Institute workflow and prerequisites](https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Call-rare-germline-copy-number-variants)

## Prepare the two arms

Run `select` and `enrich` on your study data using the commands in the README. The following paths are placeholders for your files. Point `query` at the same sample used for selection. Each input count file must include the intervals passed to GATK. For GATK, use integer counts throughout.

```bash
set -euo pipefail
query=study/held-out.counts.tsv
intervals=study/autosomes.filtered.interval_list
priors=study/contig-ploidy-priors.tsv
dictionary=study/reference.dict
manifest=run/enriched/manifest.json

python - "$manifest" <<'PY'
import json
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
run = json.loads(manifest.read_text())
for arm, members in [("real", run["donors"]),
                     ("enriched", run["donors"] + run["synthetic"])]:
    paths = [(manifest.parent / m["path"]).resolve(strict=True) for m in members]
    Path(arm + ".inputs.list").write_text("".join(str(p) + "\n" for p in paths))
PY
```

## Train each model and call the same case

Run from the same working directory, using a new experiment directory. The CASE ploidy calls and the CASE CNV calls each use the matching COHORT model.

```bash
for arm in real enriched; do
    dir="experiment/$arm"
    mkdir -p "$dir"
    inputs=()
    while IFS= read -r file; do inputs+=(-I "$file"); done < "$arm.inputs.list"
    filters=(-L "$intervals" --interval-merging-rule OVERLAPPING_ONLY)

    gatk DetermineGermlineContigPloidy "${inputs[@]}" "${filters[@]}" \
        --contig-ploidy-priors "$priors" --output "$dir" --output-prefix ploidy
    gatk GermlineCNVCaller --run-mode COHORT "${inputs[@]}" "${filters[@]}" \
        --contig-ploidy-calls "$dir/ploidy-calls" --output "$dir" --output-prefix cohort
    gatk DetermineGermlineContigPloidy -I "$query" --model "$dir/ploidy-model" \
        --output "$dir" --output-prefix case-ploidy
    gatk GermlineCNVCaller --run-mode CASE -I "$query" --model "$dir/cohort-model" \
        --contig-ploidy-calls "$dir/case-ploidy-calls" --output "$dir" --output-prefix case
    gatk PostprocessGermlineCNVCalls --model-shard-path "$dir/cohort-model" \
        --calls-shard-path "$dir/case-calls" --contig-ploidy-calls "$dir/case-ploidy-calls" \
        --sample-index 0 --sequence-dictionary "$dictionary" \
        --output-genotyped-intervals "$dir/intervals.vcf.gz" \
        --output-genotyped-segments "$dir/segments.vcf.gz" \
        --output-denoised-copy-ratios "$dir/copy-ratios.tsv"
done
```

## Interpret the paired outputs

Apply the same event filters to the two segment VCFs. For a simple comparison, restrict to autosomal segments with copy number different from two, match one-to-one by gain/loss direction and at least 50% reciprocal overlap, choosing the largest overlap first. Report matched events and events unique to each arm. This describes agreement. Estimate sensitivity separately against confirmed, independently ascertained events within the evaluable intervals. Repeat for independent patients and generation seeds to characterize how the effect varies.
