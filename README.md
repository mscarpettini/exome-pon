# exome-pon

Build reference panels for germline exome CNV experiments from interval read counts. `exome-pon select` ranks candidate controls by similarity to a query exome. `exome-pon enrich` generates bootstrap count profiles from the selected donors. A lab can compare panels containing the same real controls with and without enrichment. [Inicio rápido en español](docs/inicio-rapido.md)

## Run the example

Run these commands from the repository root on Linux or macOS with Python 3.10 or later.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
bash example/run.sh
```

The demo ranks three fictional controls for one query and generates two profiles over 50 intervals. Spectral similarity picks **SHIFT, CLOSE**. Direct Pearson correlation picks **CLOSE, OTHER**. SHIFT is a circular shift of the query and retains its power spectrum. The last line confirms that both rankings and all 100 generated counts match the thesis implementation. Pass a new output directory to repeat, e.g. `bash example/run.sh demo-2`. The inputs can be regenerated with `python example/generate_counts.py`.

## Use your own data

Supply uncompressed GATK-style count TSVs, one sample per file. Each file needs a SAM sequence dictionary (`@SQ`), a sample name (`@RG` with `SM`), and columns `CONTIG START END COUNT` separated by tabs. Use sorted, nonoverlapping intervals with 1-based inclusive coordinates and the same genome build, dictionary order and intervals across samples. Collect counts with GATK `CollectReadCounts --format TSV`. Candidate IDs must match their header sample names. [GATK CollectReadCounts](https://gatk.broadinstitute.org/hc/en-us/articles/360037592671-CollectReadCounts)

Prepare a two-column TSV with headers `sample_id` and `path`. Paths are relative to the manifest or absolute. Use the provided example as a template. Pick eligible controls based on your capture protocol and study design. Give each person a consistent ID and remove any technical replicates of the query person from the candidates. The selector excludes the query's own sample ID. [Example manifest](example/controls.tsv)

```sh
exome-pon select --query example/counts/QUERY.counts.tsv \
    --controls example/controls.tsv --k 2 --out run/panel.tsv
exome-pon enrich --panel run/panel.tsv --n-synthetic 2 \
    --draws 10 --seed 2026 --out run/enriched
```

| Output | How to use it |
| --- | --- |
| `panel.tsv` | Inspect both similarity scores and the top `k` rows marked `selected=1`. Use `--metric pearson` to rank by the direct correlation. Undefined scores appear as `NA`. Ties use sample ID order. Paths are relative to this TSV. |
| `enriched/BOOTSTRAP_*.counts.tsv` | Add these synthetic profiles to the same real donors for the enriched training arm. Each has integer counts, a distinct sample name and the donor sequence dictionary. |
| `enriched/manifest.json` | Recover the selected donor order and paths, query ID, package and NumPy versions, draw count and seeds. Resolve its paths relative to the manifest. |

Both commands expect a new output path. An incompatible grid, a mismatched sample ID or too few eligible controls with a defined ranking score stops the run.

## Methods and interpretation

The original enrichment experiment compared calls for two cases against calls from a larger real panel. Of twelve mixtures for each case, nine improved agreement in one case and none improved it in the other. Both cases also appeared among their own donors. The recipe here holds the case out of both training arms. [Method and limitations](docs/method.md) · [Paired GATK experiment](docs/gcnv.md)

## Development and citation

Before submitting a method change, run the tests and demo and explain any differences in the numerical outputs. Include the command, version and a fictional input when reporting a bug. [Changelog](CHANGELOG.md)

Write commit subjects in English using Conventional Commits. Use a type such as `feat`, `fix`, `docs` or `test`, with an optional scope naming the affected part of the project. For example, `docs(method): explain the spectral period in capture intervals`. [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/)

MIT license. Cite the software version and Marco Scarpettini’s thesis, *Evaluación y desarrollo de métodos de detección de variantes en el número de copias en datos de exoma*, Universidad de Buenos Aires. [Citation metadata](CITATION.cff)

### Reproduce the numerical validation

From a fresh clone, run the following commands with Conda. The environment pins the Python, NumPy, SciPy and pytest versions used for the reference check. [Validation environment](environment-validation.yml)

```sh
conda env create -f environment-validation.yml
conda run -n exome-pon-validation python -m pip install --no-deps --no-build-isolation .
conda run -n exome-pon-validation python -m pytest -q
conda run -n exome-pon-validation bash example/run.sh
```

The demo compares both rankings and all 100 integer counts exactly, and checks the six correlation scores to an absolute tolerance of `1e-12`. For development in an existing Python environment, install the test extra with `python -m pip install '.[test]'`.
