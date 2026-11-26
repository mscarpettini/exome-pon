# Technical matching and interval bootstrap

## Selecting controls

Read the count vector in reference dictionary and coordinate order, concatenating contigs. Center the counts by their mean, take the discrete Fourier transform, and divide the squared magnitudes by their sum over the first `floor(n/2)` bins. Select frequencies **0.1 < f ≤ 0.3 cycles per interval** and correlate the two power vectors with Pearson’s coefficient. The second score is Pearson’s coefficient on the two aligned count vectors. Normalizing each count profile to a z-score gives the same direct correlation.

The period is `T = 1/f`, so the band spans **10/3 ≤ T < 10 capture intervals per cycle**. For example, 0.2 cycles per interval corresponds to a pattern repeating every 5 intervals. The physical distance covered by those intervals varies with target widths and gaps.

The power spectrum discards phase. In the demo, SHIFT has spectral correlation 1.0 and direct correlation approximately −0.497. Either score can track technical structure. Evaluate the choice on independent cases at the same panel size.

A constant vector has undefined correlation. The spectral score also needs at least ten input intervals and two varying power bins in the specified band. Undefined scores are reported as `NA` and a sample with an undefined ranking score is ineligible for selection.

## Enriching a fixed set of donors

For each interval independently, draw `d` donor counts uniformly with replacement and take their arithmetic mean. The default is ten draws. For two donors with counts 20 and 40, a draw of 20, 20, 40, 20 yields 25. Conditional on the donor pool, the mean has the donor mean in expectation and **one d-th of the donor variance** before rounding. Drawing independently at each interval also breaks cross-interval donor dependence. The added rows reuse the information in the real donors.

For numerical replication, donors follow selected row order. A NumPy PCG64 generator seeded for the run draws one seed per synthetic sample in `[0, 2³¹−1)`. The per-sample generator visits intervals in lexical contig name and numeric coordinate order, following the thesis code. Each draw is divided by `d` before summing. Output counts are rounded to the nearest integer (ties to even) and restored to input dictionary order. Record the manifest and the input files to reproduce a run.

## Origin of the reference example

The fictional counts are generated from trigonometric functions. The expected scores were computed by the thesis functions `generate_sample_profile`, `calculate_fft_correlation(band="mid")` and `calculate_profile_correlation`. The expected integer counts came from `generate_synthetic_bootstrap` with the two spectral neighbors, two profiles, ten draws and seed 2026. The example’s chr2-before-chr10 dictionary exercises the difference between draw order and output order. [Reference values](../example/expected.json)

The thesis contribution explored combining spectral matching with bootstrap augmentation of a germline gCNV training cohort. Reference selection for exome CNV calling and the underlying gCNV model have published antecedents. [Kuśmirek et al. on reference selection](https://doi.org/10.1186/s12859-019-2889-z) · [Babadi et al. on GATK-gCNV](https://doi.org/10.1038/s41588-023-01449-0)
