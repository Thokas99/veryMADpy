# Validation

## Four-donor GEM-X PBMC evaluation

Validation used the Cell Ranger-filtered 10x Genomics GEM-X v4 human PBMC feature-barcode matrices for four donors. The concatenated data contain 22,203 barcodes; no additional cell or gene filtering was applied before QC fitting. Donor 1 has vendor model cell-type labels; these are descriptive labels, not ground-truth cell-quality annotations. Donors 2–4 have no comparable annotations in the downloaded reports. Dataset URLs, checksums, commands, and full result tables remain in the [validation archive](https://github.com/Thokas99/veryMADpy/tree/main/docs/validation).

The current default four-scaled-MAD policy flagged 1,549 of 22,203 cells (6.98%) across the four sample-wise fits. Donor-specific combined rates ranged from 3.50% to 11.52%:

| Donor | Flagged | Retained | Flagged percentage |
|---|---:|---:|---:|
| 1 | 200 | 5,510 | 3.50% |
| 2 | 690 | 5,299 | 11.52% |
| 3 | 256 | 4,526 | 5.35% |
| 4 | 403 | 5,319 | 7.04% |
| Total | 1,549 | 20,654 | 6.98% |

Metric-specific flags overlap. These metric counts are not additive; the combined result counts unique cells. The fitted/current observation counts and metric-level results are available as [CSV](https://github.com/Thokas99/veryMADpy/blob/main/docs/validation/tables/qc_summary.csv).

![Default-policy QC violin panels with fitted thresholds, grouped by donor.](assets/pbmc-qc-violin.svg)

*Current default policy on the cached pre-filter observation metrics. Thresholds were fitted once; the plot uses those stored thresholds.*

![Mutually exclusive retained, flagged, and undefined outcomes by donor.](assets/pbmc-qc-outcomes.svg)

*Combined outcomes for the current default policy. In this dataset, no classifications were undefined.*

![Raincloud distributions for the three default QC metrics with stored thresholds.](assets/pbmc-qc-raincloud.svg)

*Raincloud display for the same cached observations and current fitted run.*

## Numerical agreement and policy differences

An earlier evaluation compared Python and R `scuttle::isOutlier()` using equivalent three-scaled-MAD settings: lower-tail `log1p` counts and detected genes, and upper-tail mitochondrial percentage. All 133,218 matched per-metric calls agreed across pooled and donor-wise fits; the maximum fitted cutoff difference was 5.33 × 10⁻¹⁵. That is implementation agreement under the matched policy. It does **not** validate the current default, which adds upper-tail count and detected-gene flags and uses four scaled MADs.

The Single-cell Best Practices comparison used its documented raw-MAD example, including a top-20-gene fraction and an additional absolute mitochondrial cutoff. Its result therefore reflects a different policy as well as different settings. These comparisons should not be read as a ranking of methods. See the archived [method comparison table](https://github.com/Thokas99/veryMADpy/blob/main/docs/validation/tables/method_agreement.csv), [R parity results](https://github.com/Thokas99/veryMADpy/tree/main/docs/validation/tables), and [published workflow](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/).

For context, the archived earlier batch fit and Best Practices workflow flagged 9.24% and 6.21% of the cells, respectively. Batch QC rates differed across samples, and donor 2 had a comparatively high rate in that earlier fit. These are descriptive results from four donors, not evidence that one threshold policy is universally preferable.

The archived cell-type retention comparison used the earlier three-scaled-MAD batch fit, not the current default. It showed lower retention among Donor 1 monocyte labels than among B- and T-cell labels. Those annotations are model calls with unequal group sizes; the comparison does not establish whether a flagged cell is low quality or represents genuine biology, and the current default's cell-type retention was not reevaluated. See the [historical retention table](https://github.com/Thokas99/veryMADpy/blob/main/docs/validation/tables/cell_type_retention.csv).

## Reproducibility and limits

The downloaded matrices are cached locally by the validation workflow and are not included in the package distribution. The repository stores compact summaries and SVG/PDF figures. The current-policy gallery reuses QC metric columns and fitted metadata; plots do not refit thresholds. Historical comparisons retain their own recorded settings. See the [reproduction workflow](https://github.com/Thokas99/veryMADpy/tree/main/validation) and the repository's [synthetic benchmark report](https://github.com/Thokas99/veryMADpy/blob/main/benchmarks/README.md).

The reported results cover four Cell Ranger-filtered PBMC donor matrices. They do not establish performance or QC suitability across other tissues, chemistries, platforms, or biological populations.

## Release validation recorded for 0.1.0

The release validation report recorded 40 passing tests in each supported Python/Scanpy environment and successful wheel and source-distribution builds and installation checks. This matrix predates the documentation-only signature test added for this site.

| Python | Scanpy | AnnData | Tests |
|---|---|---|---:|
| 3.10.22 | 1.11.5 | 0.11.4 | 40 passed |
| 3.11.18 | 1.11.5 | 0.12.19 | 40 passed |
| 3.12.15 | 1.12.6 | 0.13.4 | 40 passed |
| 3.13.17 | 1.13.0 | 0.13.4 | 40 passed |

These are recorded release results, not a fresh matrix run for this documentation change. In the current documentation-review environment, the test suite ran on Python 3.15.1; the two Scanpy integration tests were skipped because Scanpy is not installed.
