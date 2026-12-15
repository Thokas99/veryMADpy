# Validation

## Four-donor GEM-X PBMC data

The real-data evaluation used Cell Ranger-filtered 10x Genomics GEM-X v4 human PBMC feature-barcode matrices from four donors (22,203 barcodes total). No additional QC was applied before fitting. Donor 1 includes vendor model cell-type labels; donors 2–4 do not have comparable labels. Dataset URLs, preparation commands, and full result tables are available in the [validation archive](https://github.com/Thokas99/veryMADpy/tree/main/docs/validation).

The four-scaled-MAD default policy with sample-wise fitting flagged 1,549 cells (6.98%). Rates varied across donors:

| Donor | Flagged | Retained | Flagged (%) |
|---|---:|---:|---:|
| 1 | 200 | 5,510 | 3.50 |
| 2 | 690 | 5,299 | 11.52 |
| 3 | 256 | 4,526 | 5.35 |
| 4 | 403 | 5,319 | 7.04 |

The per-metric flags overlap; their counts are not additive. The combined count reports unique observations. The [current-policy summary table](https://github.com/Thokas99/veryMADpy/blob/main/docs/validation/tables/qc_summary.csv) and figures below use the same stored fit.

![Four-donor violin plots of the default QC metrics with stored sample-wise thresholds.](assets/pbmc-qc-violin.svg)

*Default policy, sample-wise fits; thresholds were fitted once and reused for plotting.*

![Retained, flagged, and undefined outcomes by donor.](assets/pbmc-qc-outcomes.svg)

*Combined outcomes are mutually exclusive. No classifications were undefined in this dataset.*

## Method comparison

In a recorded parity evaluation (R scuttle 1.22.0; no R is needed at test or run time, and the executable reference is the frozen fixture `tests/data/golden_parity.json`) with equivalent three-scaled-MAD settings, Python and R `scuttle::isOutlier()` agreed on all 133,218 matched per-metric calls across pooled and donor-wise fits; the largest cutoff difference was \(5.33\times 10^{-15}\). This supports numerical implementation agreement for that matched policy. It does not validate the current four-MAD policy, which additionally flags upper-tail count and detected-gene outliers.

The Single-cell Best Practices comparison followed its documented raw-MAD example, including a top-20-gene fraction and an absolute mitochondrial cutoff. Those policy and convention differences mean the comparison is descriptive, not a ranking. The archived historical comparison reported 9.24% flagged for an earlier batch fit and 6.21% for the Best Practices policy; neither is the current default result.

The historical cell-type retention comparison used the earlier three-scaled-MAD fit. Donor 1 labels are model calls rather than ground truth, and its retention differences do not show whether flagged cells were technically poor or biologically distinct. The current default's cell-type retention has not been reevaluated.

## Scope of evidence

The measurements cover four filtered PBMC donor matrices. They do not establish that a particular cutoff or retention rate is suitable for other tissues, platforms, chemistries, or biological populations. See the [reproducible validation workflow](https://github.com/Thokas99/veryMADpy/tree/main/validation) and [archived detailed report](https://github.com/Thokas99/veryMADpy/blob/main/docs/validation/pbmc-gem-x.md).
