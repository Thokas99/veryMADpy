# Real-data validation on four GEM-X PBMC donors

On the four 10x filtered matrices, veryMADpy agreed with R scuttle for
every metric flag under equivalent settings. That R comparison is a recorded
result from scuttle 1.22.0: the shipped code no longer runs R, so the R
tables and the R rows of the method-agreement figure are frozen artifacts.
The executable R reference is the frozen fixture `tests/data/golden_parity.json`. Pooling changed which cells
were flagged, and the Single-cell Best Practices policy flagged a different
subset under its published raw-MAD and mitochondrial rules.

## Data and provenance

10x Genomics published these GEM-X Single Cell 3′ v4 donor datasets on
2024-11-18 under CC BY 4.0. We used the four Cell Ranger 9.0.0 filtered
sample feature-barcode HDF5 matrices. The actual HDF5 barcode counts differ
from the advertised landing-page counts. Raw UMI counts were retained in
`X`, Ensembl feature IDs were used to align samples, and barcodes were
suffixed by donor after checking the feature order. No cells or genes were
filtered before fitting. [Matrix URLs, checksums and sizes](tables/provenance.csv)

| 10x dataset | Landing-page cells | Matrix barcodes |
|---|---:|---:|
| [Donor 1](https://www.10xgenomics.com/datasets/5k_Human_Donor1_PBMC_3p_gem-x) | 5,709 | 5,710 |
| [Donor 2](https://www.10xgenomics.com/datasets/5k_Human_Donor2_PBMC_3p_gem-x) | 5,987 | 5,989 |
| [Donor 3](https://www.10xgenomics.com/datasets/5k_Human_Donor3_PBMC_3p_gem-x) | 4,773 | 4,782 |
| [Donor 4](https://www.10xgenomics.com/datasets/5k_Human_Donor4_PBMC_3p_gem-x) | 5,721 | 5,722 |

The matrix downloads and Donor 1's official Cell Ranger web summary were
fetched from 10x's distribution host. The workflow validates SHA-256
digests, matrix shapes and types, feature order, and the barcode join.
Donor 1 labels are the published `human_pca_v1_beta` model calls extracted
from the report's barcode-linked CSV. They are useful for descriptive
retention. They are not independently confirmed identities. The official Cell Ranger reports for Donors 2–4 had no annotation tab,
so those donors were kept unannotated.

## Comparisons

- **veryMADpy pooled and batch fits** used the pre-update 0.1.0 default of
  three scaled MADs (factor 1.4826), lower-tail `log1p` counts and detected
  genes, and upper-tail untransformed mitochondrial percent. These cached
  results validate that earlier policy. They do not evaluate the current
  four-scaled-MAD defaults or two-sided count and gene limits.
- **R scuttle** ran `isOutlier()` on the same numerical inputs and tails,
  with pooling or independent donor groups and missing-batch sharing
  disabled. Counts were transformed with `log1p` before calling R, since
  scuttle's built-in log option uses a different transformation. Inputs
  were serialized with sufficient precision to preserve Scanpy's values.
- **Single-cell Best Practices** used five raw MADs on both tails of
  log counts, log gene counts, and top-20-gene fraction. Its mitochondrial
  flag requires the pseudocount-smoothed logit to exceed three raw MADs
  above the median and the original percentage to exceed 8%. We applied
  the single-sample tutorial separately to each donor. The 8% value is the
  tutorial example. [Published QC workflow](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/)

The installed Scanpy 1.13.0 signature accepts `out=False`. The comparison
passes a `percent_top` list including 20 alongside Scanpy's standard
defaults. The exact signature and package versions are recorded in
[environment.json](tables/environment.json).

## Results

| Donor | Pooled MAD flagged | Batch MAD flagged | Best Practices flagged |
|---|---:|---:|---:|
| 1 | 189 / 5,710 (3.31%) | 353 / 5,710 (6.18%) | 233 / 5,710 (4.08%) |
| 2 | 432 / 5,989 (7.21%) | 824 / 5,989 (13.76%) | 287 / 5,989 (4.79%) |
| 3 | 254 / 4,782 (5.31%) | 334 / 4,782 (6.98%) | 294 / 4,782 (6.15%) |
| 4 | 855 / 5,722 (14.94%) | 540 / 5,722 (9.44%) | 564 / 5,722 (9.86%) |
| Total | 1,730 / 22,203 (7.79%) | 2,051 / 22,203 (9.24%) | 1,378 / 22,203 (6.21%) |

All methods classified every cell. Pooled MAD retained 20,473, batch MAD
retained 20,152, and Best Practices retained 20,825. All 133,218 matched
metric calls agreed between Python and R, across three metrics and two
fit modes. The maximum absolute cutoff difference was `5.33e-15` in fitted units. [R flag parity](tables/r_flag_parity.csv) · [R threshold parity](tables/r_threshold_parity.csv)

Pooled and batch MAD shared 1,393 flagged cells (Jaccard 0.583), with 337
unique to pooled and 658 unique to batch QC. Batch MAD and Best Practices
shared 1,188 (Jaccard 0.530). The batch mitochondrial cutoff ranged from
4.29% in Donor 2 to 9.14% in Donor 4, compared with 7.01% pooled. Donor 2
had 796 mitochondrial flags out of 824 unique batch flags. This illustrates
why a narrow donor distribution can produce a stringent relative cutoff.
[Per-sample rates](tables/sample_rates.csv) · [Pooled thresholds](tables/pooled_thresholds.csv) · [Batch thresholds](tables/batch_thresholds.csv) · [Best Practices thresholds](tables/best_practices_thresholds.csv) · [Method agreement](tables/method_agreement.csv) · [Metric overlap](tables/metric_overlap.csv)

With batch settings otherwise fixed, two, three, four, and five scaled
MADs flagged 3,158, 2,051, 1,488, and 1,154 cells respectively. Donor 2
still had 9.32% flagged at five scaled MADs. Across all donors, 696 batch-flagged cells had two or more metric flags
(715 pooled and 929 under Best Practices). These are descriptive
comparisons of four donor samples. They do not establish a universally
appropriate cutoff or validate the biological quality of each flag.
[Cutoff sensitivity](tables/cutoff_sensitivity.csv)

## Retention by vendor label

All 5,710 Donor 1 barcodes matched the published annotations. Batch QC
retained 359 of 365 B-cell calls (98.36%), 3,827 of 3,968 T-cell calls
(96.45%), and 830 of 951 monocyte calls (87.28%). Of 26 cells given the
broad hematopoietic-cell label, two were retained. Several other labels
contained at most three cells. These counts describe model-defined
groups with unequal sample sizes. They cannot distinguish damaged
cells from genuine low-depth populations or misannotations.
[Retention by label and policy](tables/cell_type_retention.csv)

## Figures

All figures are available as SVG and PDF. The UMAP uses every original
observation and normalized log counts on a separate copy, with 2,000
highly variable genes, 40 PCs, 15 neighbors and seed 0. The post-filtering
violins reuse the original batch thresholds.

- QC violins and metric flags ([SVG](figures/qc_violins.svg), [PDF](figures/qc_violins.pdf)) · ([SVG](figures/metric_outliers.svg), [PDF](figures/metric_outliers.pdf))
- Pooled and batch thresholds ([SVG](figures/threshold_comparison.svg), [PDF](figures/threshold_comparison.pdf))
- Flags by donor ([SVG](figures/sample_rates.svg), [PDF](figures/sample_rates.pdf))
- Before and after distributions ([SVG](figures/before_after.svg), [PDF](figures/before_after.pdf))
- Flagged cells on UMAP ([SVG](figures/flagged_umap.svg), [PDF](figures/flagged_umap.pdf))
- Method agreement ([SVG](figures/method_agreement.svg), [PDF](figures/method_agreement.pdf))
- Donor 1 cell-type retention ([SVG](figures/cell_type_retention.svg), [PDF](figures/cell_type_retention.pdf))
- Summary panel ([SVG](figures/summary_panel.svg), [PDF](figures/summary_panel.pdf))

## Reproduce

Install the package with plotting extras and Scanpy 1.13. The comparison
no longer needs R. The download cache, per-cell
comparisons, filtered H5AD and embedding are kept under `.validation-cache/`.
The repository holds the scripts and compact summaries.

```bash
python -m pip install -e '.[plot]' 'scanpy==1.13.0'
OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4 MPLBACKEND=Agg python validation/compare_pbmc.py
```

See the [mdBook quick start](../src/quickstart.md) for the basic workflow
and [synthetic benchmarks](../../benchmarks/README.md) for performance scaling.

## User-facing QC figure gallery

These five QC gallery figures were regenerated from the cached pre-filter
metric columns using the current four-scaled-MAD default policy. The method
comparison figures and tables above retain the earlier fit settings described
in the comparison section.

The gallery reuses cached pre-filter QC metric columns. The generator fits the
current default policy once with `flag_mad_outliers()`; the plotting functions
then display those stored thresholds and flags. It does not load expression
values, recalculate QC metrics, or recompute an embedding. Recreate it with
`MPLBACKEND=Agg python validation/plot_pbmc.py`.

| Example | SVG | PDF |
|---|---|---|
| Violin distributions | [SVG](figures/qc_example_violins.svg) | [PDF](figures/qc_example_violins.pdf) |
| Raincloud distributions | [SVG](figures/qc_rainclouds.svg) | [PDF](figures/qc_rainclouds.pdf) |
| Combined outcomes by donor | [SVG](figures/qc_combined_outcomes.svg) | [PDF](figures/qc_combined_outcomes.pdf) |
| 2×2 violin panel | [SVG](figures/qc_violin_panel.svg) | [PDF](figures/qc_violin_panel.pdf) |
| 2×2 raincloud panel | [SVG](figures/qc_raincloud_panel.svg) | [PDF](figures/qc_raincloud_panel.pdf) |

[Download the corresponding pandas table as CSV](tables/qc_summary.csv).
