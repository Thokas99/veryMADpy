<h1 align="center">veryMADpy</h1>

<p align="center">
  <strong>Explicit MAD quality control for Python and AnnData</strong>
</p>

<p align="center">
  <a href="https://github.com/Thokas99/veryMADpy/actions/workflows/tests.yml"><img src="https://github.com/Thokas99/veryMADpy/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
  <a href="https://github.com/Thokas99/veryMADpy/releases/latest"><img src="https://img.shields.io/github/v/release/Thokas99/veryMADpy?display_name=tag&sort=semver" alt="GitHub Release"></a>
  <a href="https://www.python.org/"><img src="https://img.shields.io/badge/python-%3E%3D3.10-blue.svg" alt="Python >=3.10"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="MIT license"></a>
</p>

veryMADpy is a lightweight Python toolkit for median absolute deviation (MAD) quality control and robust scaling. It is the Python sibling of [veryMAD](https://github.com/Thokas99/veryMAD) and works directly with AnnData and Scanpy-style QC metrics. Flagging does not remove observations; filtering is a separate, explicit call.

veryMADpy calculates transparent statistical thresholds and flags observations. It never automatically removes observations or turns a statistical flag into a biological diagnosis.

## Capabilities

| Capability | Function | Input |
| --- | --- | --- |
| Observation-level MAD QC | `vm.pp.flag_mad_outliers()` | `AnnData`, `DataFrame` |
| MAD QC summary | `vm.pp.summarize_mad()` | Annotated `AnnData`, `DataFrame` |
| Filter flagged observations | `vm.pp.filter()` | Annotated `AnnData`, `DataFrame` |
| QC plots | `vm.pl.qc_summary()`, `vm.pl.violin()`, `vm.pl.raincloud()`, `vm.pl.outlier_summary()` | Annotated `AnnData`, `DataFrame` |
| Robust MAD scaling | `vm.pp.mad_scale()` | NumPy, Series, DataFrame |

For AnnData, QC metrics are read from `adata.obs`. Flags are written to `adata.obs` and threshold metadata is stored in `adata.uns["verymad"]`.

## Installation

The **0.1.0 release** is available from GitHub and is not published on PyPI:

```bash
python -m pip install "git+https://github.com/Thokas99/veryMADpy.git@v0.1.0"
```

Scanpy is optional. Install it separately if you want to calculate QC metrics
with `scanpy.pp.calculate_qc_metrics()`. Plotting is also optional. To install
the plotting extra from the release source:

```bash
git clone --branch v0.1.0 --depth 1 https://github.com/Thokas99/veryMADpy.git
cd veryMADpy
python -m pip install ".[plot]"
```

The repository/project name is `veryMADpy`; the preferred Python import namespace is `verymadpy`:

```python
import verymadpy as vm
```

## Quick start

Start with an AnnData containing raw counts and a Boolean `adata.var["mt"]`
annotation. Supply `sample_id` when thresholds should be fit independently
by sample.

```python
import scanpy as sc
import verymadpy as vm

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
# Optional, with the plot extra installed.
# vm.pl.qc_summary(adata)
adata_filtered = vm.pp.filter(adata)
```

For pooled single-sample QC, omit `batch_key`. With Scanpy older than 1.13,
use `inplace=True` in place of `out=False`. For matrices with fewer than 500
genes, use `percent_top=None` to skip Scanpy's top-gene metrics.
[Scanpy QC API](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.calculate_qc_metrics.html)

The default policy applies both lower and upper limits at four scaled MADs
to `log1p(total_counts)` and `log1p(n_genes_by_counts)`. It applies an upper
limit at four scaled MADs to `pct_counts_mt`. The count columns are read as
stored, even if Scanpy also wrote log columns, so they are not transformed
twice. The two count columns are required. Missing mitochondrial metrics
produce a warning. Use `metrics` to replace the policy, including when your
mitochondrial column has a different name. High counts or detected genes can
mark doublets, but can also reflect genuine large or transcriptionally active
cells. Review flagged observations before filtering, especially when rare
populations may be present.

### Review and filter

The core workflow above has three calls. With the `plot` extra installed,
run `vm.pl.qc_summary(adata)` between flagging and filtering to review the
default 2×2 panel. Run the following on the original annotated object:

```python
report = vm.pp.summarize_mad(adata, include_combined=True)
fig, axes = vm.pl.qc_summary(adata, save="qc-summary.svg", show=False)
vm.pl.qc_summary(adata, kind="raincloud", save="qc-raincloud.pdf", show=False)
```

Install the optional plotting dependencies with
`python -m pip install ".[plot]"` from a checkout. The violin shows original
units by default and uses `transformed=True` for fitted units. Its dashed
lines show lower cutoffs and its dotted lines show upper cutoffs. The default
display samples at most 2,000 finite values per metric and group using a
fixed seed. Set `max_points=None` to draw from all finite values. Threshold
overlays always use the stored fit. Legends sit at the upper-right outside
each axes. For a custom grouping other than the
fitted batch key, batch cutoffs are hidden because they do not correspond to
the displayed groups. Outlier bars show flagged and undefined cells separately
for each metric and for the combined result. In percentage mode the
denominator is all observations in the group. Metric rows can overlap.

```python
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
vm.pl.violin(adata, ax=axes, show=False)
fig.savefig("composed-qc.pdf", bbox_inches="tight")

kept = vm.pp.filter(adata, na_policy="keep")  # Copy. Retain undefined cells for review.
# Alternatively subset the original explicitly.
vm.pp.filter(adata, na_policy="drop", copy=False)
```

Filtering raises by default when any combined flag is undefined. Choose
`keep` to retain those cells or `drop` to remove them. Each call prints the
number retained and removed. The latest counts are stored under
`adata.uns["verymad"]["filtering"]`, or under the corresponding named run.
The fit survives filtering. Summary columns ending in `_fit` describe the
original fit, while current flag counts describe the supplied observations.

Try the [executable PBMC vignette](docs/pbmc-vignette.md) on four verified
10x GEM-X donor matrices. The [validation report](docs/validation/pbmc-gem-x.md)
includes matched R scuttle comparisons, cutoff sensitivity, and figures. Its
cached parity results cover the previous three-scaled-MAD policy, not the
current four-scaled-MAD defaults. The four-donor comparison has vendor cell
labels for only Donor 1, so it does not establish ground-truth QC labels for
all donors.

## Batch-aware QC

Compute Scanpy metrics on the count matrix first. Inspect their distributions
and confirm that `sample_id` refers to the technical samples you intend to
compare.

```python
sc.pl.violin(adata, ["total_counts", "pct_counts_mt"], groupby="sample_id")

vm.pp.flag_mad_outliers(
    adata,
    metrics={
        "total_counts": {"tail": "lower", "transform": "log1p", "n_mads": 5},
        "n_genes_by_counts": {"tail": "lower", "transform": "log1p", "n_mads": 5},
        "pct_counts_mt": {"tail": "upper", "n_mads": 3},
    },
    batch_key="sample_id",
    mad_scale="raw",
    key_added="sample_qc",
)
report = vm.pp.summarize_mad(adata, key_added="sample_qc", include_combined=True)
print(report[["batch", "metric", "status", "flagged", "undefined", "fraction_flagged"]])
```

The default policy is inspired by the
[OSCA QC workflow](https://bioconductor.org/books/3.15/OSCA.basic/quality-control.html).
It flags low and high counts and detected genes, and high mitochondrial
percentages, at four scaled MADs. These are candidate QC flags, not universal
biological cutoffs. The batch example combines those directions with
configurable raw-MAD distances. Each batch is fit independently, as described in
[OSCA multi-batch QC](https://bioconductor.org/books/3.18/OSCA.advanced/quality-control-redux.html).

Review thresholds, undefined counts, and unusually high flag rates before
subsetting. QC metrics can reflect biology, including rare cell populations.
This example keeps unclassified cells for further review. Use
`flags.eq(False).fillna(False)` if you explicitly want to keep only classified,
unflagged cells.

```python
flags = adata.obs["sample_qc"]
kept = adata[~flags.fillna(False)].copy()
sc.pl.violin(kept, ["total_counts", "pct_counts_mt"], groupby="sample_id")
```

### Single-cell Best Practices compound rule

The [Single-cell Best Practices QC tutorial](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/)
uses two-sided bounds at five raw MADs for log counts, log detected genes and
the fraction in the top 20 genes. Its mitochondrial rule combines a separate
three-raw-MAD upper cutoff on a smoothed logit with an absolute cutoff.
The example assumes Scanpy metrics were calculated with `percent_top=(20,)`
on a matrix with at least 20 genes.

```python
import numpy as np

fraction = (adata.obs["total_counts_mt"] + 1) / (adata.obs["total_counts"] + 2)
adata.obs["logit_mt_fraction"] = np.log(fraction) - np.log1p(-fraction)

vm.pp.flag_mad_outliers(
    adata,
    metrics=["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_in_top_20_genes"],
    n_mads=5,
    mad_scale="raw",
    key_added="depth_qc",
)
vm.pp.flag_mad_outliers(
    adata,
    metrics={"logit_mt_fraction": "upper"},
    n_mads=3,
    mad_scale="raw",
    key_added="mito_qc",
)
mt_cutoff = 8  # Tutorial dataset example in percent units. Review for your dataset.
above_cutoff = adata.obs["pct_counts_mt"].astype("Float64") > mt_cutoff
adata.obs["mt_outlier"] = adata.obs["mito_qc_logit_mt_fraction"] & above_cutoff
adata.obs["review_qc"] = adata.obs["depth_qc"] | adata.obs["mt_outlier"]
```

VeryMADpy accepts a precomputed logit as an ordinary observation metric.
The pseudocounts above are explicit and apply to counts. For precomputed
proportions use values strictly in (0, 1), or explicitly decide how to handle
0 and 1. Divide percentages by 100 before treating them as proportions.
Reject out-of-domain values and keep missing values missing. Thresholds
for a precomputed logit column are reported in that column's units.
To convert them to fractions use the inverse logit, for example
`scipy.special.expit(logit_threshold)`.

## DataFrame workflow

veryMADpy also works with observation-level omics metadata outside single-cell workflows:

```python
annotated = vm.pp.flag_mad_outliers(
    metadata,
    metrics={
        "library_size": "lower",
        "mapping_rate": "lower",
    },
    transform={
        "library_size": "log1p",
    },
)

vm.pp.summarize_mad(annotated)
```

## Robust scaling

```python
scaled = vm.pp.mad_scale(x, axis=0)
```

`axis=0` scales columns and `axis=1` scales rows. `mad_scale()` accepts NumPy arrays, pandas Series, and pandas DataFrames; pass a matrix or layer explicitly when working with AnnData.

## API reference

### `vm.pp.flag_mad_outliers(data, *, metrics=None, n_mads=None, transform=None, min_n=5, zero_mad="na", overwrite=False, copy=False, batch_key=None, mad_scale="scaled", key_added=None)`

- `data` is an AnnData or pandas DataFrame. In-place AnnData returns `None`.
  Use `copy=True` for an annotated AnnData copy. DataFrames always return a
  copy. In-place work on a materialized AnnData only reads observation
  columns and writes flags and metadata. AnnData views require an explicit
  copy. Load backed objects into memory before requesting a copy.
- `metrics=None` uses the default Scanpy policy. Explicit `metrics` accepts a sequence of names for two-sided detection, a mapping
  from names to `"lower"`, `"upper"`, or `"both"`, or a mapping with
  per-metric dictionaries. Dictionary settings `tail`, `transform`,
  `n_mads`, and `mad_scale` override global settings. Tails default to both.
- `transform` accepts `"none"`, `"log1p"` (nonnegative input), or `"log10"`
  (strictly positive input), globally or as a mapping. Metrics omitted from a
  transform mapping default to `"none"`. With `transform=None`, the default
  policy uses log1p for count and gene metrics and explicit metrics stay untransformed.
- `n_mads` optionally sets one positive cutoff distance for all selected
  metrics, overriding their defaults. When omitted, explicit metrics use three
  MADs and all metrics in the built-in policy use four. Raw MAD is the median absolute
  deviation from the median. Scaled MAD is raw MAD × 1.4826. The default
  `"scaled"` preserves the original behavior. Three scaled MADs equal
  4.4478 raw MADs. Five raw MADs equal about 3.3725 scaled MADs.
  A cell exactly on the fitted threshold is unflagged.
- `batch_key=None` pools the observations. A batch column may contain
  strings or categorical string labels. Observed groups are fit
  independently, regardless of size. Empty levels are omitted. Missing batch
  assignments retain undefined flags. There is no pooled fallback.
- `min_n` is the minimum number of usable values per metric and batch.
  Smaller groups, including single-cell groups with the default minimum,
  yield undefined flags. All-missing metrics have their own status.
  NaNs remain missing, and infinities raise an error.
- `zero_mad` applies to constant or other zero-spread distributions.
  `"na"` leaves flags undefined, `"zero"` uses the median as the cutoff,
  and `"error"` raises.
- The default output columns are `<metric>_mad_outlier` and `mad_outlier`.
  With `key_added="qc"` they are `qc_<metric>` and `qc`. Metadata uses
  the matching run name or `verymad` by default, under `uns` or `attrs`.
  Existing output columns or run metadata require `overwrite=True`.
  Overwriting replaces this run's metadata and writes selected flags.
  Columns from metrics omitted in a subsequent run remain on the object.

A combined flag is true if any metric flagged the cell, false if all were
classified and unflagged, and missing otherwise. Undefined and unflagged
cells should be reviewed separately.

### `vm.pp.filter(data, *, key_added=None, na_policy="raise", copy=True)`

Uses the selected run's stored combined flag. Accepts AnnData or DataFrame
and returns a filtered copy by default. Use `copy=False` for in-place
filtering with a `None` return. Backed AnnData must be loaded into memory
first. AnnData filtering subsets the selected rows in expression data,
layers, embeddings, pairwise annotations, and raw data. The latest filtering
counts include per-batch removals and retentions when the fit was grouped.
For DataFrames, filtering metadata lives in the selected `attrs` entry.

### `vm.pl.violin(data, *, key_added=None, groupby=None, transformed=False, show=True, save=None, ...)`

Plots one violin panel per fitted metric. Pass `order`, `palette`, `titles`,
`figsize`, and `ax` to customize the layout. With `show=False`, returns a
tuple of Matplotlib axes. A `save` path accepts SVG, PDF, or PNG.

### `vm.pl.raincloud(data, *, metrics=None, groupby=None, max_points=1000, seed=0, ...)`

Combines a half-violin, boxplot, and jittered points per group. Density and
boxplot statistics use all finite values in the chosen units. Only the
individual dots use reproducible subsampling. Set `max_points=None` to
draw all dots. Dots are rasterized in SVG and PDF to limit file size.
The rest of the plot remains vector. Thresholds use the stored fit.
Pass `ax` for external composition or use `show=False` to get the axes.

### `vm.pl.qc_summary(data, *, kind="violin", metrics=None, key_added=None, order=None, palette="Set2", figsize=None, transformed=False, show=True, save=None)`

For the three default metrics, lays out distributions and combined
outcomes in a 2×2 grid. Custom fits or an explicit metric selection
resize the layout. The outcome panel summarizes the whole selected run
on the current object. Retained, flagged and undefined categories are
mutually exclusive. The distribution panels share group order and colors.
The outcome colors identify status. With `show=False`, returns the figure
and a tuple of active axes in reading order.

### `vm.pl.outlier_summary(data, *, key_added=None, percent=False, show=True, save=None, ...)`

Shows flagged and undefined counts or percentages by metric and batch.
Pass `order` for batch order, `palette` for colors, or `ax` for an existing
Matplotlib axes. With `show=False`, returns that axes. The combined bar counts
each cell at most once. Set `combined_only=True` for three exclusive
status counts per batch.

### `vm.pp.summarize_mad(data, *, key_added=None, include_combined=False)`

Returns a tidy DataFrame with one row per metric and fitted batch, or per
metric for pooled fits. `n_valid` counts finite input values at fit time.
`n_obs_fit`, `flagged_fit`, and `undefined_fit` describe the original fit.
`n_obs`, `flagged`, and `undefined` describe the observations passed to the
summary, including after subsetting. `fraction_flagged` and `flagged_pct` use classified observations as the
denominator and are missing when none were classified. The outlier plot's
percentage mode instead uses all current observations to show undefined
outcomes alongside flagged cells.
`include_combined=True` adds rows with unique flagged-cell counts and
counts of observations flagged by multiple metrics. Summing metric rows can
count the same cell more than once.

The schema version is in `params["schema_version"]`. Version 2 retains
the `thresholds` and `params` mappings and adds per-row fit diagnostics
and metadata describing the run. Thresholds `lower` and `upper` are
in transformed units. `lower_raw` and `upper_raw` are in input-column
units. The `mad` field is the chosen spread and `raw_mad` and
`scaled_mad` record both conventions. Version 1 metadata remains readable.

Export tables directly with pandas.

```python
summary = vm.pp.summarize_mad(adata, include_combined=True)
summary.to_csv("qc_summary.csv", index=False)
summary.to_excel("qc_summary.xlsx", index=False)  # Install openpyxl or xlsxwriter.
print(summary.to_markdown(index=False))  # Install tabulate.
```

### `vm.pp.mad_scale(x, *, axis=0, center=True, scale=True, constant=1.4826, na_rm=True, zero_mad="zero")`

Centers by the median and scales by the MAD times `constant`. Pass a NumPy
array, Series or DataFrame and receive the same container type. Use
`axis=0` for columns or `axis=1` for rows. `center` and `scale` enable
the two operations independently. `na_rm` controls whether NaNs are ignored
during estimation. `zero_mad` accepts `"zero"`, `"na"`, or `"error"`.
For AnnData, select a numeric array explicitly.

The legacy `import verymad as vm` remains supported. Both namespaces
expose the installed distribution version as `vm.__version__`.

## Design principles

- Metrics are selected explicitly.
- Tail directions are explicit: `lower`, `upper`, or `both`.
- Supported transforms are `none`, `log1p`, and `log10`.
- Missing and undefined classifications remain missing.
- Flagging and filtering are separate calls.
- veryMADpy does not calculate Scanpy QC metrics.
- Adaptive MAD thresholds are statistical heuristics, not biological decisions.

## Relationship to veryMAD

[veryMAD](https://github.com/Thokas99/veryMAD) is the R implementation and statistical reference. veryMADpy is its Python/scverse-native sibling. The statistical contract is intentionally aligned, with naming adapted to Python and Scanpy conventions rather than copied literally:

| R | Python |
| --- | --- |
| `mad_qc()` | `vm.pp.flag_mad_outliers()` |
| `margin` | `axis` |
| Seurat integration | AnnData integration |

Live R/Python parity tests run when R and the sibling reference package are available.

## Development

```bash
git clone https://github.com/Thokas99/veryMADpy.git
cd veryMADpy

python -m venv .venv
source .venv/bin/activate

python -m pip install -e ".[dev,test-scanpy,plot]"

pytest -q
ruff check .
ruff format --check .
```

On Windows, activate the environment with `.venv\\Scripts\\activate`.

## Citation

Cite veryMADpy as software using [CITATION.cff](CITATION.cff), or use GitHub's
**Cite this repository** button.

## License

MIT. See [LICENSE](LICENSE).
