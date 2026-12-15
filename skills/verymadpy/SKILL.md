---
name: verymadpy
description: Flag, summarise, filter and plot per-cell QC outliers with median-absolute-deviation (MAD) thresholds on AnnData or pandas using the veryMADpy Python package (`import verymadpy as vm`). Use this whenever the user wants MAD-based or robust outlier thresholds for single-cell QC metrics (total_counts, n_genes_by_counts, pct_counts_mt), sample-wise or batch-aware cell filtering, "adaptive" QC cutoffs instead of fixed ones, a port of scuttle `isOutlier`, or QC diagnostic violin/raincloud plots — even if they do not name veryMADpy.
---

# veryMADpy: MAD-based QC for AnnData / pandas

veryMADpy fits transparent thresholds to QC metrics that already exist in `.obs` (or a DataFrame), stores the flags and fitted cutoffs, and leaves the filtering decision to you. It does not recompute QC metrics or touch the expression matrix. Two import names work: `verymadpy` (preferred) and `verymad`.

## Setup

```bash
pip install veryMADpy            # core: numpy, pandas, anndata
pip install "veryMADpy[plot]"    # adds matplotlib + seaborn for vm.pl
```

Scanpy is optional and only needed to compute the metrics (`sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)`). If the project uses `uv`, use `uv add`.

## Core workflow

```python
import scanpy as sc
import verymadpy as vm

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)  # needs var["mt"] boolean
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")  # flags + fit stored on adata
table = vm.pp.summarize_mad(adata)  # one row per batch x metric
adata_filtered = vm.pp.filter(adata)  # returns a filtered copy
```

Review the summary before filtering. Flags are candidates for review, not verdicts: QC distributions also reflect real biology (rare or large cells, high-activity states).

## What each call does

- `pp.flag_mad_outliers(data, metrics=None, n_mads=None, transform=None, batch_key=None, min_n=5, zero_mad="na", mad_scale="scaled", key_added=None, overwrite=False, copy=False)`
  - Default policy: 4 scaled MADs, both tails of `log1p(total_counts)` and `log1p(n_genes_by_counts)`, upper tail of `pct_counts_mt` (warns and skips it if absent).
  - Writes `<metric>_mad_outlier` and a combined `mad_outlier` column to `.obs`, and the fit to `adata.uns["verymad"]`. For a DataFrame, pass `copy=True` and use the returned frame.
  - Passing `metrics` **replaces** the default set, and with it the defaults: omitted `n_mads` becomes **3** (not 4) and omitted `transform` is `none`, so set `transform="log1p"` on count metrics yourself and state the MAD count you used. Per-metric settings override the global `n_mads`/`transform`.
- `pp.summarize_mad(data, key_added=None, include_combined=False)` returns the fitted median, MAD, cutoffs and flagged/undefined counts per batch and metric.
- `pp.filter(data, key_added=None, na_policy="raise", copy=True)` uses the **stored** combined flag; it never refits. The default `na_policy="raise"` stops undefined cells from silently passing QC; choose `"keep"` or `"drop"` deliberately.
- `pp.mad_scale(x, axis=0, center=True, scale=True, constant=1.4826, na_rm=True, zero_mad="zero")` is a robust scaler for arrays, Series and DataFrames, independent of the QC workflow.
- Plotting (needs the `plot` extra): `pl.qc_summary(data, kind="violin")`, `pl.violin`, `pl.raincloud`, `pl.outlier_summary`. All read the stored fit (`key_added`) and take `show`/`save`; `violin` and `raincloud` also take `groupby`, `order` and `transformed`. Pass `show=False` to keep the figure for further edits.

## Custom policies

```python
vm.pp.flag_mad_outliers(
    adata,
    metrics={
        "total_counts": {"tail": "both", "transform": "log1p"},
        "pct_counts_mt": {"tail": "upper"},
    },
    n_mads=3,
    batch_key="sample_id",
    key_added="custom_qc",  # keep several fits side by side
)
vm.pp.summarize_mad(adata, key_added="custom_qc", include_combined=True)
```

Tails: `lower`, `upper`, `both`. Transforms: `none`, `log1p`, `log10`. Use the same `key_added` when calling `summarize_mad`, `filter` and the plots, otherwise they read the default fit.

## Choices that change results

- **Pooled vs sample-wise.** Without `batch_key` one threshold is fitted across all cells; with it, each batch gets its own median/MAD and cutoffs, applied only to that batch. Prefer sample-wise when libraries differ in depth or chemistry, and make sure each batch has at least `min_n` cells.
- **Scaled vs raw MAD.** `mad_scale="scaled"` multiplies the raw MAD by 1.4826, so 3 scaled MADs is about 4.45 raw MADs. When matching another pipeline (scuttle, Best Practices "5 MADs"), convert deliberately; do not assume the numbers are the same.
- **Undefined cells.** NaN metrics do not contribute to the fit and can leave a cell undefined; a metric with zero MAD is undefined under the default `zero_mad="na"` (`mad_scale` accepts `zero`, `na` or `error`). The combined flag is true if any metric flags, false only if all are defined and clear. Infinite values raise an error.
- **Reproducibility.** The fit is deterministic. Record the package version (`verymadpy.__version__`) and the policy next to filtered results.

## Common mistakes to avoid

- Expecting thresholds to be recomputed by `filter`, or re-running `flag_mad_outliers` on the same `key_added` (it raises unless `overwrite=True`).
- Treating the `pct_counts_mt` column as a fraction: it is a percentage unless converted; keep units consistent with the `metrics` you pass.
- Using the old `calculate_qc_metrics(out=False)` Scanpy argument; current Scanpy uses `inplace=True`.
- Reporting the flagged fraction as a quality verdict without checking per-sample rates in the summary table.

## Reference

Docs: https://thokas99.github.io/veryMADpy/ · Source: https://github.com/Thokas99/veryMADpy
