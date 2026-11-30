# Quality control

## Prepare observation metrics

veryMADpy works on observation-level values already stored in `adata.obs`. In a Scanpy workflow, identify mitochondrial features in `adata.var` and calculate the QC columns before flagging:

```python
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
```

Use a raw-count matrix or an appropriate count layer for metric calculation. `calculate_qc_metrics()` can also add `log1p_total_counts` and `log1p_n_genes_by_counts`; the veryMADpy defaults read the unlogged columns and apply `log1p` internally to those two metrics. Scanpy 1.13 introduced `out=False`; use `inplace=True` with older supported versions.

Scanpy is not a veryMADpy dependency. If QC metrics are calculated elsewhere, provide the equivalent numeric columns directly in `adata.obs` or a pandas DataFrame.

## Flag, inspect, and filter

```python
vm.pp.flag_mad_outliers(adata)
summary = vm.pp.summarize_mad(adata, include_combined=True)
```

By default, `flag_mad_outliers()` uses four scaled MADs in both tails of `total_counts` and `n_genes_by_counts` after `log1p`, and an upper-tail four-scaled-MAD rule for `pct_counts_mt`. The two count metrics are required. If mitochondrial percentage is absent, veryMADpy warns and fits the two core metrics. Custom names and a complete replacement policy are supported through `metrics`.

The combined `mad_outlier` flag is true if any metric flags the observation, false if all metric flags are defined and false, and undefined otherwise. Undefined classifications raise during filtering unless you select a policy:

```python
adata_filtered = vm.pp.filter(adata, na_policy="keep")
```

`keep` retains undefined observations; `drop` removes them. Neither policy changes the fitted thresholds. The default `copy=True` returns a filtered copy; use `copy=False` for in-place AnnData filtering. veryMADpy does not automatically remove cells, filter genes, or normalize expression.

Review distributions and per-metric flags before filtering. A high count can indicate a doublet, but it can also reflect a large or transcriptionally active cell. QC flags are statistical candidates, not biological labels.
