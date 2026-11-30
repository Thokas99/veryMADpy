# Sample-aware QC

When samples have different technical distributions, fitting thresholds independently can make QC more interpretable than pooling all observations. Supply a string or categorical column with `batch_key`:

```python
vm.pp.flag_mad_outliers(adata, batch_key="sample_id", key_added="sample_qc")
summary = vm.pp.summarize_mad(
    adata,
    key_added="sample_qc",
    include_combined=True,
)
```

For each observed sample, veryMADpy fits its own median, MAD, and metric-specific thresholds, then applies those thresholds to observations in that sample. Observation order is preserved. Empty categorical levels are ignored. Missing batch labels, groups below `min_n` (five valid values by default), and all-missing metrics remain undefined; veryMADpy does not silently substitute pooled thresholds.

Inspect fitted cutoffs and current flag rates by sample before filtering:

```python
fig, axes = vm.pl.qc_summary(adata, key_added="sample_qc", show=False)
vm.pl.outlier_summary(adata, key_added="sample_qc", percent=True)
```

QC distributions can reflect real biology as well as technical quality. A sample with a narrow or distinct biological population can therefore have a different outlier rate even when thresholds are fit sample-wise. Do not assume that a uniform retention rate is the correct target.

With `groupby=None`, plots use the fit's batch key. If you choose a different grouping column, batch-specific thresholds are not overlaid because they do not correspond to the displayed groups. Named runs keep pooled, per-sample, and custom fits separate; pass the same `key_added` value to summaries, plots, and filtering.
