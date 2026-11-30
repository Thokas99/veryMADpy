# Three-call QC on 10x GEM-X PBMCs

Run from the repository root with Python 3.12 or later and Scanpy 1.13.
The script caches the verified filtered matrices, loads sparse counts, joins
the four donors by stable gene ID, and preserves Donor 1's vendor labels.

```bash
python -m pip install -e '.[plot,test-scanpy]'
python validation/pbmc.py
```

In a Python session, run the same workflow from the repository root.

```python
import scanpy as sc
import verymadpy as vm
from validation.pbmc import prepare

adata = prepare()
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
# Optional inspection with the plot extra.
# vm.pl.qc_summary(adata)
adata_filtered = vm.pp.filter(adata)
```

`adata.X` and `adata_filtered.X` contain unnormalized count data. The
source matrices already contain Cell Ranger–called cells. No additional
pre-filter or normalization is applied here. For an older Scanpy version
that accepts `inplace` in place of `out`, use `inplace=True` for the first call.

## Inspect before filtering

For a scripted run of the plots and named comparisons below, run
`MPLBACKEND=Agg python validation/pbmc.py --inspect`. Its figures are
written to the local cache.

Use the annotated original to review all observations and the fitted cutoffs.

```python
summary = vm.pp.summarize_mad(adata, include_combined=True)
print(summary[["batch", "metric", "flagged", "undefined", "fraction_flagged"]])
fig, axes = vm.pl.qc_summary(adata, save="pbmc-qc.svg", show=False)
vm.pl.qc_summary(adata, kind="raincloud", save="pbmc-raincloud.pdf", show=False)
summary.to_csv("pbmc-qc.csv", index=False)
```

Batch-aware QC flagged 2,051 of 22,203 cells here. No combined calls were
undefined, so the default `na_policy="raise"` allowed filtering. When a
fit does yield undefined flags, review the affected cells and choose
`na_policy="keep"` or `na_policy="drop"` explicitly.

## Compare the pooled fit or try a custom rule

Use separate run keys to keep the original batch fit available.

```python
vm.pp.flag_mad_outliers(adata, key_added="pooled")
vm.pp.flag_mad_outliers(
    adata,
    metrics={
        "total_counts": {"tail": "lower", "transform": "log1p", "n_mads": 4},
        "n_genes_by_counts": {"tail": "lower", "transform": "log1p", "n_mads": 4},
        "pct_counts_mt": {"tail": "upper", "n_mads": 5},
    },
    batch_key="sample_id",
    key_added="custom",
)
print(vm.pp.summarize_mad(adata, key_added="pooled"))
print(vm.pp.summarize_mad(adata, key_added="custom"))
```

The optional plots leave the statistical fit intact. Matched R scuttle
settings agreed on all metric flags in the pooled and batch runs.
The pooled and batch-aware policies flagged different cell sets, and
vendor labels were available only for Donor 1. Review
the donor-level plots and any trusted labels before using a fit for
biological inference. The custom cutoffs above demonstrate the API.
[Validation results and data provenance](validation/pbmc-gem-x.md)
