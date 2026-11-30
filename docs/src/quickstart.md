# Quick start

This example creates a small synthetic count matrix, calculates Scanpy QC metrics, flags outliers per sample, and returns a filtered copy. The count matrix has 500 genes so Scanpy's default `percent_top` settings are valid.

```python
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import verymadpy as vm

rng = np.random.default_rng(0)
counts = rng.negative_binomial(1, 0.55, size=(80, 500))
obs = pd.DataFrame(
    {"sample_id": pd.Categorical(["sample_A"] * 40 + ["sample_B"] * 40)},
    index=[f"cell_{i}" for i in range(counts.shape[0])],
)
var_names = [f"gene_{i}" for i in range(counts.shape[1])]
var_names[:50] = [f"MT-GENE_{i}" for i in range(50)]
var = pd.DataFrame(index=var_names)
var["mt"] = var.index.str.startswith("MT-")
adata = ad.AnnData(X=counts, obs=obs, var=var)

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
adata_filtered = vm.pp.filter(adata)
```

For a real dataset, provide a Boolean `adata.var["mt"]` annotation and calculate QC metrics from count data first. veryMADpy reads the standard Scanpy columns `total_counts`, `n_genes_by_counts`, and `pct_counts_mt`; it does not transform Scanpy's precomputed `log1p_*` columns, so counts are not logged twice.

The example was verified with Scanpy 1.13.0, which supports the `out=False` convention shown above. With the tested Scanpy 1.11.5 and 1.12.6 interfaces, use `inplace=True` instead. If any combined classifications are undefined, filtering raises by default; review those observations and select `na_policy="keep"` or `"drop"` explicitly.

For existing `AnnData` or DataFrame objects, start directly at `flag_mad_outliers`. See [single-sample QC](guide/quality-control.md), [sample-aware QC](guide/sample-aware-qc.md), and [diagnostics](guide/diagnostics.md) for review steps.
