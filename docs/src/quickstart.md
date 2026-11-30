# Quick start

Create a small count-based AnnData object and annotate mitochondrial genes:

<!-- docs-run -->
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
```

Then calculate metrics, flag candidate outliers by sample, and return a filtered copy:

<!-- docs-run -->
```python
# Three-call QC workflow
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
adata_filtered = vm.pp.filter(adata)
```

The example uses the standard Scanpy observation columns `total_counts`, `n_genes_by_counts`, and `pct_counts_mt`. veryMADpy reads these values from `.obs`; it does not use Scanpy's precomputed `log1p_*` columns, so the default count transformations are applied once.

The example was checked with Scanpy 1.13.0, which supports `out=False`. For Scanpy versions whose `calculate_qc_metrics()` signature does not include `out`, use `inplace=True`. See [single-cell QC](guide/quality-control.md) for inspection and undefined classifications.
