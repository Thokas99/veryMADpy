# Custom metrics and thresholds

Pass metric names as a sequence for two-sided flags, or use a mapping to set tail direction and metric-specific options. Metrics must be numeric columns in `adata.obs` or a DataFrame.

```python
vm.pp.flag_mad_outliers(
    adata,
    metrics={
        "total_counts": {"tail": "both", "transform": "log1p", "n_mads": 4},
        "n_genes_by_counts": {"tail": "both", "transform": "log1p", "n_mads": 4},
        "pct_counts_mito": {"tail": "upper", "n_mads": 4},
    },
    batch_key="sample_id",
    mad_scale="scaled",
    key_added="custom_qc",
)
```

The mapping fully replaces the default metric set. It also allows a custom mitochondrial metric name. Global values provide defaults; a per-metric setting overrides the corresponding global value. Valid tails are `lower`, `upper`, and `both`. Valid transforms are `none`, `log1p`, and `log10`.

| Setting | Global option | Per-metric option | Default |
|---|---|---|---|
| Distance | `n_mads` | `n_mads` | Three for explicit metrics; four for the built-in policy |
| Transform | `transform` | `transform` | `log1p` for the two built-in count metrics; `none` otherwise |
| MAD convention | `mad_scale` | `mad_scale` | `scaled` |
| Tail | — | `tail` | `both` for explicit metrics; policy-specific in the built-in configuration |

The transforms reject values outside their domains: `log1p` requires nonnegative input and `log10` requires positive input. There is no built-in logit transform. For proportional metrics, create a clearly named transformed column with an explicit boundary or pseudocount policy, then pass that column as a regular metric. Do not silently clip percentages or infer whether values are proportions or percentages.

`mad_scale="scaled"` uses `1.4826 × raw_MAD`; `mad_scale="raw"` uses the unscaled median absolute deviation. For the same metric, three scaled MADs are about 4.4478 raw MADs, and five raw MADs are about 3.3725 scaled MADs. These conventions are not interchangeable without adjusting `n_mads`.

With a named run, flags use the run name (for example, `custom_qc`) and metadata is stored in the corresponding `adata.uns` entry or DataFrame `attrs`. Existing output columns require `overwrite=True` before they can be replaced.
