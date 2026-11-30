# API reference

The signatures below are checked against the exported Python functions by a small pytest test. Keep this block synchronized when the public API changes.

<!-- api-signatures:start -->
```text
vm.pp.flag_mad_outliers(data, *, metrics=None, n_mads=None, transform=None, min_n=5, zero_mad='na', overwrite=False, copy=False, batch_key=None, mad_scale='scaled', key_added=None)
vm.pp.filter(data, *, key_added=None, na_policy='raise', copy=True)
vm.pp.summarize_mad(data, *, key_added=None, include_combined=False)
vm.pp.mad_scale(x, *, axis=0, center=True, scale=True, constant=1.4826, na_rm=True, zero_mad='zero')
vm.pl.violin(data, *, metrics=None, key_added=None, groupby=None, order=None, transformed=False, inner='box', show_thresholds=True, palette='Set2', titles=None, figsize=None, ax=None, max_points=2000, random_state=0, show=True, save=None)
vm.pl.raincloud(data, *, metrics=None, key_added=None, groupby=None, order=None, transformed=False, show_thresholds=True, palette='Set2', titles=None, figsize=None, ax=None, max_points=1000, seed=0, show=True, save=None)
vm.pl.outlier_summary(data, *, key_added=None, percent=False, combined_only=False, order=None, palette=('#a03526', '#747983'), figsize=None, ax=None, show=True, save=None)
vm.pl.qc_summary(data, *, kind='violin', metrics=None, key_added=None, order=None, palette='Set2', figsize=None, transformed=False, show=True, save=None)
```
<!-- api-signatures:end -->

All functions are exported from `verymadpy.pp` or `verymadpy.pl`; the legacy top-level imports remain available for compatibility. AnnData flagging operates on `adata.obs` and stores fitted metadata under `adata.uns["verymad"]` (or under the named run key). DataFrame flagging writes flags to the frame and stores metadata in `DataFrame.attrs`. Plotting is optional and requires the `plot` extra.

## `vm.pp.flag_mad_outliers`

Fit pooled or batch-specific robust thresholds and annotate potential outliers. Returns `None` for in-place AnnData operation; `copy=True` returns a modified AnnData copy. DataFrame input always returns a copy.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `data` | AnnData or pandas DataFrame | required | Metrics are read from `adata.obs` or columns. |
| `metrics` | sequence, mapping, or `None` | `None` | `None` uses the built-in Scanpy QC policy. Explicit names default to two-sided flags; mappings accept `tail`, `transform`, `n_mads`, and `mad_scale` per metric. |
| `n_mads` | float or `None` | `None` | Three for explicit metrics; four for the default policy. Per-metric values override this setting. |
| `transform` | string, mapping, or `None` | `None` | `none`, `log1p`, or `log10`. Default-policy count metrics use `log1p`; explicit metrics use `none`. |
| `min_n` | positive integer | `5` | Minimum finite observations required per fit group. |
| `zero_mad` | `na`, `zero`, `error` | `na` | Behavior when fitted MAD is zero. |
| `overwrite` | bool | `False` | Allow replacing flags or metadata for the selected run. |
| `copy` | bool | `False` | Return a modified AnnData copy when true; DataFrames always return a new frame. |
| `batch_key` | string or `None` | `None` | Observation column for independent batch fits. |
| `mad_scale` | `scaled` or `raw` | `scaled` | Global MAD convention; a metric can override it. |
| `key_added` | string or `None` | `None` | Named QC run; default names preserve legacy output columns. |

The default policy requires `total_counts` and `n_genes_by_counts`; missing `pct_counts_mt` produces a warning and omits only that metric. It writes one nullable Boolean column per metric and a combined flag. Raises `TypeError`, `ValueError`, or `KeyError` for invalid input, configuration, or missing metrics.

```python
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
```

## `vm.pp.filter`

Filter observations using the combined flag already present for the selected fit. It never refits thresholds. The selected run's metadata records before/after and batch-level filtering counts. AnnData filtering preserves order and the rest of the annotated object; DataFrame filtering preserves row order and attributes.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `data` | AnnData or pandas DataFrame | required | Object previously annotated by `flag_mad_outliers`. |
| `key_added` | string or `None` | `None` | Run to consume. |
| `na_policy` | `raise`, `keep`, `drop` | `raise` | Handling for undefined combined flags. |
| `copy` | bool | `True` | Return a filtered copy. `False` filters in place and returns `None`. |

Raises `KeyError` if no fitted run or combined flag exists, and `ValueError` if undefined classifications remain under the default policy. Each call prints the retained and removed observation counts. In-place DataFrame filtering depends on a pandas private method; use `copy=True` for the portable DataFrame contract.

```python
filtered = vm.pp.filter(adata, na_policy="keep")
```

## `vm.pp.summarize_mad`

Return one tidy pandas row per fitted metric and batch. `n_obs_fit`, `n_valid`, `flagged_fit`, and `undefined_fit` describe the original fit (`n_valid` retains its historical column name); `n_obs`, `flagged`, and `undefined` describe the supplied object's current flags. `include_combined=True` adds unique combined counts, including cells flagged by multiple metrics. `fraction_flagged` and `flagged_pct` use classified observations as the denominator.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `data` | AnnData or pandas DataFrame | required | Object with the selected fitted run and flags. |
| `key_added` | string or `None` | `None` | Run to summarize. |
| `include_combined` | bool | `False` | Add combined outcome rows. |

```python
summary = vm.pp.summarize_mad(adata, include_combined=True)
```

## `vm.pp.mad_scale`

Numerically center and/or scale a NumPy array, pandas Series, or DataFrame using medians and MAD. This utility is not an AnnData operation. It preserves the input container type.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `x` | ndarray, Series, DataFrame | required | Numeric values. Infinite values are rejected. |
| `axis` | 0 or 1 | `0` | Scale columns (`0`) or rows (`1`). Ignored for vectors. |
| `center` | bool | `True` | Subtract the median. |
| `scale` | bool | `True` | Divide by MAD times `constant`. |
| `constant` | positive float | `1.4826` | MAD scaling factor; use `1` for raw MAD. |
| `na_rm` | bool | `True` | Ignore missing values when estimating center/spread. |
| `zero_mad` | `zero`, `na`, `error` | `zero` | Handling of a zero-MAD slice. |

```python
scaled = vm.pp.mad_scale(adata.obs["total_counts"])
```

## `vm.pl.violin` and `vm.pl.raincloud`

Both functions read existing metric columns and stored thresholds; neither refits thresholds. They infer metrics and the fitted batch key from the selected run. `groupby` can override the display grouping. Batch-specific thresholds are shown only when the displayed grouping matches the fitted batch key. `transformed=True` displays fitting-scale values. Lower and upper cutoffs are drawn with distinct line styles.

Fitted `median`, `mad`, `lower`, and `upper` values are in transformed units; `lower_raw` and `upper_raw` are inverse-transformed to the metric's original units.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `data` | AnnData or pandas DataFrame | required | Object with fitted metadata, flags, and metric columns. |
| `metrics` | sequence, string, or `None` | `None` | Metrics to display; defaults to fitted metrics. |
| `key_added` | string or `None` | `None` | Fitted run. |
| `groupby` | string or `None` | `None` | Grouping column; defaults to the fit's batch key. |
| `order` | sequence or `None` | `None` | Explicit group order. |
| `transformed` | bool | `False` | Plot in transformed fit units. |
| `show_thresholds` | bool | `True` | Draw saved cutoffs when defined. Applies to violin and raincloud. |
| `inner` | string or `None` | `box` | Violin interior style. Applies to violin. |
| `palette` | Seaborn palette or sequence | `Set2` | Group colors. |
| `titles` | sequence or `None` | `None` | One panel title per metric. |
| `figsize` | tuple or `None` | `None` | Figure dimensions. |
| `ax` | Matplotlib axes or sequence | `None` | Axes for external composition. |
| `max_points` | positive integer or `None` | `2000` / `1000` | Maximum displayed points per metric/group. Violin subsamples its distributions; raincloud uses all data for density/boxplot and samples jittered points only. |
| `random_state` / `seed` | integer | `0` | Reproducible display sampling. |
| `show` | bool | `True` | Display the figure. With false, return axes. |
| `save` | path or `None` | `None` | Export to SVG, PDF, or PNG by extension. |

`violin()` returns a tuple of axes when `show=False`; `raincloud()` has the same return convention. `save` writes the figure with a tight bounding box. Both require the optional plotting dependencies.

```python
axes = vm.pl.violin(adata, show=False)
axes = vm.pl.raincloud(adata, show=False)
```

## `vm.pl.outlier_summary`

Plot per-metric flags and undefined classifications, or mutually exclusive combined outcomes. The summary uses all current observations in each batch as the denominator for percentages, including undefined outcomes.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `data` | AnnData or pandas DataFrame | required | Object with the selected QC run. |
| `key_added` | string or `None` | `None` | Run to plot. |
| `percent` | bool | `False` | Show percentage of all current observations in each group. |
| `combined_only` | bool | `False` | Show retained, flagged, and undefined combined categories. |
| `order` | sequence or `None` | `None` | Batch order. |
| `palette` | palette or sequence | `("#a03526", "#747983")` | Colors for flags and undefined outcomes. |
| `figsize` | tuple or `None` | `None` | Figure dimensions. |
| `ax` | Matplotlib axes or `None` | `None` | Axes for external composition. |
| `show` | bool | `True` | Display the plot; false returns axes. |
| `save` | path or `None` | `None` | Export to SVG, PDF, or PNG by extension. |

Per-metric bars may overlap across metrics; they are not exclusive categories. `combined_only=True` displays disjoint retained, flagged, and undefined outcomes. Returns one axes when `show=False`.

```python
ax = vm.pl.outlier_summary(adata, percent=True, combined_only=True, show=False)
```

## `vm.pl.qc_summary`

Compose distribution panels and combined outcomes on a Matplotlib figure. For the default three-metric policy this is a 2×2 layout; custom metrics adjust the grid. The outcome panel always summarizes the full selected run. With `show=False`, returns `(figure, axes)` in reading order, with combined outcomes last.

| Parameter | Type | Default | Description |
|---|---|---:|---|
| `data` | AnnData or pandas DataFrame | required | Object with the selected QC run and metric columns. |
| `kind` | `violin` or `raincloud` | `violin` | Distribution panel type. |
| `metrics` | sequence, string, or `None` | `None` | Metrics to display; defaults to fitted metrics. |
| `key_added` | string or `None` | `None` | Fitted run. |
| `order` | sequence or `None` | `None` | Shared batch order. |
| `palette` | Seaborn palette or sequence | `Set2` | Shared group colors. |
| `figsize` | tuple or `None` | `None` | Figure dimensions. |
| `transformed` | bool | `False` | Plot distribution panels in fit units. |
| `show` | bool | `True` | Display the composed figure. |
| `save` | path or `None` | `None` | Export to SVG, PDF, or PNG by extension. |

```python
fig, axes = vm.pl.qc_summary(adata, kind="raincloud", show=False)
```
