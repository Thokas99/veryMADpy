# `vm.pl.raincloud`

Draw QC distributions as half violins, boxplots, and jittered points.

## Signature

```python
def raincloud(
    data: ad.AnnData | pd.DataFrame,
    *,
    metrics: Sequence[str] | str | None = None,
    key_added: str | None = None,
    groupby: str | None = None,
    order: Sequence[str | None] | None = None,
    transformed: bool = False,
    show_thresholds: bool = True,
    palette: str | Sequence = "Set2",
    titles: Sequence[str] | None = None,
    figsize: tuple[float, float] | None = None,
    ax: Axes | Sequence[Axes] | np.ndarray | None = None,
    max_points: int | None = 1000,
    seed: int = 0,
    show: bool = True,
    save: str | Path | None = None,
) -> tuple[Axes, ...] | None: ...
```

## Parameters

| Name | Type | Default | Description |
|---|---|---|---|
| `data` | `ad.AnnData | pd.DataFrame` | required | AnnData or DataFrame with an existing fit and its metric columns. |
| `metrics` | `Sequence[str] | str | None` | `None` | Observation columns, defaulting to the metrics in the stored fit. |
| `key_added` | `str | None` | `None` | Run name. None selects the default run. |
| `groupby` | `str | None` | `None` | Grouping column; defaults to the fitted batch key. |
| `order` | `Sequence[str | None] | None` | `None` | Optional group order. Use None for the missing group label. |
| `transformed` | `bool` | `False` | Plot values in fitting units instead of original metric units. |
| `show_thresholds` | `bool` | `True` | Overlay defined thresholds from the stored fit. |
| `palette` | `str | Sequence` | `'Set2'` | Seaborn palette or sequence of colors for groups. |
| `titles` | `Sequence[str] | None` | `None` | Optional title for each metric panel. |
| `figsize` | `tuple[float, float] | None` | `None` | Figure dimensions in inches when axes are created internally. |
| `ax` | `Axes | Sequence[Axes] | np.ndarray | None` | `None` | Matplotlib axes, one per metric, belonging to the same figure. |
| `max_points` | `int | None` | `1000` | Maximum jittered points per metric and group, or None to draw all. |
| `seed` | `int` | `0` | Random seed for reproducible point subsampling and jitter. |
| `show` | `bool` | `True` | Display the figure. If False, return the axes. |
| `save` | `str | Path | None` | `None` | Optional SVG, PDF, or PNG output path. |

### Returns

**tuple of matplotlib.axes.Axes or None**

One axes per metric when ``show=False``.

### Raises

**ImportError**

If the optional plotting dependencies are not installed.

**KeyError**

If a requested metric, grouping column, or fitted run is missing.

**ValueError**

If the metric selection, group order, or display options are invalid.

### Notes

Density and boxplot statistics use every finite observation. ``max_points``
limits only the rasterized jittered points. Stored thresholds are not
refitted. Plotting reads the observation table and fit metadata without
changing them.

### See Also

- [violin](../pl/violin.md)
- [qc_summary](../pl/qc_summary.md)

### Examples

```python
import verymadpy as vm

axes = vm.pl.raincloud(adata, max_points=500, seed=1, show=False)
```

## Gallery

Half violin, boxplot and sampled points; density and box use every cell.

```python
vm.pl.raincloud(adata, max_points=300, seed=0, show=False)
```

![Half violin, boxplot and sampled points; density and box use every cell.](../../assets/plots/raincloud-default.svg)

A single metric without threshold lines.

```python
vm.pl.raincloud(adata, metrics=["pct_counts_mt"], show_thresholds=False, show=False)
```

![A single metric without threshold lines.](../../assets/plots/raincloud-mito.svg)
