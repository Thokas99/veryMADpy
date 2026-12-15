# `vm.pl.violin`

Plot fitted metrics with lower (dashed) and upper (dotted) cutoffs.

## Signature

```python
def violin(
    data: ad.AnnData | pd.DataFrame,
    *,
    metrics: Sequence[str] | str | None = None,
    key_added: str | None = None,
    groupby: str | None = None,
    order: Sequence[str | None] | None = None,
    transformed: bool = False,
    inner: str | None = "box",
    show_thresholds: bool = True,
    palette: str | Sequence = "Set2",
    titles: Sequence[str] | None = None,
    figsize: tuple[float, float] | None = None,
    ax: Axes | Sequence[Axes] | np.ndarray | None = None,
    max_points: int | None = 2000,
    random_state: int = 0,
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
| `groupby` | `str | None` | `None` | Grouping column, defaulting to the fitted batch key. |
| `order` | `Sequence[str | None] | None` | `None` | Optional group order. Use None within order for a missing group label. |
| `transformed` | `bool` | `False` | Plot fitting units instead of the original metric units. |
| `inner` | `str | None` | `'box'` | Seaborn violin interior style. |
| `show_thresholds` | `bool` | `True` | Overlay stored thresholds. Batch cutoffs require the fitted grouping. |
| `palette` | `str | Sequence` | `'Set2'` | Seaborn palette or sequence of colors for groups. |
| `titles` | `Sequence[str] | None` | `None` | Optional title per metric. |
| `figsize` | `tuple[float, float] | None` | `None` | Figure dimensions. |
| `ax` | `Axes | Sequence[Axes] | np.ndarray | None` | `None` | One Matplotlib axes per metric, all in the same figure. |
| `max_points` | `int | None` | `2000` | Maximum finite values drawn per metric and group, or None to use all. |
| `random_state` | `int` | `0` | Seed for display sampling. Thresholds always use the full fit. |
| `show` | `bool` | `True` | Display the figure. |
| `save` | `str | Path | None` | `None` | Optional output path for the figure. |

### Returns

**tuple of matplotlib.axes.Axes or None**

One axes per metric when show is False.

### Raises

**ImportError**

If the optional plotting dependencies are not installed.

**KeyError**

If a requested metric, grouping column, or fitted run is missing.

**ValueError**

If the metric selection, group order, or display options are invalid.

### Notes

Metric values and fitted thresholds are read from the existing observation
table and stored fit. Thresholds are never refitted. In original units,
overlays use inverse-transformed stored thresholds; ``transformed=True``
plots and labels values in fitting units. Display subsampling controlled by
``max_points`` and ``random_state`` does not affect thresholds.

### See Also

- [raincloud](../pl/raincloud.md)
- [qc_summary](../pl/qc_summary.md)

### Examples

```python
import verymadpy as vm

axes = vm.pl.violin(adata, groupby="sample_id", show=False)
```

## Gallery

Default metrics with each sample's own lower (dashed) and upper (dotted) cutoffs.

```python
vm.pl.violin(adata, show=False)
```

![Default metrics with each sample's own lower (dashed) and upper (dotted) cutoffs.](../../assets/plots/violin-default.svg)

One metric in fitting units (log1p), where the cutoffs are symmetric.

```python
vm.pl.violin(adata, metrics=["total_counts"], transformed=True, show=False)
```

![One metric in fitting units (log1p), where the cutoffs are symmetric.](../../assets/plots/violin-transformed.svg)
