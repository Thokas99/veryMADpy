# `vm.pl.qc_summary`

Compose metric distributions and combined QC outcomes in one figure.

## Signature

```python
def qc_summary(
    data: ad.AnnData | pd.DataFrame,
    *,
    kind: str = "violin",
    metrics: Sequence[str] | str | None = None,
    key_added: str | None = None,
    order: Sequence[str | None] | None = None,
    palette: str | Sequence = "Set2",
    figsize: tuple[float, float] | None = None,
    transformed: bool = False,
    show: bool = True,
    save: str | Path | None = None,
) -> tuple[Figure, tuple[Axes, ...]] | None: ...
```

## Parameters

| Name | Type | Default | Description |
|---|---|---|---|
| `data` | `ad.AnnData | pd.DataFrame` | required | AnnData or DataFrame with an existing fitted QC run. |
| `kind` | `str` | `'violin'` | Distribution style: ``"violin"`` or ``"raincloud"``. |
| `metrics` | `Sequence[str] | str | None` | `None` | Metrics to display; defaults to those in the selected fitted run. |
| `key_added` | `str | None` | `None` | Run name. None selects the default run. |
| `order` | `Sequence[str | None] | None` | `None` | Shared order for batch groups in distribution and outcome panels. |
| `palette` | `str | Sequence` | `'Set2'` | Seaborn palette or sequence of colors shared across groups. |
| `figsize` | `tuple[float, float] | None` | `None` | Figure dimensions in inches. |
| `transformed` | `bool` | `False` | Plot distributions in fitted transformation units. |
| `show` | `bool` | `True` | Display the figure. If False, return the figure and active axes. |
| `save` | `str | Path | None` | `None` | Optional SVG, PDF, or PNG output path. |

### Returns

**tuple of matplotlib.figure.Figure and tuple of matplotlib.axes.Axes, or None**

The figure and active axes in reading order when ``show=False``; the combined outcome axes are last.

### Raises

**ImportError**

If the optional plotting dependencies are not installed.

**KeyError**

If the fitted run or a requested metric is missing.

**ValueError**

If ``kind`` or the metric selection is invalid.

### Notes

Metric panels use the stored thresholds and the current observation
distributions. The outcome panel covers the full selected run on the
supplied object, even when ``metrics`` selects only some distribution
panels. No statistics are refit and the input is not modified.

### See Also

- [violin](../pl/violin.md)
- [raincloud](../pl/raincloud.md)
- [outlier_summary](../pl/outlier_summary.md)

### Examples

```python
import verymadpy as vm

fig, axes = vm.pl.qc_summary(adata, kind="raincloud", show=False)
```

## Gallery

Distributions and combined outcomes in one figure.

```python
vm.pl.qc_summary(adata, kind="violin", show=False)
```

![Distributions and combined outcomes in one figure.](../../assets/plots/qc-summary-violin.svg)

The same review with raincloud panels.

```python
vm.pl.qc_summary(adata, kind="raincloud", show=False)
```

![The same review with raincloud panels.](../../assets/plots/qc-summary-raincloud.svg)
