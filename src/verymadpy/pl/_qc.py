from __future__ import annotations

import warnings
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from verymad._shared import fitted_run, groups_for, numeric_values, transform_values
from verymad.pp import summarize_mad

if TYPE_CHECKING:
    import anndata as ad
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

__all__ = ["outlier_summary", "qc_summary", "raincloud", "violin"]


def dependencies():
    try:
        import seaborn
        from matplotlib import pyplot
    except ImportError as exc:
        raise ImportError("Install veryMADpy[plot] to use vm.pl.") from exc
    return pyplot, seaborn


def finish(figure, result, show, save):
    if save is not None:
        figure.savefig(save, bbox_inches="tight")
    if show:
        dependencies()[0].show()
        return None
    return result


def group_label(group, pooled=False):
    if pooled:
        return "All observations"
    return "(missing group)" if group is None else str(group)


def group_order(groups, order, label):
    selected = list(groups if order is None else order)
    if len(set(selected)) != len(selected) or not groups.keys() >= set(selected):
        raise ValueError(f"`order` must contain distinct observed {label} labels.")
    return selected


def metric_names(run, metrics):
    if metrics is None:
        metrics = run.get("params", {}).get("metric_names")
        if metrics is None:
            metrics = dict.fromkeys(run["thresholds"].get("metric", []))
    names = [metrics] if isinstance(metrics, str) else list(metrics)
    if (
        not names
        or any(not isinstance(name, str) for name in names)
        or len(set(names)) != len(names)
    ):
        raise ValueError("Supply one or more distinct metric column names.")
    return names


def legend(axis):
    axis.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))


def sample(values, cap, rng):
    return (
        rng.choice(values, cap, replace=False) if cap is not None and len(values) > cap else values
    )


def cloud(axis, values, slot, color, cap, rng):
    from matplotlib.patches import Rectangle

    low, high = values.min(), values.max()
    if high > low:
        violin = axis.violinplot(values, positions=[slot], widths=0.82, showextrema=False)
        (body,) = violin["bodies"]
        body.set(facecolor=color, alpha=0.65)
        body.set_clip_path(
            Rectangle((slot - 0.42, low), 0.42, high - low, transform=axis.transData)
        )
    axis.boxplot(
        values,
        positions=[slot + 0.06],
        widths=0.10,
        showfliers=False,
        manage_ticks=False,
        patch_artist=True,
        boxprops={"facecolor": "white"},
        medianprops={"color": "#25303b"},
    )
    dots = sample(values, cap, rng)
    jitter = rng.uniform(0.15, 0.36, size=len(dots))
    axis.scatter(
        jitter + slot,
        dots,
        s=5,
        color=color,
        alpha=0.48,
        linewidths=0,
        rasterized=True,
        label="_observations",
    )


def cutoffs(axis, rows, slots, batched, transformed):
    for side, style, color in (("lower", "--", "#235789"), ("upper", ":", "#a03526")):
        field = side if transformed else f"{side}_raw"
        label = f"{side.title()} cutoff"
        for row in rows:
            value = row.get(field)
            if value is None or not np.isfinite(value):
                continue
            if not batched:
                axis.axhline(value, label=label, linestyle=style, color=color)
                break
            group = row["batch"]
            position = slots.get(None if pd.isna(group) else group)
            if position is not None:
                axis.plot(
                    [position - 0.38, position + 0.38],
                    [value] * 2,
                    label=label,
                    linewidth=2,
                    linestyle=style,
                    color=color,
                )
                label = None


def distribution(
    data,
    metrics,
    key_added,
    groupby,
    order,
    transformed,
    inner,
    show_thresholds,
    palette,
    titles,
    figsize,
    ax,
    max_points,
    seed,
    show,
    save,
    *,
    rain=False,
):
    plt, sns = dependencies()
    table, run = fitted_run(data, key_added)
    params = run.get("params", {})
    batch = params.get("batch_key") or None
    groupby = groupby or batch
    names = metric_names(run, metrics)
    report = summarize_mad(data, key_added=key_added) if show_thresholds else pd.DataFrame()
    if titles is not None and len(titles) != len(names):
        raise ValueError("Supply one title per metric.")
    if max_points is not None and (
        type(max_points) is bool or not isinstance(max_points, int) or max_points < 1
    ):
        raise ValueError("`max_points` must be a positive integer or None.")
    groups = groups_for(table, groupby, plotting=True)
    order = group_order(groups, order, "group")
    if show_thresholds and batch is not None and batch != groupby:
        warnings.warn(
            "Batch thresholds are hidden because groupby differs from the fitted batch key.",
            UserWarning,
            stacklevel=3,
        )
        show_thresholds = False
    if ax is None:
        figure, grid = plt.subplots(
            1,
            len(names),
            squeeze=False,
            layout="constrained",
            figsize=figsize or (3.8 * len(names), 4),
        )
        axes = tuple(grid.flat)
    else:
        axes = tuple(np.asarray(ax, dtype=object).flat)
        if len(axes) != len(names) or any(axis.figure is not axes[0].figure for axis in axes):
            raise ValueError("Supply one axes per metric, all in the same figure.")
        figure = axes[0].figure

    rng = np.random.default_rng(seed)
    colors = sns.color_palette(palette, n_colors=max(1, len(order)))
    ticks = list(range(len(order)))
    slots = dict(zip(order, ticks))
    for index, (axis, metric) in enumerate(zip(axes, names)):
        values = numeric_values(table[metric], metric)
        rows = report.loc[report.metric == metric].to_dict("records") if len(report) else []
        method = rows[0]["transform"] if rows else params.get("transform", {}).get(metric, "none")
        chunks = {}
        for group, slot in slots.items():
            subset = values[groups[group]]
            subset = subset[np.isfinite(subset)]
            if not rain:
                subset = sample(subset, max_points, rng)
            if transformed:
                subset = transform_values(subset, method, metric)
            if len(subset):
                chunks[slot] = subset
                if rain:
                    cloud(axis, subset, slot, colors[slot], max_points, rng)
        if not chunks:
            axis.text(
                0.5, 0.5, "No finite values", ha="center", va="center", transform=axis.transAxes
            )
        elif not rain:
            slots_array = np.repeat(list(chunks), [len(chunk) for chunk in chunks.values()])
            plot_data = pd.DataFrame(
                {"group": slots_array, "value": np.concatenate(list(chunks.values()))}
            )
            sns.violinplot(
                data=plot_data,
                x="group",
                y="value",
                hue="group",
                order=ticks,
                hue_order=ticks,
                palette=colors,
                inner=inner,
                cut=0,
                legend=False,
                ax=axis,
            )
        if show_thresholds:
            cutoffs(axis, rows, slots, batch is not None, transformed)
        if axis.get_legend_handles_labels()[0]:
            legend(axis)
        axis.set(
            title=metric.replace("_", " ") if titles is None else titles[index],
            ylabel=f"{method} units" if transformed else "Original units",
            xlabel=groupby.replace("_", " ") if groupby else "",
        )
        axis.spines[["top", "right"]].set_visible(False)
        if rain and order:
            axis.set_xlim(-0.5, len(order) - 0.5)
        axis.set_xticks(ticks, [group_label(group, groupby is None) for group in order])
        if len(order) > 4:
            axis.tick_params(axis="x", labelrotation=30)
    return finish(figure, axes, show, save)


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
) -> tuple[Axes, ...] | None:
    """Plot fitted metrics with lower (dashed) and upper (dotted) cutoffs.

    Parameters
    ----------
    data
        AnnData or DataFrame with an existing fit and its metric columns.
    metrics
        Observation columns, defaulting to the metrics in the stored fit.
    key_added
        Run name. None selects the default run.
    groupby
        Grouping column, defaulting to the fitted batch key.
    order
        Optional group order. Use None within order for a missing group label.
    transformed
        Plot fitting units instead of the original metric units.
    inner
        Seaborn violin interior style.
    show_thresholds
        Overlay stored thresholds. Batch cutoffs require the fitted grouping.
    palette
        Seaborn palette or sequence of colors for groups.
    titles
        Optional title per metric.
    figsize
        Figure dimensions.
    ax
        One Matplotlib axes per metric, all in the same figure.
    max_points
        Maximum finite values drawn per metric and group, or None to use all.
    random_state
        Seed for display sampling. Thresholds always use the full fit.
    show
        Display the figure.
    save
        Optional output path for the figure.

    Returns
    -------
    tuple of matplotlib.axes.Axes or None
        One axes per metric when show is False.

    Raises
    ------
    ImportError
        If the optional plotting dependencies are not installed.
    KeyError
        If a requested metric, grouping column, or fitted run is missing.
    ValueError
        If the metric selection, group order, or display options are invalid.

    Notes
    -----
    Metric values and fitted thresholds are read from the existing observation
    table and stored fit. Thresholds are never refitted. In original units,
    overlays use inverse-transformed stored thresholds; ``transformed=True``
    plots and labels values in fitting units. Display subsampling controlled by
    ``max_points`` and ``random_state`` does not affect thresholds.

    See Also
    --------
    raincloud : Add jittered individual observations.
    qc_summary : Compose metric distributions and combined outcomes.

    Examples
    --------
    >>> import verymadpy as vm
    >>> axes = vm.pl.violin(adata, groupby="sample_id", show=False)
    """
    return distribution(
        data,
        metrics,
        key_added,
        groupby,
        order,
        transformed,
        inner,
        show_thresholds,
        palette,
        titles,
        figsize,
        ax,
        max_points,
        random_state,
        show,
        save,
    )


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
) -> tuple[Axes, ...] | None:
    """Draw QC distributions as half violins, boxplots, and jittered points.

    Parameters
    ----------
    data
        AnnData or DataFrame with an existing fit and its metric columns.
    metrics
        Observation columns, defaulting to the metrics in the stored fit.
    key_added
        Run name. None selects the default run.
    groupby
        Grouping column; defaults to the fitted batch key.
    order
        Optional group order. Use None for the missing group label.
    transformed
        Plot values in fitting units instead of original metric units.
    show_thresholds
        Overlay defined thresholds from the stored fit.
    palette
        Seaborn palette or sequence of colors for groups.
    titles
        Optional title for each metric panel.
    figsize
        Figure dimensions in inches when axes are created internally.
    ax
        Matplotlib axes, one per metric, belonging to the same figure.
    max_points
        Maximum jittered points per metric and group, or None to draw all.
    seed
        Random seed for reproducible point subsampling and jitter.
    show
        Display the figure. If False, return the axes.
    save
        Optional SVG, PDF, or PNG output path.

    Returns
    -------
    tuple of matplotlib.axes.Axes or None
        One axes per metric when ``show=False``.

    Raises
    ------
    ImportError
        If the optional plotting dependencies are not installed.
    KeyError
        If a requested metric, grouping column, or fitted run is missing.
    ValueError
        If the metric selection, group order, or display options are invalid.

    Notes
    -----
    Density and boxplot statistics use every finite observation. ``max_points``
    limits only the rasterized jittered points. Stored thresholds are not
    refitted. Plotting reads the observation table and fit metadata without
    changing them.

    See Also
    --------
    violin : Plot distributions with an embedded boxplot.
    qc_summary : Compose metric distributions and combined outcomes.

    Examples
    --------
    >>> import verymadpy as vm
    >>> axes = vm.pl.raincloud(adata, max_points=500, seed=1, show=False)
    """
    return distribution(
        data,
        metrics,
        key_added,
        groupby,
        order,
        transformed,
        "box",
        show_thresholds,
        palette,
        titles,
        figsize,
        ax,
        max_points,
        seed,
        show,
        save,
        rain=True,
    )


def outlier_summary(
    data: ad.AnnData | pd.DataFrame,
    *,
    key_added: str | None = None,
    percent: bool = False,
    combined_only: bool = False,
    order: Sequence[str | None] | None = None,
    palette: str | Sequence = ("#a03526", "#747983"),
    figsize: tuple[float, float] | None = None,
    ax: Axes | None = None,
    show: bool = True,
    save: str | Path | None = None,
) -> Axes | None:
    """Plot flagged and undefined counts for each metric and the combined flag.

    Parameters
    ----------
    data
        AnnData or DataFrame with fit metadata and flags.
    key_added
        Run name. None selects the default run.
    percent
        Plot percentages of all current observations in each batch,
        including undefined observations. Otherwise plot counts.
    combined_only
        Show mutually exclusive retained, flagged, and undefined outcomes
        from the combined flag for each batch.
    order
        Optional batch order. Use None for the missing-label group.
    palette
        Two colors or a Seaborn palette.
    figsize
        Figure dimensions.
    ax
        Matplotlib axes for composition.
    show
        Display the figure.
    save
        Optional output path for the figure.

    Returns
    -------
    matplotlib.axes.Axes or None
        Plot axes when show is False.

    Raises
    ------
    ImportError
        If the optional plotting dependencies are not installed.
    KeyError
        If fitted run or flag metadata is missing.
    ValueError
        If the requested batch order is invalid.

    Notes
    -----
    Per-metric bars may overlap because an observation can be flagged on more
    than one metric. ``combined_only=True`` shows mutually exclusive retained,
    flagged, and undefined counts. Percentages use all current observations in
    each group, including undefined classifications. The plot is built from
    the output of :func:`verymadpy.pp.summarize_mad` and does not refit.

    See Also
    --------
    summarize_mad : Return the underlying tidy pandas summary.
    qc_summary : Compose metric distributions with combined outcomes.

    Examples
    --------
    >>> import verymadpy as vm
    >>> ax = vm.pl.outlier_summary(adata, percent=True, show=False)
    """
    plt, sns = dependencies()
    report = summarize_mad(data, key_added=key_added, include_combined=True)
    pooled = "batch" not in report
    groups = {}
    for row in report.to_dict("records"):
        if not combined_only or row["status"] == "combined":
            batch = row.get("batch")
            groups.setdefault(None if pd.isna(batch) else batch, []).append(row)
    rows = [(batch, row) for batch in group_order(groups, order, "batch") for row in groups[batch]]
    y = np.arange(len(rows))
    if ax is None:
        _, ax = plt.subplots(
            layout="constrained", figsize=figsize or (7, max(2.5, 0.34 * len(y) + 1.3))
        )
    colors = sns.color_palette(palette, n_colors=2)
    counts = np.asarray(
        [
            (row["n_obs"] - row["flagged"] - row["undefined"], row["flagged"], row["undefined"])
            for _, row in rows
        ],
        dtype=float,
    ).reshape(-1, 3)
    if percent:
        total = counts.sum(axis=1, keepdims=True)
        counts = np.divide(100 * counts, total, out=np.zeros_like(counts), where=total > 0)
    retained, flagged, undefined = counts.T
    left = 0
    if combined_only:
        ax.barh(y, retained, color="#448080", label="Retained")
        left = retained
    ax.barh(y, flagged, left=left, color=colors[0], label="Flagged")
    ax.barh(y, undefined, left=left + flagged, color=colors[1], label="Undefined")

    labels = []
    for batch, row in rows:
        metric = "Combined (unique cells)" if row["status"] == "combined" else row["metric"]
        label = group_label(batch, pooled)
        labels.append(label if combined_only else metric if pooled else f"{label}  ·  {metric}")
    ax.set_yticks(y, labels)
    ax.set_ylim((len(y) - 0.5, -0.5) if rows else (0, 1))
    if not rows:
        ax.text(0.5, 0.5, "No observations", ha="center", transform=ax.transAxes)
    if percent:
        ax.set_xlim(0, 100)
    ax.set(
        xlabel="Percent of all observations in group (%)" if percent else "Observations",
        title="Combined QC outcomes" if combined_only else "QC flags by metric",
    )
    ax.spines[["top", "right"]].set_visible(False)
    legend(ax)
    return finish(ax.figure, ax, show, save)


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
) -> tuple[Figure, tuple[Axes, ...]] | None:
    """Compose metric distributions and combined QC outcomes in one figure.

    Parameters
    ----------
    data
        AnnData or DataFrame with an existing fitted QC run.
    kind
        Distribution style: ``"violin"`` or ``"raincloud"``.
    metrics
        Metrics to display; defaults to those in the selected fitted run.
    key_added
        Run name. None selects the default run.
    order
        Shared order for batch groups in distribution and outcome panels.
    palette
        Seaborn palette or sequence of colors shared across groups.
    figsize
        Figure dimensions in inches.
    transformed
        Plot distributions in fitted transformation units.
    show
        Display the figure. If False, return the figure and active axes.
    save
        Optional SVG, PDF, or PNG output path.

    Returns
    -------
    tuple of matplotlib.figure.Figure and tuple of matplotlib.axes.Axes, or None
        The figure and active axes in reading order when ``show=False``; the
        combined outcome axes are last.

    Raises
    ------
    ImportError
        If the optional plotting dependencies are not installed.
    KeyError
        If the fitted run or a requested metric is missing.
    ValueError
        If ``kind`` or the metric selection is invalid.

    Notes
    -----
    Metric panels use the stored thresholds and the current observation
    distributions. The outcome panel covers the full selected run on the
    supplied object, even when ``metrics`` selects only some distribution
    panels. No statistics are refit and the input is not modified.

    See Also
    --------
    violin : Plot a metric distribution.
    raincloud : Plot a distribution with sampled individual observations.
    outlier_summary : Plot per-metric and combined classification counts.

    Examples
    --------
    >>> import verymadpy as vm
    >>> fig, axes = vm.pl.qc_summary(adata, kind="raincloud", show=False)
    """
    if kind not in ("violin", "raincloud"):
        raise ValueError("`kind` must be violin or raincloud.")
    plt, _ = dependencies()
    names = metric_names(fitted_run(data, key_added)[1], metrics)
    panels = len(names) + 1
    height = (panels + 1) // 2
    figure, grid = plt.subplots(
        height, 2, layout="constrained", figsize=figsize or (11.5, 3.8 * height)
    )
    axes = tuple(grid.flat[:panels])
    for extra in grid.flat[panels:]:
        figure.delaxes(extra)
    titles = {
        "total_counts": "Total counts",
        "n_genes_by_counts": "Detected genes",
        "pct_counts_mt": "Mitochondrial percentage",
    }
    draw = violin if kind == "violin" else raincloud
    draw(
        data,
        metrics=names,
        key_added=key_added,
        order=order,
        palette=palette,
        transformed=transformed,
        titles=[titles.get(name, name.replace("_", " ")) for name in names],
        ax=axes[:-1],
        show=False,
    )
    outlier_summary(
        data, key_added=key_added, order=order, combined_only=True, ax=axes[-1], show=False
    )
    for index, axis in enumerate(axes):
        axis.set_title(
            chr(65 + index) if index < 26 else str(index + 1), loc="left", fontweight="bold"
        )
    return finish(figure, (figure, axes), show, save)
