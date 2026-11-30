from __future__ import annotations

import warnings
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from verymad._run import fitted_run
from verymad._utils import numeric_values, transform_values
from verymad.pp import summarize_mad

if TYPE_CHECKING:
    import anndata as ad
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


def _plot_dependencies():
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
    except ImportError as exc:
        raise ImportError("Install veryMADpy[plot] to use vm.pl.") from exc
    return plt, sns


def _finish(fig: Figure, show: bool, save: str | Path | None) -> None:
    if save is not None:
        fig.savefig(save, bbox_inches="tight")
    if show:
        plt, _ = _plot_dependencies()
        plt.show()


def _group_label(value: object, *, pooled: bool = False) -> str:
    if pooled:
        return "All observations"
    return "(missing group)" if pd.isna(value) else str(value)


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
    max_points: int | None = 2_000,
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
    return _distribution(
        data,
        metrics=metrics,
        key_added=key_added,
        groupby=groupby,
        order=order,
        transformed=transformed,
        inner=inner,
        show_thresholds=show_thresholds,
        palette=palette,
        titles=titles,
        figsize=figsize,
        ax=ax,
        max_points=max_points,
        seed=random_state,
        show=show,
        save=save,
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
    max_points: int | None = 1_000,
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
    return _distribution(
        data,
        metrics=metrics,
        key_added=key_added,
        groupby=groupby,
        order=order,
        transformed=transformed,
        inner="box",
        show_thresholds=show_thresholds,
        palette=palette,
        titles=titles,
        figsize=figsize,
        ax=ax,
        max_points=max_points,
        seed=seed,
        show=show,
        save=save,
        rain=True,
    )


def _metric_names(run, metrics):
    if metrics is None:
        metrics = run.get("params", {}).get("metric_names")
        if metrics is None:
            metrics = list(dict.fromkeys(run["thresholds"].get("metric", [])))
    names = [metrics] if isinstance(metrics, str) else list(metrics)
    if (
        not names
        or any(not isinstance(name, str) for name in names)
        or len(set(names)) != len(names)
    ):
        raise ValueError("Supply one or more distinct metric column names.")
    return names


def _draw_raincloud(axis, values, position, color, max_points, rng):
    from matplotlib.patches import Rectangle

    low, high = values.min(), values.max()
    if low != high:
        body = axis.violinplot(
            values,
            positions=[position],
            widths=0.82,
            showextrema=False,
        )["bodies"][0]
        body.set_facecolor(color)
        body.set_alpha(0.65)
        body.set_clip_path(
            Rectangle((position - 0.42, low), 0.42, high - low, transform=axis.transData)
        )
    axis.boxplot(
        values,
        positions=[position + 0.06],
        widths=0.10,
        showfliers=False,
        manage_ticks=False,
        patch_artist=True,
        boxprops={"facecolor": "white"},
        medianprops={"color": "#25303b"},
    )
    dots = values
    if max_points is not None and len(values) > max_points:
        dots = rng.choice(values, max_points, replace=False)
    axis.scatter(
        position + rng.uniform(0.15, 0.36, len(dots)),
        dots,
        color=color,
        s=5,
        alpha=0.48,
        linewidths=0,
        rasterized=True,
        label="_observations",
    )


def _distribution(
    data,
    *,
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
    rain=False,
):
    plt, sns = _plot_dependencies()
    table, run = fitted_run(data, key_added)
    params = run.get("params", {})
    fitted_batch = params.get("batch_key") or None
    groupby = groupby or fitted_batch
    metrics = _metric_names(run, metrics)
    thresholds = summarize_mad(data, key_added=key_added) if show_thresholds else pd.DataFrame()
    if titles is not None and len(titles) != len(metrics):
        raise ValueError("Supply one title per metric.")
    if max_points is not None and (
        not isinstance(max_points, int) or isinstance(max_points, bool) or max_points < 1
    ):
        raise ValueError("`max_points` must be a positive integer or None.")
    if groupby is None:
        groups = {None: slice(None)}
    else:
        if groupby not in table:
            raise KeyError(f"Missing grouping column `{groupby}`.")
        labels = table[groupby]
        if not isinstance(labels, pd.Series):
            raise TypeError(f"Grouping column `{groupby}` must have a unique name.")
        codes, levels = pd.factorize(labels, sort=False)
        group_labels = [str(level) for level in levels]
        if len(set(group_labels)) != len(group_labels):
            raise ValueError("Grouping labels must have distinct string representations.")
        groups = {
            None if code == -1 else group_labels[code]: positions
            for code, positions in pd.Series(codes).groupby(codes, sort=False).indices.items()
        }
    group_order = list(groups if order is None else order)
    if len(set(group_order)) != len(group_order) or set(group_order) - groups.keys():
        raise ValueError("`order` must contain distinct observed group labels.")
    if show_thresholds and fitted_batch is not None and groupby != fitted_batch:
        warnings.warn(
            "Batch thresholds are hidden because groupby differs from the fitted batch key.",
            UserWarning,
            stacklevel=2,
        )
        show_thresholds = False
    if ax is None:
        fig, axes_array = plt.subplots(
            1,
            len(metrics),
            squeeze=False,
            figsize=figsize or (3.8 * len(metrics), 4),
            layout="constrained",
        )
        axes = tuple(axes_array.ravel())
    else:
        axes = tuple(np.asarray(ax, dtype=object).ravel())
        if len(axes) != len(metrics) or any(axis.figure is not axes[0].figure for axis in axes):
            raise ValueError("Supply one axes per metric, all in the same figure.")
        fig = axes[0].figure

    rng = np.random.default_rng(seed)
    colors = sns.color_palette(palette, n_colors=max(1, len(group_order)))
    ticks = range(len(group_order))
    for i, (metric, axis) in enumerate(zip(metrics, axes)):
        values = numeric_values(table[metric], metric)
        rows = thresholds[thresholds["metric"].eq(metric)] if len(thresholds) else thresholds
        transform = params.get("transform", {}).get(metric, "none")
        if not rows.empty:
            transform = rows["transform"].iat[0]
        plotted = []
        has_values = False
        for j, group in enumerate(group_order):
            subset = values[groups[group]]
            subset = subset[np.isfinite(subset)]
            if not rain and max_points is not None and len(subset) > max_points:
                subset = rng.choice(subset, max_points, replace=False)
            if transformed:
                subset = transform_values(subset, transform, metric)
            if len(subset):
                has_values = True
                if rain:
                    _draw_raincloud(axis, subset, j, colors[j], max_points, rng)
                else:
                    plotted.append(pd.DataFrame({"group": j, "value": subset}))
        if plotted:
            sns.violinplot(
                data=pd.concat(plotted, ignore_index=True),
                x="group",
                y="value",
                hue="group",
                order=list(ticks),
                hue_order=list(ticks),
                palette=colors,
                inner=inner,
                cut=0,
                legend=False,
                ax=axis,
            )
        elif not has_values:
            axis.text(
                0.5, 0.5, "No finite values", ha="center", va="center", transform=axis.transAxes
            )
        if show_thresholds:
            for side, style, color in (("lower", "--", "#235789"), ("upper", ":", "#a03526")):
                column = side if transformed else f"{side}_raw"
                labeled = False
                for row in rows.to_dict("records"):
                    cutoff = row.get(column)
                    if cutoff is None or not np.isfinite(cutoff):
                        continue
                    if fitted_batch is None:
                        axis.axhline(
                            cutoff, color=color, linestyle=style, label=f"{side.title()} cutoff"
                        )
                        break
                    group = None if pd.isna(row["batch"]) else row["batch"]
                    if group in group_order:
                        position = group_order.index(group)
                        axis.plot(
                            [position - 0.38, position + 0.38],
                            [cutoff, cutoff],
                            color=color,
                            linestyle=style,
                            linewidth=2,
                            label=f"{side.title()} cutoff" if not labeled else None,
                        )
                        labeled = True
        if axis.get_legend_handles_labels()[0]:
            axis.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
        axis.set_title(titles[i] if titles is not None else str(metric).replace("_", " "))
        axis.set_ylabel(f"{transform} units" if transformed else "Original units")
        axis.set_xlabel(groupby.replace("_", " ") if groupby else "")
        axis.spines[["top", "right"]].set_visible(False)
        if rain and group_order:
            axis.set_xlim(-0.5, len(group_order) - 0.5)
        axis.set_xticks(list(ticks), [_group_label(g, pooled=groupby is None) for g in group_order])
        if len(group_order) > 4:
            axis.tick_params(axis="x", labelrotation=30)
    _finish(fig, show, save)
    return None if show else axes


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
    plt, sns = _plot_dependencies()
    report = summarize_mad(data, key_added=key_added, include_combined=True)
    pooled = "batch" not in report
    if combined_only and not report.empty:
        report = report.loc[report["status"].eq("combined")]
    records = report.to_dict("records")
    groups = {}
    for row in records:
        group = row.get("batch")
        group = None if pd.isna(group) else group
        groups.setdefault(group, []).append(row)
    group_order = list(groups if order is None else order)
    if len(set(group_order)) != len(group_order) or set(group_order) - groups.keys():
        raise ValueError("`order` must contain distinct observed batch labels.")
    rows = [(group, row) for group in group_order for row in groups[group]]
    if ax is None:
        _, ax = plt.subplots(
            figsize=figsize or (7, max(2.5, 0.34 * len(rows) + 1.3)), layout="constrained"
        )
    colors = sns.color_palette(palette, n_colors=2)
    y = np.arange(len(rows))
    counts = np.asarray([[r["flagged"], r["undefined"]] for _, r in rows], dtype=float).reshape(
        -1, 2
    )
    denominators = np.asarray([r["n_obs"] for _, r in rows])[:, None]
    retained = denominators.ravel() - counts.sum(axis=1)
    if percent:
        retained = np.divide(
            100 * retained,
            denominators.ravel(),
            out=np.zeros_like(retained),
            where=denominators.ravel() > 0,
        )
        counts = np.divide(
            100 * counts, denominators, out=np.zeros_like(counts), where=denominators > 0
        )
    left = retained if combined_only else np.zeros(len(rows))
    if combined_only:
        ax.barh(y, retained, color="#448080", label="Retained")
    ax.barh(y, counts[:, 0], left=left, color=colors[0], label="Flagged")
    ax.barh(y, counts[:, 1], left=left + counts[:, 0], color=colors[1], label="Undefined")
    labels = []
    for group, row in rows:
        metric = "Combined (unique cells)" if row["status"] == "combined" else row["metric"]
        if combined_only:
            labels.append(_group_label(group, pooled=pooled))
        else:
            labels.append(metric if pooled else f"{_group_label(group)}  ·  {metric}")
    ax.set_yticks(y, labels)
    ax.set_ylim((len(rows) - 0.5, -0.5) if rows else (0, 1))
    if not rows:
        ax.text(0.5, 0.5, "No observations", ha="center", transform=ax.transAxes)
    if percent:
        ax.set_xlim(0, 100)
    ax.set_xlabel("Percent of all observations in group (%)" if percent else "Observations")
    ax.set_title("Combined QC outcomes" if combined_only else "QC flags by metric")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
    _finish(ax.figure, show, save)
    return None if show else ax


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
    plt, _ = _plot_dependencies()
    _, run = fitted_run(data, key_added)
    names = _metric_names(run, metrics)
    n_panels = len(names) + 1
    n_rows = (n_panels + 1) // 2
    fig, grid = plt.subplots(
        n_rows,
        2,
        squeeze=False,
        figsize=figsize or (11.5, 3.8 * n_rows),
        layout="constrained",
    )
    axes = tuple(grid.ravel()[:n_panels])
    for unused in grid.ravel()[n_panels:]:
        fig.delaxes(unused)
    draw = violin if kind == "violin" else raincloud
    default_titles = {
        "total_counts": "Total counts",
        "n_genes_by_counts": "Detected genes",
        "pct_counts_mt": "Mitochondrial percentage",
    }
    draw(
        data,
        metrics=names,
        key_added=key_added,
        order=order,
        palette=palette,
        transformed=transformed,
        titles=[default_titles.get(m, m.replace("_", " ")) for m in names],
        ax=axes[:-1],
        show=False,
    )
    outlier_summary(
        data, key_added=key_added, order=order, combined_only=True, ax=axes[-1], show=False
    )
    for i, axis in enumerate(axes):
        label = chr(65 + i) if i < 26 else str(i + 1)
        axis.set_title(label, loc="left", fontweight="bold")
    _finish(fig, show, save)
    return None if show else (fig, axes)
