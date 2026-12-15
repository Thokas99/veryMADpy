import warnings
from collections.abc import Mapping, Sequence
from numbers import Real

import anndata as ad
import numpy as np
import pandas as pd

from . import __version__
from ._shared import (
    CONSTANT,
    container,
    groups_for,
    location_spread,
    numeric_values,
    transform_values,
)


def positive(value, name):
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not np.isfinite(value)
        or value <= 0
    ):
        raise ValueError(f"`{name}` must be a positive finite number.")
    return float(value)


def checked_transform(method):
    if not isinstance(method, str) or method not in {"none", "log1p", "log10"}:
        raise ValueError("Transformations must be `none`, `log1p`, or `log10`.")
    return method


def metric_settings(table, metrics, transform, distance, scale):
    if not isinstance(metrics, Mapping):
        if isinstance(metrics, (str, bytes)) or not isinstance(metrics, Sequence):
            raise TypeError("`metrics` must be a sequence or mapping.")
        if any(not isinstance(name, str) for name in metrics) or len(set(metrics)) != len(metrics):
            raise ValueError("Metric names must be unique strings.")
        metrics = dict.fromkeys(metrics, "both")
    if not metrics:
        raise TypeError("`metrics` must be a non-empty mapping of column names to directions.")
    settings = {}
    for name, value in metrics.items():
        spec = dict(value) if isinstance(value, Mapping) else {"tail": value}
        if not isinstance(name, str) or not name:
            raise ValueError("Metric names must be non-empty strings.")
        spec.setdefault("tail", "both")
        if spec["tail"] not in {"lower", "upper", "both"}:
            raise ValueError("Metric directions must be `lower`, `upper`, or `both`.")
        settings[name] = spec
    if isinstance(transform, str):
        transforms = dict.fromkeys(settings, checked_transform(transform))
    else:
        if not isinstance(transform, Mapping) or not transform:
            raise TypeError("`transform` must be a supported string or non-empty mapping.")
        unknown = set(transform) - settings.keys()
        if unknown:
            raise ValueError(
                f"Transformation names must reference selected metrics: {sorted(unknown)}."
            )
        transforms = dict.fromkeys(settings, "none")
        transforms.update((name, checked_transform(method)) for name, method in transform.items())

    for name, spec in settings.items():
        if spec.keys() - {"tail", "transform", "n_mads", "mad_scale"}:
            raise ValueError(f"Unknown configuration field for metric `{name}`.")
        if name not in table:
            raise KeyError(f"Missing metric column: `{name}`.")
        if not isinstance(table[name], pd.Series):
            raise TypeError(f"Metric column `{name}` must have a unique column name.")
        if "/" in name:
            raise ValueError(f"Metric name `{name}` must not contain '/'.")
        spec["transform"] = checked_transform(spec.get("transform", transforms[name]))
        spec["n_mads"] = positive(spec.get("n_mads", distance), f"n_mads for {name}")
        spec.setdefault("mad_scale", scale)
        if spec["mad_scale"] not in ("raw", "scaled"):
            raise ValueError(f"`mad_scale` for `{name}` must be raw or scaled.")
    return settings


def cutoff_raw(cutoff, method):
    if cutoff is None or not np.isfinite(cutoff):
        return None
    if method == "log10":
        return float(10**cutoff)
    return float(np.expm1(cutoff)) if method == "log1p" else cutoff


def fit(values, name, spec, min_n, zero_mad, missing_batch):
    method, direction, distance, scale = (
        spec[k] for k in ("transform", "tail", "n_mads", "mad_scale")
    )
    values = transform_values(values, method, name)
    present = np.isfinite(values)
    usable = values[present]
    count = len(usable)
    median = raw = scaled = spread = lower = upper = None
    factor = CONSTANT if scale == "scaled" else 1.0
    hits = np.zeros(len(values), dtype=bool)
    missing = np.ones(len(values), dtype=bool)
    if missing_batch:
        status = "missing_batch"
    elif count == 0:
        status = "all_missing"
    elif count < min_n:
        status = "insufficient_n"
    else:
        center, deviation = location_spread(usable, np.median)
        median, raw = center.item(), deviation.item()
        scaled, spread = CONSTANT * raw, factor * raw
        status = "ok" if spread else "zero_mad"
        if not spread and zero_mad == "error":
            raise ValueError(f"MAD is zero for metric `{name}`.")
        if spread or zero_mad == "zero":
            missing = ~present
            if direction != "upper":
                lower = median - distance * spread
                hits |= values < lower
            if direction != "lower":
                upper = median + distance * spread
                hits |= values > upper
    return pd.arrays.BooleanArray(hits, missing), {
        "metric": name,
        "direction": direction,
        "transform": method,
        "median": median,
        "mad": spread,
        "raw_mad": raw,
        "scaled_mad": scaled,
        "mad_scale": scale,
        "scaling_factor": factor,
        "n_mads": distance,
        "n_obs": len(values),
        "n_valid": count,
        "undefined": int(missing.sum()),
        "flagged": int(np.count_nonzero(hits & ~missing)),
        "lower": lower,
        "upper": upper,
        "lower_raw": cutoff_raw(lower, method),
        "upper_raw": cutoff_raw(upper, method),
        "status": status,
    }


def flag_mad_outliers(
    data: ad.AnnData | pd.DataFrame,
    *,
    metrics: Mapping[str, str | Mapping[str, str | float]] | Sequence[str] | None = None,
    n_mads: float | None = None,
    transform: str | Mapping[str, str] | None = None,
    min_n: int = 5,
    zero_mad: str = "na",
    overwrite: bool = False,
    copy: bool = False,
    batch_key: str | None = None,
    mad_scale: str = "scaled",
    key_added: str | None = None,
) -> ad.AnnData | pd.DataFrame | None:
    """Flag observations outside fitted median absolute deviation thresholds.

    Parameters
    ----------
    data
        AnnData with metrics in obs, or a DataFrame with metric columns.
    metrics
        Metric names (two-sided), or a mapping from metric to tail or settings.
        Settings may override tail, transform, n_mads, and mad_scale.
        If omitted, use the default Scanpy QC policy: four scaled MADs in both
        tails of ``log1p(total_counts)`` and ``log1p(n_genes_by_counts)``, plus
        four scaled MADs in the upper tail of ``pct_counts_mt`` when present.
    n_mads
        Global distance from the median in units of the selected MAD. If
        omitted, use three MADs for explicitly selected metrics and four for
        the default QC policy. A per-metric value overrides this setting.
    transform
        Global transform or mapping from metric to transform. Supported values
        are none, log1p, and log10. None uses log1p for the two count metrics
        under the default policy and none for explicitly selected metrics.
    min_n
        Minimum number of finite values required per metric and batch.
    zero_mad
        Use missing flags (na), use the median as the threshold (zero), or raise
        an error (error) when the fitted MAD is zero.
    overwrite
        Allow replacing output columns and metadata for this run.
    copy
        Return a modified AnnData copy. DataFrames always return a copy.
    batch_key
        Column containing string batch labels. Missing labels remain undefined.
    mad_scale
        Use scaled (1.4826 times raw MAD) or raw MAD.
    key_added
        Optional run name used for the combined column, per-metric column prefix,
        and metadata entry. Defaults retain legacy output names.

    Returns
    -------
    AnnData, DataFrame, or None
        With ``copy=True``, return an annotated copy. Otherwise, annotate AnnData
        in place and return ``None``; DataFrame input always returns a copy.

    Raises
    ------
    TypeError
        If the input, metric values, or Boolean options have invalid types.
    ValueError
        If a setting is invalid or a transformation is outside its domain.
    KeyError
        If a required metric or batch column is missing.

    Notes
    -----
    AnnData flags are written to ``.obs`` and fitted settings and thresholds to
    ``.uns['verymad']``. DataFrame metadata is stored in ``.attrs``. Missing
    metric values and observations that cannot be classified remain undefined.
    The default policy requires ``total_counts`` and ``n_genes_by_counts``;
    absent ``pct_counts_mt`` is omitted with a warning. Supplying ``metrics``
    replaces the default metric set.

    See Also
    --------
    summarize_mad : Inspect fitted thresholds and flag counts.
    filter : Remove observations using an existing combined flag.

    Examples
    --------
    >>> import verymadpy as vm
    >>> vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
    """
    if zero_mad not in {"na", "zero", "error"}:
        raise ValueError("`zero_mad` must be `na`, `zero`, or `error`.")
    distance = 3.0 if n_mads is None else positive(n_mads, "n_mads")
    if isinstance(min_n, bool) or not isinstance(min_n, Real) or min_n <= 0 or int(min_n) != min_n:
        raise ValueError("`min_n` must be a positive integer.")
    min_n = int(min_n)
    if not all(isinstance(value, (bool, np.bool_)) for value in (overwrite, copy)):
        raise TypeError("`overwrite` and `copy` must be boolean.")
    if mad_scale not in ("raw", "scaled"):
        raise ValueError("`mad_scale` must be raw or scaled.")
    if key_added is not None and (
        not isinstance(key_added, str) or not key_added or "/" in key_added
    ):
        raise ValueError("`key_added` must be a non-empty string without '/'.")
    if batch_key is not None and (not isinstance(batch_key, str) or not batch_key):
        raise ValueError("`batch_key` must be a non-empty column name.")

    table, store = container(data)
    anndata = isinstance(data, ad.AnnData)
    if anndata and data.is_view and not copy:
        raise ValueError("AnnData views require copy=True or an explicit copy.")
    if anndata and data.isbacked and copy:
        raise ValueError("Load backed AnnData into memory before using copy=True.")

    default_policy = metrics is None
    if default_policy:
        metrics = dict.fromkeys(("total_counts", "n_genes_by_counts"), "both")
        absent = [name for name in metrics if name not in table]
        if absent:
            raise KeyError(
                f"Default QC requires {', '.join(absent)}. "
                "Run Scanpy calculate_qc_metrics or specify metrics explicitly."
            )
        if transform is None:
            transform = dict.fromkeys(metrics, "log1p")
        if "pct_counts_mt" in table:
            metrics["pct_counts_mt"] = "upper"
        else:
            warnings.warn(
                "No pct_counts_mt column. Default QC will use counts and detected genes only.",
                UserWarning,
                stacklevel=2,
            )
    settings = metric_settings(
        table,
        metrics,
        "none" if transform is None else transform,
        4.0 if default_policy and n_mads is None else distance,
        mad_scale,
    )
    key = key_added or "verymad"
    combined_key = key_added or "mad_outlier"
    columns = [f"{key_added}_{name}" if key_added else f"{name}_mad_outlier" for name in settings]
    targets = [*columns, combined_key]
    if set(targets).intersection([*settings, batch_key]):
        raise ValueError("Flag columns must be distinct from metric and batch columns.")
    conflicts = [column for column in targets if column in table]
    if not overwrite and (conflicts or key in store):
        raise ValueError(
            f"Flag columns or metadata already exist: {conflicts or [key]}. "
            "Use `overwrite=True` or choose another `key_added`."
        )
    if any((table.columns == column).sum() > 1 for column in conflicts):
        raise ValueError("Existing flag columns must have unique names.")

    groups = groups_for(table, batch_key)
    flags, rows, insufficient = [], [], []
    combined = pd.arrays.BooleanArray(np.zeros(len(table), bool), np.zeros(len(table), bool))
    for name, spec in settings.items():
        raw = numeric_values(table[name], name)
        flag = pd.arrays.BooleanArray(np.zeros(len(raw), bool), np.ones(len(raw), bool))
        for batch, positions in groups.items():
            current, row = fit(
                raw[positions], name, spec, min_n, zero_mad, batch_key is not None and batch is None
            )
            flag[positions] = current
            if batch_key is not None:
                row.update(batch=batch or "", batch_missing=batch is None)
            if row["status"] == "insufficient_n":
                insufficient.append(name if batch_key is None else f"{name} ({batch!r})")
            rows.append(row)
        flags.append(flag)
        combined |= flag
    if insufficient:
        warnings.warn(
            f"Insufficient usable observations for metric(s): {', '.join(insufficient)}.",
            UserWarning,
            stacklevel=2,
        )

    numeric_fields = [
        "median",
        "mad",
        "raw_mad",
        "scaled_mad",
        "lower",
        "upper",
        "lower_raw",
        "upper_raw",
    ]
    thresholds = {}
    for field in rows[0] if rows else ():
        values = [row[field] for row in rows]
        thresholds[field] = np.asarray(values, dtype=float) if field in numeric_fields else values
    params = {
        "metrics": {name: spec["tail"] for name, spec in settings.items()},
        "transform": {name: spec["transform"] for name, spec in settings.items()},
        "n_mads": distance,
        "constant": CONSTANT,
        "min_n": min_n,
        "zero_mad": zero_mad,
        "schema_version": 2,
        "version": __version__,
        "batch_key": batch_key or "",
        "metric_settings": settings,
        "metric_names": list(settings),
        "flag_columns": columns,
        "combined_key": combined_key,
        "missing_policy": "propagate",
        "mad_scale": mad_scale,
    }
    result = data.copy() if copy or not anndata else data
    output, metadata = container(result)
    for column, flag in zip(targets, [*flags, combined]):
        output[column] = flag
    metadata[key] = {"thresholds": thresholds, "params": params}
    return None if anndata and not copy else result
