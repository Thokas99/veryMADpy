import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd

from .. import __version__
from .._groups import observation_groups
from .._utils import (
    CONSTANT,
    inverse_transform,
    numeric_values,
    resolve_transforms,
    transform_values,
    validate_metrics,
    validate_min_n,
    validate_positive,
)


@dataclass(frozen=True)
class _MetricResult:
    flag: pd.Series
    threshold: dict[str, object]
    status: str


def _combine_flags(flags: list[pd.Series], index: pd.Index) -> pd.Series:
    return pd.Series(
        _union_flags([pd.array(flag, dtype="boolean") for flag in flags], len(index)),
        index=index,
    )


def _union_flags(flags: list[pd.arrays.BooleanArray], size: int) -> pd.arrays.BooleanArray:
    combined = pd.arrays.BooleanArray(np.zeros(size, bool), np.zeros(size, bool))
    for flag in flags:
        combined |= flag
    return combined


def _flag(values: np.ndarray, direction: str, lower: float | None, upper: float | None) -> pd.array:
    output = np.full(values.shape, pd.NA, dtype=object)
    present = np.isfinite(values)
    if direction == "lower":
        output[present] = values[present] < lower
    elif direction == "upper":
        output[present] = values[present] > upper
    else:
        output[present] = (values[present] < lower) | (values[present] > upper)
    return pd.array(output, dtype="boolean")


def _calculate_metric(
    raw: np.ndarray,
    *,
    metric: str,
    direction: str,
    n_mads: float,
    transform: str,
    min_n: int,
    zero_mad: str,
    mad_scale: str = "scaled",
    missing_batch: bool = False,
    index: pd.Index,
) -> _MetricResult:
    values = transform_values(raw, transform, metric)
    usable = values[np.isfinite(values)]
    status = "ok"
    centre = spread = raw_mad = scaled_mad = lower = upper = None
    factor = CONSTANT if mad_scale == "scaled" else 1.0
    if missing_batch:
        status = "missing_batch"
    elif not len(usable):
        status = "all_missing"
    elif len(usable) < min_n:
        status = "insufficient_n"
    else:
        centre = float(np.median(usable))
        raw_mad = float(np.median(np.abs(usable - centre)))
        scaled_mad = CONSTANT * raw_mad
        spread = scaled_mad if mad_scale == "scaled" else raw_mad
        if spread == 0:
            status = "zero_mad"
            if zero_mad == "error":
                raise ValueError(f"MAD is zero for metric `{metric}`.")
            if zero_mad == "zero":
                lower = centre if direction in {"lower", "both"} else None
                upper = centre if direction in {"upper", "both"} else None
        else:
            lower = centre - n_mads * spread if direction in {"lower", "both"} else None
            upper = centre + n_mads * spread if direction in {"upper", "both"} else None
    flag = pd.Series(
        _flag(values, direction, lower, upper)
        if status == "ok" or (status == "zero_mad" and zero_mad == "zero")
        else pd.array([pd.NA] * len(values), dtype="boolean"),
        index=index,
        name=metric,
    )
    threshold = {
        "metric": metric,
        "direction": direction,
        "transform": transform,
        "median": centre,
        "mad": spread,
        "raw_mad": raw_mad,
        "scaled_mad": scaled_mad,
        "mad_scale": mad_scale,
        "scaling_factor": factor,
        "n_mads": n_mads,
        "n_obs": len(values),
        "n_valid": len(usable),
        "undefined": int(flag.isna().sum()),
        "flagged": int(flag.sum()),
        "lower": lower,
        "upper": upper,
        "lower_raw": inverse_transform(lower, transform),
        "upper_raw": inverse_transform(upper, transform),
        "status": status,
    }
    return _MetricResult(flag=flag, threshold=threshold, status=status)


def _build_metadata(
    threshold_rows: list[dict[str, object]],
    metrics: dict[str, str],
    transforms: dict[str, str],
    n_mads: float,
    min_n: int,
    zero_mad: str,
) -> dict[str, object]:
    numeric_fields = {
        "median",
        "mad",
        "raw_mad",
        "scaled_mad",
        "lower",
        "upper",
        "lower_raw",
        "upper_raw",
    }
    threshold_metadata = {
        field: (
            np.array([row[field] if row[field] is not None else np.nan for row in threshold_rows])
            if field in numeric_fields
            else [row[field] for row in threshold_rows]
        )
        for field in (threshold_rows[0] if threshold_rows else {})
    }
    return {
        "thresholds": threshold_metadata,
        "params": {
            "metrics": metrics,
            "transform": transforms,
            "n_mads": n_mads,
            "constant": CONSTANT,
            "min_n": min_n,
            "zero_mad": zero_mad,
        },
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
    global_n_mads = 3.0 if n_mads is None else validate_positive(n_mads, "n_mads")
    min_n = validate_min_n(min_n)
    if not isinstance(overwrite, (bool, np.bool_)) or not isinstance(copy, (bool, np.bool_)):
        raise TypeError("`overwrite` and `copy` must be boolean.")

    if mad_scale not in ("raw", "scaled"):
        raise ValueError("`mad_scale` must be raw or scaled.")
    if key_added is not None and (
        not isinstance(key_added, str) or not key_added or "/" in key_added
    ):
        raise ValueError("`key_added` must be a non-empty string without '/'.")
    if batch_key is not None and (not isinstance(batch_key, str) or not batch_key):
        raise ValueError("`batch_key` must be a non-empty column name.")

    is_adata = isinstance(data, ad.AnnData)
    if is_adata:
        table, store = data.obs, data.uns
        if data.is_view and not copy:
            raise ValueError("AnnData views require copy=True or an explicit copy.")
        if data.isbacked and copy:
            raise ValueError("Load backed AnnData into memory before using copy=True.")
    elif isinstance(data, pd.DataFrame):
        table, store = data, data.attrs
    else:
        raise TypeError("`data` must be an AnnData object or pandas DataFrame.")

    default_policy = metrics is None
    if default_policy:
        metrics = {"total_counts": "both", "n_genes_by_counts": "both"}
        missing = [name for name in metrics if name not in table]
        if missing:
            raise KeyError(
                f"Default QC requires {', '.join(missing)}. "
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
    if transform is None:
        transform = "none"

    if not isinstance(metrics, Mapping):
        if isinstance(metrics, (str, bytes)) or not isinstance(metrics, Sequence):
            raise TypeError("`metrics` must be a sequence or mapping.")
        if any(not isinstance(name, str) for name in metrics) or len(set(metrics)) != len(metrics):
            raise ValueError("Metric names must be unique strings.")
        metrics = dict.fromkeys(metrics, "both")
    settings = {
        name: dict(value) if isinstance(value, Mapping) else {"tail": value}
        for name, value in metrics.items()
    }
    directions = validate_metrics(
        {name: spec.get("tail", "both") for name, spec in settings.items()}
    )
    transforms = resolve_transforms(transform, list(directions))
    for name, spec in settings.items():
        if spec.keys() - {"tail", "transform", "n_mads", "mad_scale"}:
            raise ValueError(f"Unknown configuration field for metric `{name}`.")
        if name not in table:
            raise KeyError(f"Missing metric column: `{name}`.")
        if not isinstance(table[name], pd.Series):
            raise TypeError(f"Metric column `{name}` must have a unique column name.")
        if "/" in name:
            raise ValueError(f"Metric name `{name}` must not contain '/'.")
        method = spec.get("transform", transforms[name])
        transforms[name] = resolve_transforms({name: method}, [name])[name]
        default_metric_n_mads = 4.0 if default_policy and n_mads is None else global_n_mads
        spec["n_mads"] = validate_positive(
            spec.get("n_mads", default_metric_n_mads), f"n_mads for {name}"
        )
        spec["mad_scale"] = spec.get("mad_scale", mad_scale)
        if spec["mad_scale"] not in ("raw", "scaled"):
            raise ValueError(f"`mad_scale` for `{name}` must be raw or scaled.")
        spec.update(tail=directions[name], transform=transforms[name])

    metadata_key = key_added or "verymad"
    combined_key = key_added or "mad_outlier"
    columns = {
        name: f"{key_added}_{name}" if key_added else f"{name}_mad_outlier" for name in directions
    }
    targets = [*columns.values(), combined_key]
    if set(targets) & (set(directions) | {batch_key}):
        raise ValueError("Flag columns must be distinct from metric and batch columns.")
    conflicts = [column for column in targets if column in table.columns]
    if not overwrite and (conflicts or metadata_key in store):
        raise ValueError(
            f"Flag columns or metadata already exist: {conflicts or [metadata_key]}. "
            "Use `overwrite=True` or choose another `key_added`."
        )
    if any(list(table.columns).count(column) > 1 for column in conflicts):
        raise ValueError("Existing flag columns must have unique names.")

    groups = (
        observation_groups(table, batch_key) if batch_key is not None else [(None, slice(None))]
    )
    flags = []
    threshold_rows = []
    insufficient = []
    for name, spec in settings.items():
        raw = numeric_values(table[name], name)
        result_flags = pd.arrays.BooleanArray(np.zeros(len(raw), bool), np.ones(len(raw), bool))
        for batch, positions in groups:
            result = _calculate_metric(
                raw[positions],
                metric=name,
                direction=spec["tail"],
                n_mads=spec["n_mads"],
                transform=spec["transform"],
                min_n=min_n,
                zero_mad=zero_mad,
                mad_scale=spec["mad_scale"],
                missing_batch=batch_key is not None and batch is None,
                index=table.index[positions],
            )
            result_flags[positions] = result.flag.array
            row = result.threshold
            if batch_key is not None:
                row.update(batch=batch or "", batch_missing=batch is None)
            if result.status == "insufficient_n":
                insufficient.append(name if batch_key is None else f"{name} ({batch!r})")
            threshold_rows.append(row)
        flags.append(result_flags)
    if insufficient:
        warnings.warn(
            f"Insufficient usable observations for metric(s): {', '.join(insufficient)}.",
            UserWarning,
            stacklevel=2,
        )

    combined = _union_flags(flags, len(table))
    metadata = _build_metadata(
        threshold_rows, directions, transforms, global_n_mads, min_n, zero_mad
    )
    metadata["params"].update(
        schema_version=2,
        version=__version__,
        batch_key=batch_key or "",
        metric_settings=settings,
        metric_names=list(columns),
        flag_columns=list(columns.values()),
        combined_key=combined_key,
        missing_policy="propagate",
        mad_scale=mad_scale,
    )
    target = data.copy() if copy or not is_adata else data
    output = target.obs if is_adata else target
    for column, flag in zip(columns.values(), flags):
        output[column] = flag
    output[combined_key] = combined
    if is_adata:
        target.uns[metadata_key] = metadata
        return target if copy else None
    target.attrs[metadata_key] = metadata
    return target
