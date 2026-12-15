from collections.abc import Mapping

import anndata as ad
import numpy as np
import pandas as pd

from ._shared import container, fitted_run, groups_for

SUMMARY_COLUMNS = [
    "batch",
    "metric",
    "direction",
    "transform",
    "mad_scale",
    "scaling_factor",
    "status",
    "median",
    "mad",
    "raw_mad",
    "scaled_mad",
    "n_mads",
    "lower",
    "upper",
    "lower_raw",
    "upper_raw",
    "n_obs_fit",
    "n_valid",
    "flagged_fit",
    "undefined_fit",
    "n_obs",
    "flagged",
    "undefined",
    "fraction_flagged",
    "flagged_pct",
    "flagged_multiple",
]


def counts(flags):
    total = len(flags)
    missing = int(flags.isna().sum())
    flagged = int(flags.sum())
    fraction = flagged / (total - missing) if total > missing else np.nan
    return {
        "n_obs": total,
        "flagged": flagged,
        "undefined": missing,
        "fraction_flagged": fraction,
        "flagged_pct": 100 * fraction,
    }


def summarize_mad(
    data: ad.AnnData | pd.DataFrame,
    *,
    key_added: str | None = None,
    include_combined: bool = False,
) -> pd.DataFrame:
    """Summarize fitted thresholds and current observation flags.

    Parameters
    ----------
    data
        AnnData or DataFrame annotated by flag_mad_outliers.
    key_added
        Run name used during flagging. None selects the default run.
    include_combined
        Append one combined row per batch (or one pooled row), including
        the unique number flagged and the number flagged by multiple metrics.

    Returns
    -------
    pandas.DataFrame
        One row per fitted metric and batch. Fitted counts describe the
        original fit. Current counts reflect the supplied observations.
        Flagged fractions use classified observations as the denominator.

    Raises
    ------
    KeyError
        If the selected run or one of its flag columns is missing.
    TypeError
        If stored threshold metadata has an invalid type.
    ValueError
        If the metadata schema version is not supported.

    Notes
    -----
    The returned table distinguishes historical fit counts (columns ending in
    ``_fit``) from counts on the supplied object. Combined rows report unique
    flagged observations and, where requested, observations flagged by more
    than one metric. This function does not modify ``data``.

    See Also
    --------
    flag_mad_outliers : Fit thresholds and annotate observations.
    filter : Filter using the existing combined flag.

    Examples
    --------
    >>> import verymadpy as vm
    >>> summary = vm.pp.summarize_mad(adata, include_combined=True)
    """
    table, run = fitted_run(data, key_added)
    params = run.get("params", {})
    if params.get("schema_version", 1) not in (1, 2):
        raise ValueError("Unsupported veryMAD metadata schema.")
    thresholds = run["thresholds"]
    if not isinstance(thresholds, Mapping):
        raise TypeError("Invalid veryMAD threshold metadata.")
    batch_key = params.get("batch_key") or None
    groups = groups_for(table, batch_key)
    columns = (
        dict(zip(params["metric_names"], params["flag_columns"]))
        if "flag_columns" in params
        else {}
    )
    records = pd.DataFrame(dict(thresholds)).to_dict("records")
    for row in records:
        batch = None
        if batch_key:
            batch = None if row.pop("batch_missing", False) else row.get("batch")
            row["batch"] = batch
        metric = row["metric"]
        column = columns.get(metric, f"{metric}_mad_outlier")
        if column not in table:
            raise KeyError(f"Missing flag column `{column}`.")
        row.update(
            {
                f"{field}_fit": row[field]
                for field in ("n_obs", "flagged", "undefined")
                if field in row
            }
        )
        row.update(counts(table[column].iloc[groups.get(batch, slice(0, 0))]))
    if include_combined:
        combined = params.get("combined_key", "mad_outlier")
        if combined not in table:
            raise KeyError(f"Missing flag column `{combined}`.")
        metrics = list(columns.values()) or [
            f"{name}_mad_outlier" for name in dict.fromkeys(thresholds.get("metric", []))
        ]
        for batch, positions in groups.items():
            flags = table[combined].iloc[positions]
            hits = np.zeros(len(flags), dtype=np.intp)
            for column in metrics:
                hits += table[column].iloc[positions].to_numpy(dtype=bool, na_value=False)
            row = dict(
                metric=None,
                status="combined",
                **counts(flags),
                flagged_multiple=int((hits > 1).sum()),
            )
            if batch_key:
                row["batch"] = batch
            records.append(row)
    summary = pd.DataFrame(records)
    return summary[[column for column in SUMMARY_COLUMNS if column in summary]]


def filter(
    data: ad.AnnData | pd.DataFrame,
    *,
    key_added: str | None = None,
    na_policy: str = "raise",
    copy: bool = True,
) -> ad.AnnData | pd.DataFrame | None:
    """Remove observations flagged by an existing QC run.

    Parameters
    ----------
    data
        Annotated AnnData or DataFrame.
    key_added
        Run name. None selects the default run.
    na_policy
        Raise on undefined flags (raise), retain them (keep), or remove
        them (drop).
    copy
        Return a filtered copy. False subsets the supplied object in place.

    Returns
    -------
    AnnData, pandas.DataFrame, or None
        Filtered copy, or None for an in-place operation. The selected
        run records the latest filtering counts alongside the original fit.

    Raises
    ------
    KeyError
        If the selected run or its combined flag is missing.
    TypeError
        If the combined flag is not Boolean or ``copy`` is not Boolean.
    ValueError
        If ``na_policy`` is invalid, classifications are undefined under
        ``na_policy='raise'``, or backed AnnData must first be loaded into memory.

    Notes
    -----
    AnnData filtering subsets observations and preserves the other annotated
    data fields. The stored fit and thresholds remain unchanged; filtering
    counts are added to the selected run. DataFrame filtering preserves row
    order and records metadata in ``.attrs``. No thresholds are refit.

    See Also
    --------
    flag_mad_outliers : Fit thresholds and annotate observations.
    summarize_mad : Summarize fitted and current observation counts.

    Examples
    --------
    >>> import verymadpy as vm
    >>> adata_filtered = vm.pp.filter(adata, na_policy="keep")
    """
    if na_policy not in ("raise", "keep", "drop"):
        raise ValueError("`na_policy` must be raise, keep, or drop.")
    if not isinstance(copy, (bool, np.bool_)):
        raise TypeError("`copy` must be boolean.")
    table, run = fitted_run(data, key_added)
    params = run.get("params", {})
    key = params.get("combined_key", "mad_outlier")
    if key not in table:
        raise KeyError(f"Missing combined flag column `{key}` for the fitted run.")
    flags = table[key]
    if not isinstance(flags, pd.Series) or not pd.api.types.is_bool_dtype(flags):
        raise TypeError(f"Combined flag column `{key}` must be a unique Boolean column.")
    missing = int(flags.isna().sum())
    if missing and na_policy == "raise":
        raise ValueError(
            f"{missing} observations have undefined QC flags. "
            "Choose na_policy='keep' or na_policy='drop' explicitly."
        )
    keep = ~flags.to_numpy(dtype=bool, na_value=na_policy == "drop")
    retained = int(keep.sum())
    removed = len(keep) - retained
    stats = {
        "na_policy": na_policy,
        "n_before": len(keep),
        "n_after": retained,
        "n_removed": removed,
        "n_undefined": missing,
    }
    batch_key = params.get("batch_key")
    if batch_key:
        batches = groups_for(table, batch_key)
        sizes = [len(pos) for pos in batches.values()]
        kept = [int(keep[pos].sum()) for pos in batches.values()]
        stats["by_batch"] = {
            "batch": [batch or "" for batch in batches],
            "batch_missing": [batch is None for batch in batches],
            "n_before": sizes,
            "n_retained": kept,
            "n_removed": [n - k for n, k in zip(sizes, kept)],
        }
    if isinstance(data, ad.AnnData):
        if data.isbacked:
            raise ValueError("Load backed AnnData into memory with to_memory() before filtering.")
        if copy:
            result = data[keep].copy()
        else:
            data._inplace_subset_obs(keep)
            result = data
    else:
        result = data.iloc[keep].copy()
        if not copy:
            update = getattr(data, "_update_inplace", None)
            if update is None:
                raise NotImplementedError("This pandas version requires copy=True for filtering.")
            update(result)
            result = data
    container(result)[1][key_added or "verymad"]["filtering"] = stats
    print(
        f"veryMADpy retained {retained:,}/{len(keep):,} observations "
        f"and removed {removed:,} ({missing:,} undefined, policy: {na_policy})."
    )
    return result if copy else None
