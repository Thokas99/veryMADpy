from collections.abc import Mapping

import anndata as ad
import numpy as np
import pandas as pd

from .._groups import observation_groups
from .._run import fitted_run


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
    table, metadata = fitted_run(data, key_added)
    params = metadata.get("params", {})
    if params.get("schema_version", 1) not in (1, 2):
        raise ValueError("Unsupported veryMAD metadata schema.")
    thresholds = metadata["thresholds"]
    if not isinstance(thresholds, Mapping):
        raise TypeError("Invalid veryMAD threshold metadata.")
    batch_key = params.get("batch_key")
    groups = dict(observation_groups(table, batch_key)) if batch_key else {None: slice(None)}
    combined_key = params.get("combined_key", "mad_outlier")
    columns = {}
    if "flag_columns" in params:
        columns = dict(zip(params["metric_names"], params["flag_columns"]))
    rows = []
    for row in pd.DataFrame(dict(thresholds)).to_dict("records"):
        batch = row.get("batch") if batch_key and not row.pop("batch_missing", False) else None
        if batch_key:
            row["batch"] = batch
        metric = row["metric"]
        flag_column = columns.get(metric, f"{metric}_mad_outlier")
        if flag_column not in table:
            raise KeyError(f"Missing flag column `{flag_column}`.")
        for field in ("n_obs", "flagged", "undefined"):
            if field in row:
                row[f"{field}_fit"] = row[field]
        flags = table[flag_column].iloc[groups.get(batch, slice(0, 0))]
        row.update(_flag_counts(flags))
        rows.append(row)
    if include_combined:
        flag_columns = list(columns.values()) or [
            f"{metric}_mad_outlier" for metric in dict.fromkeys(thresholds.get("metric", []))
        ]
        if combined_key not in table:
            raise KeyError(f"Missing flag column `{combined_key}`.")
        for batch, positions in groups.items():
            flags = table[combined_key].iloc[positions]
            hits = np.zeros(len(flags), dtype=np.intp)
            for column in flag_columns:
                hits += table[column].iloc[positions].to_numpy(dtype=bool, na_value=False)
            row = {"metric": None, "status": "combined", **_flag_counts(flags)}
            row["flagged_multiple"] = int(np.count_nonzero(hits > 1))
            if batch_key:
                row["batch"] = batch
            rows.append(row)
    summary = pd.DataFrame(rows)
    order = [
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
    return summary.reindex(columns=[column for column in order if column in summary])


def _flag_counts(flags: pd.Series) -> dict[str, int | float]:
    flagged, undefined = int(flags.sum()), int(flags.isna().sum())
    classified = len(flags) - undefined
    fraction = flagged / classified if classified else np.nan
    return {
        "n_obs": len(flags),
        "flagged": flagged,
        "undefined": undefined,
        "fraction_flagged": fraction,
        "flagged_pct": 100 * fraction,
    }
