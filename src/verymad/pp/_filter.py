import anndata as ad
import numpy as np
import pandas as pd

from .._groups import observation_groups
from .._run import fitted_run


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
    table, metadata = fitted_run(data, key_added)
    params = metadata.get("params", {})
    flag_key = params.get("combined_key", "mad_outlier")
    if flag_key not in table:
        raise KeyError(f"Missing combined flag column `{flag_key}` for the fitted run.")
    flags = table[flag_key]
    if not isinstance(flags, pd.Series) or not pd.api.types.is_bool_dtype(flags.dtype):
        raise TypeError(f"Combined flag column `{flag_key}` must be a unique Boolean column.")
    undefined = int(flags.isna().sum())
    if undefined and na_policy == "raise":
        raise ValueError(
            f"{undefined} observations have undefined QC flags. "
            "Choose na_policy='keep' or na_policy='drop' explicitly."
        )
    keep = ~flags.to_numpy(dtype=bool, na_value=na_policy == "drop")
    retained = int(keep.sum())
    batch_key = params.get("batch_key", "")
    stats = {
        "na_policy": na_policy,
        "n_before": len(table),
        "n_after": retained,
        "n_removed": len(table) - retained,
        "n_undefined": undefined,
    }
    if batch_key:
        rows = {"batch": [], "batch_missing": [], "n_before": [], "n_retained": [], "n_removed": []}
        for batch, positions in observation_groups(table, batch_key):
            n_retained = int(keep[positions].sum())
            rows["batch"].append(batch if batch is not None else "")
            rows["batch_missing"].append(batch is None)
            rows["n_before"].append(len(positions))
            rows["n_retained"].append(n_retained)
            rows["n_removed"].append(len(positions) - n_retained)
        stats["by_batch"] = rows

    if isinstance(data, ad.AnnData):
        if data.isbacked:
            raise ValueError("Load backed AnnData into memory with to_memory() before filtering.")
        if copy:
            result = data[keep].copy()
        else:
            data._inplace_subset_obs(keep)
            result = data
        store = result.uns
    else:
        result = data.iloc[keep].copy()
        if not copy:
            # shortcut: pandas has no public positional in-place subset; use it when available.
            update = getattr(data, "_update_inplace", None)
            if update is None:
                raise NotImplementedError("This pandas version requires copy=True for filtering.")
            update(result)
            result = data
        store = result.attrs
    store[key_added or "verymad"]["filtering"] = stats
    print(
        f"veryMADpy retained {retained:,}/{len(keep):,} observations "
        f"and removed {len(keep) - retained:,} ({undefined:,} undefined, policy: {na_policy})."
    )
    return result if copy else None
