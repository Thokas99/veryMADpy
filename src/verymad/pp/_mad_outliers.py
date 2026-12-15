"""Private helpers kept importable for the original test suite; thin views over `verymad._fit`."""

from types import SimpleNamespace

import numpy as np
import pandas as pd

from .._fit import fit


def _combine_flags(flags: list[pd.Series], index: pd.Index) -> pd.Series:
    combined = pd.arrays.BooleanArray(np.zeros(len(index), bool), np.zeros(len(index), bool))
    for flag in flags:
        combined |= pd.array(flag, dtype="boolean")  # Kleene union, as before
    return pd.Series(combined, index=index)


def _calculate_metric(
    raw,
    *,
    metric,
    direction,
    n_mads,
    transform,
    min_n,
    zero_mad,
    index,
    mad_scale="scaled",
    missing_batch=False,
):
    spec = {"transform": transform, "tail": direction, "n_mads": n_mads, "mad_scale": mad_scale}
    flag, threshold = fit(
        np.asarray(raw, dtype=float), metric, spec, min_n, zero_mad, missing_batch
    )
    return SimpleNamespace(
        flag=pd.Series(flag, index=index), threshold=threshold, status=threshold["status"]
    )
