from collections.abc import Mapping

import anndata as ad
import numpy as np
import pandas as pd
from pandas.api.types import is_bool_dtype, is_numeric_dtype

CONSTANT = 1.4826


def container(data):
    if isinstance(data, ad.AnnData):
        return data.obs, data.uns
    if isinstance(data, pd.DataFrame):
        return data, data.attrs
    raise TypeError("`data` must be an AnnData object or pandas DataFrame.")


def fitted_run(data, key):
    table, store = container(data)
    key = key or "verymad"
    run = store.get(key)
    if not isinstance(run, Mapping) or "thresholds" not in run:
        raise KeyError(f"No veryMAD run `{key}` found. Run flag_mad_outliers first.")
    return table, run


def groups_for(table, key, *, plotting=False):
    if key is None:
        return {None: slice(None)}
    role = "Grouping" if plotting else "Batch"
    if key not in table:
        raise KeyError(f"Missing {role.lower()} column `{key}`.")
    labels = table[key]
    if not isinstance(labels, pd.Series):
        name = "name" if plotting else "column name"
        raise TypeError(f"{role} column `{key}` must have a unique {name}.")
    codes, levels = pd.factorize(labels)
    if not plotting and any(not isinstance(level, str) for level in levels):
        raise TypeError(f"Batch column `{key}` must contain string labels.")
    names = list(map(str, levels))
    if len(set(names)) != len(names):
        raise ValueError("Grouping labels must have distinct string representations.")
    positions = pd.Series(codes).groupby(codes, sort=False).indices
    return {None if code == -1 else names[code]: rows for code, rows in positions.items()}


def numeric(dtype):
    return is_numeric_dtype(dtype) and not is_bool_dtype(dtype)


def numeric_values(series, metric):
    if not numeric(series.dtype):
        raise TypeError(f"QC metric column(s) must be numeric: {metric}.")
    values = series.to_numpy(dtype=float, na_value=np.nan)
    if np.isinf(values).any():
        raise ValueError(f"Metric `{metric}` contains non-finite values.")
    return values


def transform_values(values, method, metric):
    if method == "log1p":
        if np.any((values < 0) & np.isfinite(values)):
            raise ValueError(f"`log1p` requires non-negative values in `{metric}`.")
        return np.log1p(values)
    if method == "log10":
        if np.any((values <= 0) & np.isfinite(values)):
            raise ValueError(f"`log10` requires positive values in `{metric}`.")
        return np.log10(values)
    return values


def location_spread(values, reducer, axis=0):
    median = reducer(values, axis=axis, keepdims=True)
    return median, reducer(np.abs(values - median), axis=axis, keepdims=True)
