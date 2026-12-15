import numpy as np
import pandas as pd

from ._shared import CONSTANT, location_spread, numeric


def mad_scale(
    x: np.ndarray | pd.Series | pd.DataFrame,
    *,
    axis: int = 0,
    center: bool = True,
    scale: bool = True,
    constant: float = CONSTANT,
    na_rm: bool = True,
    zero_mad: str = "zero",
) -> np.ndarray | pd.Series | pd.DataFrame:
    """Robustly center or scale a numeric vector or matrix.

    Parameters
    ----------
    x
        Numeric array, Series, or DataFrame.
    axis
        Scale columns with 0 or rows with 1. Ignored for vectors.
    center
        Subtract the median.
    scale
        Divide by the MAD multiplied by constant.
    constant
        Positive MAD scaling factor. Use 1 for raw MAD.
    na_rm
        Ignore NaNs when estimating location and spread.
    zero_mad
        Use zero (zero), return missing values (na), or raise (error)
        for a slice with zero MAD.

    Returns
    -------
    numpy.ndarray, pandas.Series, or pandas.DataFrame
        Scaled data in the input container type.

    Raises
    ------
    TypeError
        If the input is not numeric or Boolean options have invalid types.
    ValueError
        If the axis or scale factor is invalid, values contain infinities, or
        a zero MAD is encountered with ``zero_mad='error'``.

    Notes
    -----
    The default scaling factor (1.4826) converts raw MAD to the normal
    consistency scale. Set ``constant=1`` to use raw MAD. Missing values are
    preserved in the result. This function does not modify its input.

    See Also
    --------
    flag_mad_outliers : Identify observations beyond fitted MAD thresholds.

    Examples
    --------
    >>> import verymadpy as vm
    >>> scaled = vm.pp.mad_scale(adata.obs["total_counts"])
    """
    if axis not in (0, 1):
        raise ValueError("`axis` must be 0 or 1.")
    if not all(isinstance(value, (bool, np.bool_)) for value in (center, scale, na_rm)):
        raise TypeError("`center`, `scale`, and `na_rm` must be boolean.")
    if zero_mad not in {"zero", "na", "error"}:
        raise ValueError("`zero_mad` must be `zero`, `na`, or `error`.")
    if (
        isinstance(constant, (bool, np.bool_))
        or not isinstance(constant, (int, float, np.integer, np.floating))
        or not np.isfinite(constant)
        or constant <= 0
    ):
        raise ValueError("`constant` must be a positive finite number.")
    if isinstance(x, pd.DataFrame):
        if not all(map(numeric, x.dtypes)):
            raise TypeError("All DataFrame columns must be numeric.")
    elif isinstance(x, pd.Series) and not numeric(x.dtype):
        raise TypeError("`x` must be numeric.")

    if isinstance(x, (pd.Series, pd.DataFrame)):
        values = x.to_numpy(dtype=float, na_value=np.nan)
    else:
        array = np.asarray(x)
        if array.dtype.kind not in "iufm":
            raise TypeError("`x` must be a numeric array, Series, or DataFrame.")
        if array.ndim not in (1, 2):
            raise ValueError("`x` must be one- or two-dimensional.")
        values = array.astype(float)
    if np.isinf(values).any():
        raise ValueError("`x` must not contain Inf or -Inf.")
    result = values.copy() if isinstance(x, (pd.Series, pd.DataFrame)) else values
    if values.size:
        if values.ndim == 1 and axis != 0:
            raise ValueError("`axis=1` is only valid for two-dimensional input.")
        reduction_axis = 0 if values.ndim == 1 else axis
        median, raw = location_spread(values, np.nanmedian if na_rm else np.median, reduction_axis)
        if center:
            result -= median
        if scale:
            spread = raw * float(constant)
            zero = spread == 0
            if zero_mad == "error" and zero.any():
                if values.ndim == 1:
                    raise ValueError("MAD is zero.")
                label = "row" if axis == 1 else "column"
                raise ValueError(f"MAD is zero for {label} {np.flatnonzero(zero)[0]}.")
            result /= np.where(zero, np.nan if zero_mad == "na" else 1.0, spread)
        result[np.isnan(values)] = np.nan
    if isinstance(x, pd.Series):
        return pd.Series(result, index=x.index, name=x.name)
    if isinstance(x, pd.DataFrame):
        return pd.DataFrame(result, index=x.index, columns=x.columns)
    return result
