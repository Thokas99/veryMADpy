"""Read stored results from either supported container."""

from collections.abc import Mapping

import anndata as ad
import pandas as pd


def fitted_run(
    data: ad.AnnData | pd.DataFrame, key_added: str | None
) -> tuple[pd.DataFrame, Mapping]:
    key = key_added or "verymad"
    if isinstance(data, ad.AnnData):
        table, metadata = data.obs, data.uns.get(key)
    elif isinstance(data, pd.DataFrame):
        table, metadata = data, data.attrs.get(key)
    else:
        raise TypeError("`data` must be an AnnData object or pandas DataFrame.")
    if not isinstance(metadata, Mapping) or "thresholds" not in metadata:
        raise KeyError(f"No veryMAD run `{key}` found. Run flag_mad_outliers first.")
    return table, metadata
