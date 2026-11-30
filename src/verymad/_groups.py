"""Positional groups shared by fitting and summaries."""

import numpy as np
import pandas as pd


def observation_groups(table: pd.DataFrame, batch_key: str) -> list[tuple[str | None, np.ndarray]]:
    if batch_key not in table:
        raise KeyError(f"Missing batch column `{batch_key}`.")
    labels = table[batch_key]
    if not isinstance(labels, pd.Series):
        raise TypeError(f"Batch column `{batch_key}` must have a unique column name.")
    codes, levels = pd.factorize(labels, sort=False)
    if not all(isinstance(level, str) for level in levels):
        raise TypeError(f"Batch column `{batch_key}` must contain string labels.")
    grouped = pd.Series(codes).groupby(codes, sort=False).indices
    return [(None if code == -1 else str(levels[code]), pos) for code, pos in grouped.items()]
