"""Frozen numerical parity: R veryMAD reference cases and seeded original-Python regressions.

The R cases were produced by the live parity test against a pinned reference commit, so they
guard parity without requiring R. The random cases come from the original Python implementation
and guard against regressions; they are not independent of it.
"""

import json
from pathlib import Path

import numpy as np
import pytest
from test_r_parity import _assert_r_python_qc, _python_qc

from verymad.pp import mad_scale

GOLDEN = json.loads((Path(__file__).parent / "data" / "golden_parity.json").read_text())
BASE = [1.0, 2.0, 3.0, 4.0, 20.0]
R_CASES = {
    **{
        f"{t}_{d}": (BASE, d, t, 5, "na")
        for d in ("lower", "upper", "both")
        for t in ("none", "log1p", "log10")
    },
    "missing": ([1.0, 2.0, np.nan, 4.0, 20.0], "both", "none", 4, "na"),
    "all_missing": ([np.nan] * 5, "upper", "none", 5, "na"),
    "insufficient": ([1.0, 2.0, np.nan, np.nan, np.nan], "upper", "none", 5, "na"),
    "zero_na": ([1.0, 2.0, 2.0, 2.0, 3.0], "both", "none", 5, "na"),
    "zero_zero": ([1.0, 2.0, 2.0, 2.0, 3.0], "both", "none", 5, "zero"),
    "zero_error": ([1.0, 2.0, 2.0, 2.0, 3.0], "both", "none", 5, "error"),
}


def _floats(values):
    return np.array([np.nan if v is None else float(v) for v in values])


@pytest.mark.parametrize("name", sorted(R_CASES))
def test_frozen_r_qc_parity(name):
    _assert_r_python_qc(GOLDEN["r_reference"]["cases"][name], _python_qc(*R_CASES[name]))


def test_frozen_r_scale_parity():
    cases = GOLDEN["r_reference"]["cases"]
    expected = {
        "scale_vector": mad_scale(np.array([1.0, 2.0, 100.0])).ravel(),
        "scale_columns": mad_scale(np.arange(1, 13, dtype=float).reshape(3, 4), axis=0).ravel(),
        "scale_rows": mad_scale(np.arange(1, 13, dtype=float).reshape(3, 4), axis=1).ravel(),
        "scale_zero_na": mad_scale(np.array([1.0, 1.0, 1.0]), zero_mad="na").ravel(),
        "scale_zero_zero": mad_scale(np.array([1.0, 1.0, 1.0]), zero_mad="zero").ravel(),
    }
    for name, values in expected.items():
        observed = [np.nan if v == "NA" else float(v) for v in cases[name][0].split(",")]
        np.testing.assert_allclose(values, observed, rtol=1e-12, atol=1e-12, equal_nan=True)


@pytest.mark.parametrize("name", sorted(GOLDEN["python_original"]["qc"]))
def test_seeded_qc_matches_original_implementation(name):
    _, transform, direction = name.split("_", 2)
    values = _floats(GOLDEN["python_original"]["values"])
    _assert_r_python_qc(GOLDEN["python_original"]["qc"][name], _python_qc(list(values), direction, transform))


@pytest.mark.parametrize("axis", [0, 1])
def test_seeded_scale_matches_original_implementation(axis):
    matrix = np.array([_floats(row) for row in GOLDEN["python_original"]["matrix"]])
    expected = _floats(GOLDEN["python_original"]["scale"][f"axis{axis}"])
    np.testing.assert_allclose(
        mad_scale(matrix, axis=axis).ravel(), expected, rtol=1e-12, atol=1e-12, equal_nan=True
    )
