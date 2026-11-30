import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.stats import median_abs_deviation

import verymad
import verymadpy as vm


def test_namespaces_and_raw_scaled_reference():
    assert vm.pp.flag_mad_outliers is verymad.pp.flag_mad_outliers
    assert vm.pp.mad_scale is verymad.pp.mad_scale
    assert vm.__version__ == verymad.__version__
    x = np.array([1, 2, 3, 4, 100])
    result = vm.pp.flag_mad_outliers(
        pd.DataFrame({"x": x, "y": x}),
        metrics={
            "x": {"tail": "upper", "n_mads": 2, "mad_scale": "raw", "transform": "log10"},
            "y": "lower",
        },
        transform="log1p",
    )
    a, b = vm.pp.summarize_mad(result).itertuples(index=False)
    for row, values, factor, distance in [(a, np.log10(x), 1, 2), (b, np.log1p(x), 1.4826, 3)]:
        spread = median_abs_deviation(values)
        assert row.raw_mad == pytest.approx(spread)
        assert row.scaled_mad == pytest.approx(1.4826 * spread)
        assert row.mad == pytest.approx(factor * spread)
        threshold = (
            np.median(values) + (1 if row.direction == "upper" else -1) * distance * factor * spread
        )
        assert getattr(row, row.direction) == pytest.approx(threshold)
    assert a.upper_raw == pytest.approx(10**a.upper)


def test_batches_expose_local_outlier_and_preserve_duplicate_indices(tmp_path):
    sample = ["a", "b"] * 5 + ["b", "b", "tiny", None]
    x = [1, 100, 2, 101, 3, 102, 4, 103, 40, 104, 105, 106, 2, 900]
    obs = pd.DataFrame(
        {"x": x, "y": x, "sample": pd.Categorical(sample, categories=["a", "b", "tiny", "empty"])},
        index=["cell"] * len(x),
    )
    pooled = vm.pp.flag_mad_outliers(obs, metrics=["x"], n_mads=3)
    assert not bool(pooled["mad_outlier"].iloc[8])
    with pytest.warns(UserWarning, match="tiny"):
        frame = vm.pp.flag_mad_outliers(
            obs, metrics={"x": "upper", "y": "upper"}, batch_key="sample"
        )
    assert frame.index.equals(obs.index)
    assert frame["mad_outlier"].iloc[8]
    assert frame["mad_outlier"].iloc[-2:].isna().all()
    obs.index = [f"cell{i}" for i in range(len(obs))]
    data = ad.AnnData(np.ones((len(obs), 1)), obs=obs)
    data.layers["counts"] = data.X.copy()
    data.raw = data
    data.obsm["X_test"] = np.ones((len(obs), 2))
    data.uns["unrelated"] = "keep"
    with pytest.warns(UserWarning, match="tiny"):
        assert (
            vm.pp.flag_mad_outliers(
                data, metrics={"x": "upper", "y": "upper"}, batch_key="sample", key_added="qc"
            )
            is None
        )
    assert data.uns["unrelated"] == "keep"
    assert (data.X == data.layers["counts"]).all()
    assert (data.X == data.raw.X).all()
    assert (data.obsm["X_test"] == 1).all()
    summary = vm.pp.summarize_mad(data, key_added="qc", include_combined=True)
    assert set(summary["batch"].dropna()) == {"a", "b", "tiny"}
    combined = summary[(summary["batch"] == "a") & (summary["status"] == "combined")].iloc[0]
    assert combined.flagged == combined.flagged_multiple == 1
    assert combined.fraction_flagged == pytest.approx(0.2)
    assert data.uns["qc"]["params"]["schema_version"] == 2
    path = tmp_path / "batches.h5ad"
    data.write_h5ad(path)
    restored = ad.read_h5ad(path)
    pd.testing.assert_frame_equal(
        summary, vm.pp.summarize_mad(restored, key_added="qc", include_combined=True)
    )
    assert restored.obs["qc"].dtype == "boolean"


def test_validation_before_mutation_and_repeat():
    data = ad.AnnData(
        None,
        obs=pd.DataFrame({"x": [1.0, 2, 3, 4, 10], "y": [0.0, 1, 2, 3, 4]}, index=list("abcde")),
    )
    with pytest.raises(ValueError, match="positive"):
        vm.pp.flag_mad_outliers(data, metrics={"x": "upper", "y": {"transform": "log10"}})
    assert list(data.obs) == ["x", "y"]
    assert not data.uns
    copied = vm.pp.flag_mad_outliers(data, metrics=["x"], copy=True)
    assert "mad_outlier" not in data.obs
    with pytest.raises(ValueError, match="already exist"):
        vm.pp.flag_mad_outliers(copied, metrics=["x"])
    vm.pp.flag_mad_outliers(copied, metrics=["x"], overwrite=True)
    vm.pp.flag_mad_outliers(copied, metrics=["x"], key_added="other")
    assert {"verymad", "other"} <= copied.uns.keys()
    with pytest.raises(ValueError, match="distinct"):
        vm.pp.flag_mad_outliers(copied, metrics=["x"], key_added="x", overwrite=True)


def test_nullable_or_and_legacy_summary():
    original = pd.DataFrame(
        {"a": [100.0, 2, 3, np.nan, 4, 5, 6], "b": [np.nan, np.nan, 3, np.nan, 4, 5, 6]}
    )
    flagged = vm.pp.flag_mad_outliers(original, metrics=["a", "b"], n_mads=2, min_n=4)
    assert flagged["mad_outlier"].iloc[:4].tolist() == [True, pd.NA, False, pd.NA]
    metadata = flagged.attrs["verymad"]
    flagged.attrs["verymad"] = {
        "thresholds": {
            key: metadata["thresholds"][key]
            for key in (
                "metric",
                "direction",
                "transform",
                "status",
                "median",
                "mad",
                "lower",
                "upper",
                "lower_raw",
                "upper_raw",
            )
        }
    }
    assert vm.pp.summarize_mad(flagged)["flagged"].tolist() == [1, 0]


def test_string_batches_and_undefined_diagnostics():
    frame = pd.DataFrame(
        {
            "x": [2.0, 2, 2, 2, 2, np.nan, np.nan, np.nan, np.nan, np.nan],
            "sample": pd.array(["constant"] * 5 + ["missing"] * 5, dtype="string"),
        }
    )
    result = vm.pp.flag_mad_outliers(frame, metrics=["x"], batch_key="sample")
    assert result["mad_outlier"].isna().all()
    summary = vm.pp.summarize_mad(result)
    assert summary["status"].tolist() == ["zero_mad", "all_missing"]
    assert summary["n_valid"].tolist() == [5, 0]
    assert summary["undefined"].tolist() == [5, 5]
    assert summary["fraction_flagged"].isna().all()
    frame.loc[0, "x"] = np.inf
    with pytest.raises(ValueError, match="non-finite"):
        vm.pp.flag_mad_outliers(frame, metrics=["x"], batch_key="sample")
    assert "mad_outlier" not in frame
