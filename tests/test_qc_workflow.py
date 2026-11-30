from inspect import signature

import anndata as ad
import numpy as np
import pandas as pd
import pytest

import verymadpy as vm


def test_default_policy_and_replacement():
    data = pd.DataFrame(
        {
            "total_counts": [10, 20, 30, 40, 50],
            "n_genes_by_counts": [1, 2, 3, 4, 5],
            "pct_counts_mt": [1, 2, 3, 4, 5],
            "log1p_total_counts": [-100] * 5,
            "pct_counts_ribo": [10] * 5,
        }
    )
    result = vm.pp.flag_mad_outliers(data)
    report = vm.pp.summarize_mad(result)
    assert report["metric"].tolist() == ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
    assert report["direction"].tolist() == ["both", "both", "upper"]
    assert report["transform"].tolist() == ["log1p", "log1p", "none"]
    assert report["median"].iat[0] == pytest.approx(np.log1p(30))
    assert report["n_mads"].tolist() == [4, 4, 4]
    values = np.log1p(data["total_counts"].to_numpy())
    centre = np.median(values)
    scaled_mad = 1.4826 * np.median(np.abs(values - centre))
    assert report["lower"].iat[0] == pytest.approx(centre - 4 * scaled_mad)
    assert report["upper"].iat[0] == pytest.approx(centre + 4 * scaled_mad)
    mito = data["pct_counts_mt"].to_numpy()
    mito_centre = np.median(mito)
    mito_scaled_mad = 1.4826 * np.median(np.abs(mito - mito_centre))
    assert report["upper"].iat[2] == pytest.approx(mito_centre + 4 * mito_scaled_mad)
    assert report["mad_scale"].tolist() == ["scaled"] * 3
    overridden = vm.pp.flag_mad_outliers(data, n_mads=2)
    assert vm.pp.summarize_mad(overridden)["n_mads"].tolist() == [2, 2, 2]
    custom_default = vm.pp.flag_mad_outliers(data, metrics=["total_counts"])
    assert vm.pp.summarize_mad(custom_default)["n_mads"].tolist() == [3]
    high = pd.DataFrame(
        {
            "total_counts": [9, 10, 10, 11, 10, 10_000],
            "n_genes_by_counts": [99, 100, 100, 101, 100, 10_000],
            "pct_counts_mt": [1, 2, 2, 2, 3, 80],
        }
    )
    high_flagged = vm.pp.flag_mad_outliers(high)
    assert bool(high_flagged["total_counts_mad_outlier"].iat[-1])
    assert bool(high_flagged["n_genes_by_counts_mad_outlier"].iat[-1])
    assert bool(high_flagged["pct_counts_mt_mad_outlier"].iat[-1])
    with pytest.warns(UserWarning, match="No pct_counts_mt"):
        without_mito = vm.pp.flag_mad_outliers(data.drop(columns="pct_counts_mt"))
    assert len(vm.pp.summarize_mad(without_mito)) == 2
    assert vm.pp.summarize_mad(without_mito)["n_mads"].tolist() == [4, 4]
    with pytest.raises(KeyError, match="n_genes_by_counts"):
        vm.pp.flag_mad_outliers(data.drop(columns="n_genes_by_counts"))
    custom = vm.pp.flag_mad_outliers(
        data.rename(columns={"pct_counts_mt": "mitochondrial"}),
        metrics={"mitochondrial": {"tail": "upper", "n_mads": 1}},
    )
    assert vm.pp.summarize_mad(custom)["metric"].tolist() == ["mitochondrial"]


def _fitted_frame():
    obs = pd.DataFrame(
        {
            "x": [1.0, 101, 2, 102, 3, 103, 4, 104, 100, 105, np.nan],
            "sample": ["A", "B"] * 5 + [None],
        },
        index=["same"] * 11,
    )
    return vm.pp.flag_mad_outliers(obs, metrics={"x": "upper"}, batch_key="sample", key_added="qc")


def test_filter_dataframe_policies_and_duplicate_indices(capsys):
    frame = _fitted_frame()
    with pytest.raises(KeyError, match="flag_mad_outliers"):
        vm.pp.filter(frame)
    with pytest.raises(ValueError, match="undefined QC flags"):
        vm.pp.filter(frame, key_added="qc")
    assert len(frame) == 11
    kept = vm.pp.filter(frame, key_added="qc", na_policy="keep")
    assert len(kept) == 10
    assert pd.isna(kept["x"].iat[-1])
    assert "filtering" not in frame.attrs["qc"]
    assert "retained 10/11" in capsys.readouterr().out
    assert vm.pp.filter(frame, key_added="qc", na_policy="drop", copy=False) is None
    assert frame.index.tolist() == ["same"] * 9
    assert frame["x"].tolist() == [1, 101, 2, 102, 3, 103, 4, 104, 105]
    assert frame.attrs["qc"]["filtering"]["by_batch"]["n_removed"] == [1, 0, 1]


def test_filter_anndata_roundtrip(tmp_path):
    obs = _fitted_frame()
    run = obs.attrs.pop("qc")
    obs.index = [f"cell{i}" for i in range(len(obs))]
    data = ad.AnnData(np.arange(22).reshape(11, 2), obs=obs, uns={"qc": run, "other": "keep"})
    data.layers["counts"] = data.X.copy()
    data.obsm["X_test"] = data.X.copy()
    data.raw = data
    path = tmp_path / "before.h5ad"
    data.write_h5ad(path)
    loaded = ad.read_h5ad(path)
    result = vm.pp.filter(loaded, key_added="qc", na_policy="drop")
    assert len(loaded) == 11
    assert result.obs_names.tolist() == [f"cell{i}" for i in [*range(8), 9]]
    assert result.var_names.equals(loaded.var_names)
    assert (result.X == result.layers["counts"]).all()
    assert (result.X == result.raw.X).all()
    assert (result.X == result.obsm["X_test"]).all()
    assert result.uns["other"] == "keep"
    pd.testing.assert_frame_equal(
        pd.DataFrame(result.uns["qc"]["thresholds"]), pd.DataFrame(loaded.uns["qc"]["thresholds"])
    )
    path = tmp_path / "after.h5ad"
    result.write_h5ad(path)
    restored = ad.read_h5ad(path)
    assert restored.uns["qc"]["filtering"]["n_after"] == 9
    report = vm.pp.summarize_mad(restored, key_added="qc")
    assert report["n_obs_fit"].tolist() == [5, 5, 1]
    assert report["n_obs"].tolist() == [4, 5, 0]
    assert vm.pp.filter(loaded, key_added="qc", na_policy="drop", copy=False) is None
    assert loaded.obs_names.equals(result.obs_names)


def test_scanpy_three_call_workflow():
    sc = pytest.importorskip("scanpy")
    rng = np.random.default_rng(42)
    counts = rng.poisson(rng.uniform(0.2, 5, size=(30, 1)), size=(30, 25))
    data = ad.AnnData(counts)
    data.var["mt"] = np.arange(25) < 4
    data.obs["sample_id"] = ["a", "b"] * 15
    options = (
        {"out": False}
        if "out" in signature(sc.pp.calculate_qc_metrics).parameters
        else {"inplace": True}
    )
    sc.pp.calculate_qc_metrics(data, qc_vars=["mt"], percent_top=None, **options)
    vm.pp.flag_mad_outliers(data, batch_key="sample_id")
    result = vm.pp.filter(data)
    assert len(result) <= len(data)
    assert result.uns["verymad"]["filtering"]["n_before"] == 30


def test_plotting_requires_optional_dependencies(monkeypatch):
    import builtins

    original = builtins.__import__

    def without_plotting(name, *args, **kwargs):
        if name.split(".")[0] in {"matplotlib", "seaborn"}:
            raise ImportError(name)
        return original(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", without_plotting)
    data = _fitted_frame()
    assert len(vm.pp.summarize_mad(data, key_added="qc")) == 3
    for plot in (vm.pl.violin, vm.pl.raincloud, vm.pl.outlier_summary, vm.pl.qc_summary):
        with pytest.raises(ImportError, match=r"veryMADpy\[plot\]"):
            plot(data, key_added="qc")
