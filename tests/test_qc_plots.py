import numpy as np
import pandas as pd
import pytest

import verymadpy as vm

matplotlib = pytest.importorskip("matplotlib")
pytest.importorskip("seaborn")
matplotlib.use("Agg")
from matplotlib import pyplot as plt


@pytest.mark.parametrize("batch_key", [None, "sample"])
def test_violin_thresholds_units_and_export(tmp_path, batch_key):
    data = pd.DataFrame(
        {"x": [1, 2, 3, 4, 30, 11, 12, 13, 14, 40], "sample": ["a"] * 5 + ["b"] * 5}
    )
    result = vm.pp.flag_mad_outliers(
        data, metrics={"x": "both"}, transform="log1p", batch_key=batch_key
    )
    report = vm.pp.summarize_mad(result)
    fig, axis = plt.subplots()
    order = ["b", "a"] if batch_key else None
    png = tmp_path / "qc.png"
    axes = vm.pl.violin(result, order=order, ax=axis, show=False, save=png, max_points=2)
    assert axes == (axis,)
    assert png.read_bytes().startswith(b"\x89PNG")
    legend = axis.get_legend()
    assert legend is not None
    anchor = legend.get_bbox_to_anchor().transformed(axis.transAxes.inverted())
    assert anchor.x0 == pytest.approx(1.02)
    assert anchor.y1 == pytest.approx(1)
    for line in axis.lines:
        if line.get_label() == "Upper cutoff":
            assert line.get_ydata()[0] == pytest.approx(report["upper_raw"].iloc[0])
            if batch_key:
                assert np.mean(line.get_xdata()) == pytest.approx(1)
            break
    else:
        pytest.fail("Upper cutoff missing")
    plt.close(fig)
    svg = tmp_path / "qc.svg"
    (axis,) = vm.pl.violin(result, transformed=True, show=False, save=svg)
    assert "<svg" in svg.read_text()
    cutoffs = [line.get_ydata()[0] for line in axis.lines if line.get_linestyle() == ":"]
    assert cutoffs == pytest.approx(report["upper"].tolist())
    plt.close(axis.figure)


def test_outlier_summary_and_degenerate_distributions(tmp_path):
    data = pd.DataFrame({"x": [1.0, 2, 3, 4, 100, np.nan], "y": [4.0] * 6, "z": [np.nan] * 6})
    result = vm.pp.flag_mad_outliers(data, metrics=["x", "y", "z"], n_mads=2)
    pdf = tmp_path / "summary.pdf"
    fig, axis = plt.subplots()
    assert vm.pl.outlier_summary(result, percent=True, ax=axis, show=False, save=pdf) is axis
    assert pdf.read_bytes().startswith(b"%PDF")
    legend = axis.get_legend()
    assert legend is not None
    anchor = legend.get_bbox_to_anchor().transformed(axis.transAxes.inverted())
    assert anchor.x0 == pytest.approx(1.02)
    assert anchor.y1 == pytest.approx(1)
    assert axis.containers[0][0].get_width() == pytest.approx(100 / 6)
    assert axis.containers[1][0].get_width() == pytest.approx(100 / 6)
    assert "Combined (unique cells)" in [text.get_text() for text in axis.get_yticklabels()]
    plt.close(fig)
    axes = vm.pl.violin(result, show=False)
    assert len(axes) == 3
    assert axes[2].texts[0].get_text() == "No finite values"
    assert not any("cutoff" in line.get_label() for line in axes[1].lines)
    plt.close(axes[0].figure)
    axes = vm.pl.violin(result.iloc[:0], show=False)
    assert all(axis.texts[0].get_text() == "No finite values" for axis in axes)
    plt.close(axes[0].figure)


def _named_run():
    n = 12
    return vm.pp.flag_mad_outliers(
        pd.DataFrame(
            {
                "total_counts": list(range(1, n)) + [np.nan],
                "n_genes_by_counts": [*range(1, n), 100],
                "pct_counts_mt": [2, 3, 4, 5, 6, 50] * 2,
                "sample_id": ["A"] * 6 + ["B"] * 6,
            }
        ),
        batch_key="sample_id",
        key_added="sample_qc",
    )


def test_raincloud_units_subsampling_and_nonmutation(tmp_path):
    frame = _named_run()
    original = frame.copy()
    table = vm.pp.summarize_mad(frame, key_added="sample_qc")
    expected = table.loc[table.metric.eq("total_counts"), "lower"].to_numpy()
    offsets = []
    for suffix in ("svg", "pdf"):
        fig, ax = plt.subplots()
        path = tmp_path / f"rain.{suffix}"
        result = vm.pl.raincloud(
            frame,
            metrics="total_counts",
            key_added="sample_qc",
            transformed=True,
            ax=ax,
            max_points=2,
            seed=12,
            save=path,
            show=False,
        )
        assert result == (ax,)
        cutoffs = [line.get_ydata()[0] for line in ax.lines if line.get_linestyle() == "--"]
        np.testing.assert_allclose(cutoffs, expected)
        dots = [artist for artist in ax.collections if artist.get_label() == "_observations"]
        assert all(dot.get_rasterized() and len(dot.get_offsets()) == 2 for dot in dots)
        offsets.append(np.concatenate([dot.get_offsets() for dot in dots]))
        assert path.stat().st_size > 1_000
        plt.close(fig)
    np.testing.assert_array_equal(*offsets)
    fig, ax = plt.subplots()
    vm.pl.raincloud(frame, metrics="total_counts", key_added="sample_qc", ax=ax, show=False)
    raw = [line.get_ydata()[0] for line in ax.lines if line.get_linestyle() == "--"]
    np.testing.assert_allclose(raw, table.loc[table.metric.eq("total_counts"), "lower_raw"])
    pd.testing.assert_frame_equal(frame, original)
    pd.testing.assert_frame_equal(vm.pp.summarize_mad(frame, key_added="sample_qc"), table)
    plt.close(fig)


@pytest.mark.parametrize("kind", ["violin", "raincloud"])
def test_qc_summary_current_counts_and_layout(tmp_path, kind):
    frame = _named_run()
    path = tmp_path / f"summary-{kind}.png"
    fig, axes = vm.pl.qc_summary(
        frame, kind=kind, key_added="sample_qc", order=["B", "A"], show=False, save=path
    )
    assert len(fig.axes) == 4
    assert [axis.get_title(loc="left") for axis in axes] == list("ABCD")
    assert path.read_bytes().startswith(b"\x89PNG")
    for axis in axes:
        legend = axis.get_legend()
        assert legend is not None
        anchor = legend.get_bbox_to_anchor().transformed(axis.transAxes.inverted())
        assert anchor.x0 == pytest.approx(1.02)
        assert anchor.y1 == pytest.approx(1)
    report = vm.pp.summarize_mad(frame, key_added="sample_qc", include_combined=True)
    combined = report.loc[report.status.eq("combined")].set_index("batch").loc[["B", "A"]]
    retained = combined.n_obs - combined.flagged - combined.undefined
    for container, expected in zip(
        axes[-1].containers, [retained, combined.flagged, combined.undefined]
    ):
        np.testing.assert_array_equal([bar.get_width() for bar in container], expected)
    plt.close(fig)
    filtered = vm.pp.filter(frame, key_added="sample_qc", na_policy="drop")
    historical = vm.pp.summarize_mad(filtered, key_added="sample_qc")
    np.testing.assert_array_equal(historical.n_obs_fit, report.n_obs_fit.dropna())
    fig, axes = vm.pl.qc_summary(
        filtered,
        kind=kind,
        key_added="sample_qc",
        metrics=["total_counts", "pct_counts_mt"],
        show=False,
    )
    assert len(fig.axes) == 3
    assert sum(bar.get_width() for bar in axes[-1].containers[0]) == len(filtered)
    assert sum(bar.get_width() for bar in axes[-1].containers[1]) == 0
    plt.close(fig)


def test_raincloud_degenerate_and_pooled_custom_metrics():
    data = pd.DataFrame({"x": [1.0] * 5, "missing": [np.nan] * 5})
    flagged = vm.pp.flag_mad_outliers(data, metrics=["x", "missing"])
    axes = vm.pl.raincloud(flagged, max_points=None, show=False)
    dots = [artist for artist in axes[0].collections if artist.get_label() == "_observations"]
    assert len(dots[0].get_offsets()) == 5
    assert axes[1].texts[0].get_text() == "No finite values"
    plt.close(axes[0].figure)
    fig, axes = vm.pl.qc_summary(flagged, metrics="x", show=False)
    assert len(axes) == 2
    assert axes[-1].containers[2][0].get_width() == 5
    plt.close(fig)
