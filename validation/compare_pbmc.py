"""Compare QC policies on verified GEM-X PBMC matrices and render figures."""

import argparse
import itertools
import json
import subprocess
from importlib.metadata import version
from inspect import signature
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from pbmc import CACHE, METRICS, SAMPLES, prepare

import verymadpy as vm

METHODS = ("Pooled MAD", "Batch MAD", "R pooled", "R batch", "Best Practices")
TEAL = "#087e83"
GRAY = "#c6cbd1"
RUST = "#a4493d"


def best_practices(obs):
    """Apply the published raw-MAD rules independently within each donor."""
    transformed = obs.assign(
        logit_mt=np.log(obs["total_counts_mt"] + 1)
        - np.log(obs["total_counts"] - obs["total_counts_mt"] + 1)
    )
    names = (
        "log1p_total_counts",
        "log1p_n_genes_by_counts",
        "pct_counts_in_top_20_genes",
        "logit_mt",
    )
    flags = pd.DataFrame(index=obs.index)
    thresholds = []
    for metric in names:
        flag = pd.Series(False, index=obs.index)
        for sample, group in transformed.groupby("sample_id", observed=True, sort=False):
            values = group[metric]
            median = np.median(values)
            mad = np.median(np.abs(values - median))
            mitochondrial = metric == "logit_mt"
            upper = median + (3 if mitochondrial else 5) * mad
            lower = np.nan if mitochondrial else median - 5 * mad
            calls = values.gt(upper)
            if mitochondrial:
                calls &= group["pct_counts_mt"].gt(8)
            else:
                calls |= values.lt(lower)
            flag.loc[group.index] = calls
            thresholds.append(
                {
                    "sample_id": sample,
                    "metric": metric,
                    "median": median,
                    "raw_mad": mad,
                    "lower": lower,
                    "upper": upper,
                    "absolute_pct_floor": 8 if mitochondrial else np.nan,
                }
            )
        flags[metric] = flag
    return flags, pd.DataFrame(thresholds)


def compare_scuttle(obs, summaries, cache, output):
    # Write the same binary float values used by the Python fit, including float32 Scanpy metrics.
    r_input = obs[list(METRICS)].astype(float).assign(sample_id=obs["sample_id"])
    r_input.to_csv(cache / "r-input.csv", index_label="cell_id", float_format="%.17g")
    result = subprocess.run(
        [
            "Rscript",
            str(Path(__file__).with_name("scuttle.R")),
            str(cache / "r-input.csv"),
            str(cache / "r-flags.csv"),
            str(cache / "r-thresholds.csv"),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    raw = pd.read_csv(cache / "r-flags.csv", index_col="cell_id")
    if not raw.index.equals(obs.index):
        raise ValueError("scuttle returned unexpected cell IDs or ordering.")
    flags, rows = {}, []
    for mode, key in (("pooled", "pooled"), ("batch", None)):
        prefix = f"{key}_" if key else ""
        names = [f"{prefix}{m}" if key else f"{m}_mad_outlier" for m in METRICS]
        r_names = [f"{mode}_{m}" for m in METRICS]
        r_flags = raw[r_names].astype("boolean")
        flags[mode] = r_flags.any(axis=1, skipna=False)
        for metric, left, right in zip(METRICS, names, r_names):
            vm_flags = obs[left].astype("boolean")
            equal = (vm_flags.eq(r_flags[right])).fillna(False) | (
                vm_flags.isna() & r_flags[right].isna()
            )
            rows.append({"mode": mode, "metric": metric, "disagreements": int((~equal).sum())})
    parity = pd.DataFrame(rows)
    parity.to_csv(output / "r_flag_parity.csv", index=False)
    thresholds = pd.read_csv(cache / "r-thresholds.csv")
    expected = pd.concat(
        [
            report.assign(
                mode=mode,
                sample_id=report.get("batch", "Pooled"),
                python_cutoff=report["lower"].fillna(report["upper"]),
            )[["mode", "metric", "sample_id", "python_cutoff"]]
            for mode, report in summaries.items()
        ],
        ignore_index=True,
    )
    parity_thresholds = expected.merge(
        thresholds,
        on=["mode", "metric", "sample_id"],
        validate="one_to_one",
        how="outer",
        indicator=True,
    )
    if not parity_thresholds["_merge"].eq("both").all():
        raise ValueError("R and Python threshold groups differ.")
    parity_thresholds = parity_thresholds.drop(columns="_merge")
    parity_thresholds["absolute_error"] = (
        parity_thresholds["python_cutoff"] - parity_thresholds["cutoff"]
    ).abs()
    parity_thresholds.to_csv(output / "r_threshold_parity.csv", index=False)
    if parity["disagreements"].any() or not np.allclose(
        parity_thresholds["python_cutoff"], parity_thresholds["cutoff"], atol=1e-12, rtol=0
    ):
        raise ValueError("Equivalent scuttle and veryMADpy settings disagree.")
    return flags, result.stdout.strip()


def embedding(data, cache):
    path = cache / f"umap-scanpy-{version('scanpy')}.csv"
    if path.exists():
        cached = pd.read_csv(path, index_col="cell_id")
        if cached.index.equals(data.obs_names):
            return cached
    # This copy is only for visualization. Every input cell remains eligible.
    visual = sc.AnnData(data.X.copy(), obs=pd.DataFrame(index=data.obs_names))
    sc.pp.normalize_total(visual, target_sum=10_000)
    sc.pp.log1p(visual)
    sc.pp.highly_variable_genes(visual, n_top_genes=2_000)
    sc.pp.pca(visual, n_comps=40, mask="highly_variable", random_state=0)
    sc.pp.neighbors(visual, n_neighbors=15, n_pcs=40, random_state=0)
    sc.tl.umap(visual, random_state=0)
    coords = pd.DataFrame(visual.obsm["X_umap"], index=data.obs_names, columns=["UMAP 1", "UMAP 2"])
    coords.to_csv(path, index_label="cell_id")
    return coords


def render(data, filtered, tables, coords, calls, output, cell_types):
    sns.set_theme(
        context="paper",
        style="white",
        font="DejaVu Sans",
        font_scale=1.1,
        rc={
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 150,
            "savefig.dpi": 300,
        },
    )

    def save(fig, name):
        for suffix in ("svg", "pdf"):
            fig.savefig(output / f"{name}.{suffix}", bbox_inches="tight")
        plt.close(fig)

    def threshold_dots(axes):
        for metric, ax in zip(METRICS, axes):
            batch = tables["batch"].query("metric == @metric").set_index("batch").loc[list(SAMPLES)]
            pooled = tables["pooled"].query("metric == @metric").iloc[0]
            side = "upper_raw" if metric == "pct_counts_mt" else "lower_raw"
            ax.axvline(pooled[side], color="#535d66", linestyle="--", label="Pooled cutoff")
            ax.scatter(batch[side], list(SAMPLES), color=TEAL, label="Batch cutoff", zorder=3)
            ax.set_title(metric.replace("_", " "))
            ax.set_xlabel("Cutoff in original units")
            ax.invert_yaxis()
        axes[0].legend(frameon=False)

    def rates(ax):
        sample = tables["sample"]
        methods = ["Pooled MAD", "Batch MAD", "Best Practices"]
        sns.pointplot(
            data=sample[sample["method"].isin(methods)],
            x="flagged_pct",
            y="sample_id",
            hue="method",
            hue_order=methods,
            order=list(SAMPLES),
            dodge=0.45,
            markers=["o", "s", "^"],
            palette=["#5b6470", TEAL, RUST],
            linestyles="none",
            errorbar=None,
            ax=ax,
        )
        ax.set(xlabel="Flagged (% of all donor cells)", ylabel="", title="Flagging by donor")
        ax.legend(
            frameon=False, title=None, loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=3
        )

    def umap(ax):
        flagged = calls["Batch MAD"].to_numpy(dtype=bool)
        for mask, color, label in ((~flagged, GRAY, "Retained"), (flagged, RUST, "Flagged")):
            subset = coords.iloc[mask]
            ax.scatter(
                subset.iloc[:, 0],
                subset.iloc[:, 1],
                c=color,
                s=2.5,
                linewidths=0,
                rasterized=True,
                label=label,
                alpha=0.85,
            )
        ax.set(xlabel="UMAP 1", ylabel="UMAP 2", title="Batch MAD flags on the pre-QC embedding")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.legend(frameon=False, markerscale=3)

    def agreement(ax):
        matrix = tables["jaccard"].loc[list(METHODS), list(METHODS)]
        sns.heatmap(
            matrix,
            vmin=0,
            vmax=1,
            cmap="crest",
            annot=True,
            fmt=".2f",
            square=True,
            cbar_kws={"label": "Jaccard"},
            ax=ax,
        )
        ax.set_title("Overlap of flagged cell sets")
        ax.tick_params(axis="x", rotation=35)
        ax.tick_params(axis="y", rotation=0)

    axes = vm.pl.violin(data, palette=[TEAL], show=False)
    save(axes[0].figure, "qc_violins")
    ax = vm.pl.outlier_summary(data, percent=True, palette=[RUST, GRAY], show=False)
    save(ax.figure, "metric_outliers")
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3), layout="constrained")
    threshold_dots(axes)
    save(fig, "threshold_comparison")
    for name, draw, size in (
        ("sample_rates", rates, (6, 3)),
        ("flagged_umap", umap, (6, 4.5)),
        ("method_agreement", agreement, (6, 5)),
    ):
        fig, ax = plt.subplots(figsize=size, layout="constrained")
        draw(ax)
        save(fig, name)
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7.5), layout="constrained", sharey="col")
    vm.pl.violin(data, palette=[GRAY], ax=axes[0], show=False)
    vm.pl.violin(filtered, palette=[TEAL], ax=axes[1], show=False)
    axes[0, 0].set_ylabel("Before QC\nOriginal units")
    axes[1, 0].set_ylabel("After QC\nOriginal units")
    for ax in [*axes[0, 1:], *axes[1]]:
        if ax.legend_:
            ax.legend_.remove()
    save(fig, "before_after")

    if not cell_types.empty:
        retained = cell_types.query("method == 'Batch MAD'").sort_values("retained_pct")
        fig, ax = plt.subplots(figsize=(7.5, 5), layout="constrained")
        labels = [
            f"{label}  (n={n:,})" for label, n in zip(retained["cell_type"], retained["cells"])
        ]
        ax.scatter(retained["retained_pct"], labels, color=TEAL)
        ax.set(
            xlim=(0, 103),
            xlabel="Retained (% within vendor label)",
            title="Batch MAD retention in Donor 1",
        )
        ax.invert_yaxis()
        save(fig, "cell_type_retention")

    fig, axes = plt.subplots(2, 2, figsize=(12, 9), layout="constrained")
    rates(axes[0, 0])
    umap(axes[0, 1])
    agreement(axes[1, 0])
    ax = axes[1, 1]
    sensitivity = tables["sensitivity"]
    sns.lineplot(
        data=sensitivity,
        x="n_mads",
        y="flagged_pct",
        hue="sample_id",
        style="sample_id",
        palette=sns.light_palette(TEAL, n_colors=5)[1:],
        markers=True,
        dashes=True,
        ax=ax,
    )
    ax.set(
        xlabel="Scaled MAD cutoff",
        ylabel="Flagged (% of donor cells)",
        title="Sensitivity to the batch MAD cutoff",
    )
    ax.set_xticks([2, 3, 4, 5])
    ax.legend(frameon=False, title=None)
    for label, ax in zip("ABCD", axes.flat):
        ax.text(-0.13, 1.06, label, transform=ax.transAxes, fontweight="bold", fontsize=12)
    save(fig, "summary_panel")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--output", type=Path, default=Path("docs/validation/figures"))
    args = parser.parse_args()
    cache, figures = args.cache, args.output
    output = figures.parent / "tables"
    figures.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    data = prepare(cache)
    qc_signature = str(signature(sc.pp.calculate_qc_metrics))
    print(f"Scanpy {version('scanpy')}: {qc_signature}", flush=True)
    sc.pp.calculate_qc_metrics(data, qc_vars=["mt"], percent_top=(20, 50, 100, 200, 500), out=False)
    vm.pp.flag_mad_outliers(data, batch_key="sample_id")
    filtered = vm.pp.filter(data)
    vm.pp.flag_mad_outliers(data, key_added="pooled")
    obs = data.obs
    summaries = {
        "pooled": vm.pp.summarize_mad(data, key_added="pooled"),
        "batch": vm.pp.summarize_mad(data),
    }
    for mode, table in summaries.items():
        table.to_csv(output / f"{mode}_thresholds.csv", index=False)
    r_calls, r_version = compare_scuttle(obs, summaries, cache, output)
    bp_flags, bp_thresholds = best_practices(obs)
    bp_thresholds.to_csv(output / "best_practices_thresholds.csv", index=False)
    calls = pd.DataFrame(
        dict(
            zip(
                METHODS,
                [
                    obs["pooled"],
                    obs["mad_outlier"],
                    r_calls["pooled"],
                    r_calls["batch"],
                    bp_flags.any(axis=1),
                ],
            )
        ),
        index=obs.index,
    )
    sample = []
    for name in calls:
        for donor, values in calls[name].groupby(obs["sample_id"], observed=True):
            flagged, undefined = int(values.sum()), int(values.isna().sum())
            sample.append(
                {
                    "method": name,
                    "sample_id": donor,
                    "cells": len(values),
                    "flagged": flagged,
                    "retained": len(values) - flagged - undefined,
                    "undefined": undefined,
                    "flagged_pct": 100 * flagged / len(values),
                }
            )
    sample = pd.DataFrame(sample)
    sample.to_csv(output / "sample_rates.csv", index=False)

    jaccard = pd.DataFrame(index=METHODS, columns=METHODS, dtype=float)
    pairwise = []
    for a, b in itertools.product(METHODS, repeat=2):
        left, right = calls[a], calls[b]
        valid = left.notna() & right.notna()
        a_set, b_set = left[valid], right[valid]
        union, intersect = int((a_set | b_set).sum()), int((a_set & b_set).sum())
        jaccard.loc[a, b] = intersect / union if union else np.nan
        pairwise.append(
            {
                "method_a": a,
                "method_b": b,
                "jointly_classified": int(valid.sum()),
                "both_flagged": intersect,
                "only_a": int((a_set & ~b_set).sum()),
                "only_b": int((~a_set & b_set).sum()),
                "both_retained": int((~a_set & ~b_set).sum()),
                "jaccard": jaccard.loc[a, b],
            }
        )
    pd.DataFrame(pairwise).to_csv(output / "method_agreement.csv", index=False)
    sensitivity = []
    overlap = []
    for label, cols in (
        ("Pooled MAD", [f"pooled_{m}" for m in METRICS]),
        ("Batch MAD", [f"{m}_mad_outlier" for m in METRICS]),
        ("Best Practices", list(bp_flags)),
    ):
        flags = bp_flags if label == "Best Practices" else obs[cols]
        for donor, frame in flags.groupby(obs["sample_id"], observed=True):
            patterns = frame.value_counts(dropna=False)
            for pattern, count in patterns.items():
                active = "|".join(
                    col for col, flag in zip(cols, pattern) if pd.notna(flag) and flag
                )
                undefined = "|".join(col for col, flag in zip(cols, pattern) if pd.isna(flag))
                overlap.append(
                    {
                        "method": label,
                        "sample_id": donor,
                        "flagged_metrics": active,
                        "undefined_metrics": undefined,
                        "cells": count,
                    }
                )
    pd.DataFrame(overlap).to_csv(output / "metric_overlap.csv", index=False)
    for cutoff in (2, 3, 4, 5):
        result = vm.pp.flag_mad_outliers(
            obs[[*METRICS, "sample_id"]], batch_key="sample_id", n_mads=cutoff
        )
        for donor, flags in result.groupby("sample_id", observed=True)["mad_outlier"]:
            sensitivity.append(
                {
                    "sample_id": donor,
                    "n_mads": cutoff,
                    "flagged": int(flags.sum()),
                    "undefined": int(flags.isna().sum()),
                    "cells": len(flags),
                    "flagged_pct": 100 * flags.sum() / len(flags),
                }
            )
    sensitivity = pd.DataFrame(sensitivity)
    sensitivity.to_csv(output / "cutoff_sensitivity.csv", index=False)

    cell_types = pd.DataFrame()
    if "cell_type" in obs:
        annotated = obs.loc[obs["cell_type"].notna(), ["sample_id", "cell_type"]]
        rows = []
        for method in calls:
            classified = annotated.assign(retained=calls[method].eq(False).loc[annotated.index])
            counts = (
                classified.groupby(["sample_id", "cell_type"], observed=True)["retained"]
                .agg(cells="size", retained="sum")
                .reset_index()
            )
            rows.append(counts.assign(method=method))
        cell_types = pd.concat(rows, ignore_index=True)
        cell_types["retained_pct"] = 100 * cell_types["retained"] / cell_types["cells"]
        cell_types.to_csv(output / "cell_type_retention.csv", index=False)
    pd.read_csv(cache / "provenance.csv").to_csv(output / "provenance.csv", index=False)
    (output / "environment.json").write_text(
        json.dumps(
            {
                **{
                    p: version(p)
                    for p in (
                        "scanpy",
                        "anndata",
                        "verymadpy",
                        "pandas",
                        "numpy",
                        "matplotlib",
                        "seaborn",
                        "umap-learn",
                    )
                },
                "scuttle": r_version,
                "scanpy_qc_signature": qc_signature,
                "shape": list(data.shape),
                "annotated_cells": int(obs["cell_type"].notna().sum()) if "cell_type" in obs else 0,
            },
            indent=2,
        )
        + "\n"
    )
    calls.to_csv(cache / "cell_calls.csv", index_label="cell_id")
    filtered.write_h5ad(cache / "filtered.h5ad")
    print("Comparisons complete. Rendering figures.", flush=True)
    render(
        data,
        filtered,
        {**summaries, "sample": sample, "jaccard": jaccard, "sensitivity": sensitivity},
        embedding(data, cache),
        calls,
        figures,
        cell_types,
    )


if __name__ == "__main__":
    main()
