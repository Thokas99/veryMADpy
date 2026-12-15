"""Render the plot gallery shown on the plotting API pages and the Visualization tutorial.

The examples run on a small seeded dataset with three samples of different depth,
so the sample-wise thresholds visibly differ. Figures are written to
docs/src/assets/plots/ and committed; rerun this script after changing a plot.
`generate_api.py` reads CASES, so the code on each page is the code that made its figure.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/src/assets/plots"

# function -> [(file stem, caption, snippet)]. Snippets see `vm`, `adata` and `plt`.
CASES: dict[str, list[tuple[str, str, str]]] = {
    "violin": [
        (
            "violin-default",
            "Default metrics with each sample's own lower (dashed) and upper (dotted) cutoffs.",
            "vm.pl.violin(adata, show=False)",
        ),
        (
            "violin-transformed",
            "One metric in fitting units (log1p), where the cutoffs are symmetric.",
            'vm.pl.violin(adata, metrics=["total_counts"], transformed=True, show=False)',
        ),
    ],
    "raincloud": [
        (
            "raincloud-default",
            "Half violin, boxplot and sampled points; density and box use every cell.",
            "vm.pl.raincloud(adata, max_points=300, seed=0, show=False)",
        ),
        (
            "raincloud-mito",
            "A single metric without threshold lines.",
            'vm.pl.raincloud(adata, metrics=["pct_counts_mt"], show_thresholds=False, show=False)',
        ),
    ],
    "outlier_summary": [
        (
            "outlier-counts",
            "Flagged and undefined cells per metric and for the combined flag.",
            "vm.pl.outlier_summary(adata, show=False)",
        ),
        (
            "outlier-percent",
            "Mutually exclusive outcomes as a percentage of each sample.",
            "vm.pl.outlier_summary(adata, percent=True, combined_only=True, show=False)",
        ),
    ],
    "qc_summary": [
        (
            "qc-summary-violin",
            "Distributions and combined outcomes in one figure.",
            'vm.pl.qc_summary(adata, kind="violin", show=False)',
        ),
        (
            "qc-summary-raincloud",
            "The same review with raincloud panels.",
            'vm.pl.qc_summary(adata, kind="raincloud", show=False)',
        ),
    ],
}


def example_data():
    import anndata as ad
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(7)
    parts = []
    for sample, (n, depth) in {"S1": (600, 8.0), "S2": (500, 8.8), "S3": (450, 7.4)}.items():
        counts = rng.lognormal(depth, 0.35, n)
        genes = counts**0.62 * rng.lognormal(0, 0.12, n)
        mito = rng.beta(2, 38, n) * 100
        bad = rng.choice(n, n // 25, replace=False)
        mito[bad] = rng.uniform(18, 40, bad.size)
        counts[bad[: bad.size // 2]] *= 0.08
        genes[bad[: bad.size // 2]] *= 0.25
        parts.append(
            pd.DataFrame(
                {
                    "total_counts": counts,
                    "n_genes_by_counts": genes,
                    "pct_counts_mt": mito,
                    "sample_id": sample,
                }
            )
        )
    obs = pd.concat(parts, ignore_index=True)
    obs.index = [f"cell{i:04d}" for i in range(len(obs))]
    adata = ad.AnnData(np.zeros((len(obs), 1)), obs=obs)
    adata.obs["sample_id"] = adata.obs["sample_id"].astype("category")
    return adata


def main() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    import verymadpy as vm

    matplotlib.rcParams["svg.hashsalt"] = "veryMADpy"
    adata = example_data()
    vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
    OUT.mkdir(parents=True, exist_ok=True)
    for cases in CASES.values():
        for stem, _, snippet in cases:
            exec(snippet, {"vm": vm, "adata": adata, "plt": plt})  # noqa: S102 - our own CASES literals
            plt.gcf().savefig(OUT / f"{stem}.svg", metadata={"Date": None}, bbox_inches="tight")
            plt.close("all")
            print("wrote", OUT / f"{stem}.svg")


if __name__ == "__main__":
    main()
