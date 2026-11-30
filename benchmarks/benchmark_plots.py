"""Measure one plot per process, including rendering, exports and peak RSS."""

import argparse
import resource
import tempfile
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn  # noqa: F401

import verymadpy as vm
from validation.plot_pbmc import cached_qc


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["violin", "raincloud", "violin-panel", "raincloud-panel"])
    parser.add_argument("--cells", type=int, default=0, help="0 uses cached PBMC data")
    args = parser.parse_args()
    if args.cells:
        rng = np.random.default_rng(42)
        n = args.cells
        obs = pd.DataFrame(
            {
                "total_counts": rng.lognormal(7, 0.75, n),
                "n_genes_by_counts": rng.lognormal(5, 0.5, n),
                "pct_counts_mt": rng.beta(2, 20, n) * 100,
                "sample_id": pd.Categorical.from_codes(
                    rng.integers(0, 10, n), list(map(str, range(10)))
                ),
            }
        )
        data = vm.pp.flag_mad_outliers(obs, batch_key="sample_id")
    else:
        data = cached_qc()
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = time.perf_counter()
    kind = args.kind.removesuffix("-panel")
    if args.kind.endswith("-panel"):
        fig, _ = vm.pl.qc_summary(data, kind=kind, show=False)
    else:
        axes = getattr(vm.pl, kind)(data, show=False)
        fig = axes[0].figure
    fig.canvas.draw()
    render_ms = (time.perf_counter() - start) * 1_000
    with tempfile.TemporaryDirectory() as directory:
        sizes = []
        for suffix in ("svg", "pdf"):
            path = Path(directory) / f"qc.{suffix}"
            fig.savefig(path, bbox_inches="tight", dpi=180)
            sizes.append(path.stat().st_size)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(
        len(data),
        args.kind,
        f"{render_ms:.1f}",
        f"{before / 1024:.1f}",
        f"{peak / 1024:.1f}",
        *sizes,
    )
    plt.close(fig)


if __name__ == "__main__":
    main()
