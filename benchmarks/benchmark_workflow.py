"""Measure filtering and plot rendering in a fresh Linux process."""

import argparse
import os
import resource
import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

import verymadpy as vm


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=int)
    parser.add_argument("batches", type=int)
    parser.add_argument("operation", choices=["filter", "violin", "summary"])
    args = parser.parse_args()
    rng = np.random.default_rng(42)
    batch = rng.integers(args.batches, size=args.cells)
    obs = pd.DataFrame(
        {
            "total_counts": rng.lognormal(7 + 0.1 * (batch % 10), 0.7),
            "n_genes_by_counts": rng.lognormal(5 + 0.1 * (batch % 10), 0.4),
            "pct_counts_mt": rng.beta(2, 20, args.cells) * 100,
            "sample_id": pd.Categorical.from_codes(batch, list(map(str, range(args.batches)))),
        },
        index=pd.RangeIndex(args.cells).astype(str),
    )
    columns = 1_000
    row_indices = np.arange(args.cells, dtype=np.int32) + 1
    matrix = sparse.csr_matrix(
        (np.ones(args.cells, dtype=np.float32), batch.astype(np.int32), np.r_[0, row_indices]),
        shape=(args.cells, columns),
    )
    data = ad.AnnData(matrix, obs=obs)
    vm.pp.flag_mad_outliers(data, batch_key="sample_id")
    if args.operation != "filter":
        os.environ.setdefault("MPLBACKEND", "Agg")
        import seaborn  # noqa: F401

    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    started = time.perf_counter()
    if args.operation == "filter":
        vm.pp.filter(data)
    elif args.operation == "violin":
        axes = vm.pl.violin(data, show=False)
        axes[0].figure.canvas.draw()
    else:
        axis = vm.pl.outlier_summary(data, show=False)
        axis.figure.canvas.draw()
    seconds = time.perf_counter() - started
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(
        f"{args.cells} {args.batches} {args.operation} {seconds:.3f} {before / 1024:.1f} {peak / 1024:.1f}"
    )


if __name__ == "__main__":
    main()
