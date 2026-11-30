"""Measure one QC case in a fresh Linux process. Select code with PYTHONPATH."""

import argparse
import resource
import time

import anndata as ad
import numpy as np
import pandas as pd

from verymad import pp


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=int)
    parser.add_argument("batches", type=int, help="0 for pooled fitting")
    parser.add_argument("--unequal", action="store_true")
    args = parser.parse_args()
    rng = np.random.default_rng(42)
    n_batches = args.batches or 10
    weights = np.arange(1, n_batches + 1) if args.unequal else np.ones(n_batches)
    codes = rng.choice(n_batches, args.cells, p=weights / weights.sum())
    obs = pd.DataFrame(
        {
            "counts": rng.lognormal(7 + 0.1 * (codes % 10), 0.6),
            "genes": rng.lognormal(5 + 0.1 * (codes % 10), 0.4),
            "mito": rng.beta(2, 20, args.cells),
            "sample": pd.Categorical.from_codes(codes, [str(i) for i in range(n_batches)]),
        },
        index=pd.RangeIndex(args.cells).astype(str),
    )
    data = ad.AnnData(None, obs=obs, shape=(args.cells, 0))
    metrics = {"counts": "lower", "genes": "lower", "mito": "upper"}
    options = {"batch_key": "sample"} if args.batches else {}
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = time.perf_counter()
    pp.flag_mad_outliers(
        data, metrics=metrics, transform={"counts": "log1p", "genes": "log1p"}, **options
    )
    fit_ms = (time.perf_counter() - start) * 1000
    fit_peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = time.perf_counter()
    summary = pp.summarize_mad(data)
    summary_ms = (time.perf_counter() - start) * 1000
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(
        f"{args.cells} {args.batches} {args.unequal} {fit_ms:.1f} {summary_ms:.1f} "
        f"{before / 1024:.1f} {fit_peak / 1024:.1f} {peak / 1024:.1f} {len(summary)}"
    )


if __name__ == "__main__":
    main()
