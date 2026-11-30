# QC benchmark

Each row reports the median of three fresh Linux processes. The workload
uses AnnData with no expression matrix, three synthetic QC metrics, and
a deterministic seed. Balanced sampling uses equal probabilities.
Unequal sampling uses probabilities proportional to batch rank.
Counts and detected genes have batch-dependent locations. Both are
log-transformed before fitting. The original implementation is commit
`612ce3e`. Both versions ran with Python 3.13.17, NumPy 2.5.4,
pandas 3.1.1, and AnnData 0.13.4.

| Cells | Fit | Flagging (ms) | Summary (ms) | Peak RSS (MiB) |
|---:|---|---:|---:|---:|
| 10,000 | Original pooled | 3.8 | 0.4 | 114.1 |
| 10,000 | Current pooled | 2.5 | 1.4 | 114.3 |
| 10,000 | 10 balanced batches | 5.4 | 3.6 | 115.1 |
| 10,000 | 50 balanced batches | 14.6 | 10.9 | 114.9 |
| 10,000 | 50 unequal batches | 14.6 | 10.8 | 115.3 |
| 100,000 | Original pooled | 24.5 | 0.8 | 130.6 |
| 100,000 | Current pooled | 15.3 | 2.1 | 128.4 |
| 100,000 | 10 balanced batches | 24.4 | 9.0 | 130.6 |
| 100,000 | 50 balanced batches | 37.8 | 19.1 | 130.5 |
| 100,000 | 50 unequal batches | 35.8 | 16.4 | 130.5 |
| 1,000,000 | Original pooled | 227.0 | 3.2 | 268.3 |
| 1,000,000 | Current pooled | 144.0 | 4.4 | 260.1 |
| 1,000,000 | 10 balanced batches | 258.0 | 99.5 | 261.4 |
| 1,000,000 | 50 balanced batches | 329.1 | 141.5 | 261.2 |
| 1,000,000 | 50 unequal batches | 317.8 | 137.1 | 261.4 |

Peak RSS includes imports, input construction, flagging, and summary
generation. Pre-fit peak RSS at one million cells ranged from 253.3 to
260.1 MiB. Summary timings use the default per-metric report.
The balanced cases compare batch counts at equal sampling probabilities.
The two 50-batch cases vary the size distribution at a fixed batch count.
These measurements describe synthetic workloads on one machine.

Run each case in a separate process. Use the same interpreter and select the
original source tree with `PYTHONPATH=/path/to/original/src` for pooled
baseline measurements.

```bash
PYTHONPATH=src python benchmarks/benchmark_qc.py 1000000 0
PYTHONPATH=src python benchmarks/benchmark_qc.py 1000000 10
PYTHONPATH=src python benchmarks/benchmark_qc.py 1000000 50
PYTHONPATH=src python benchmarks/benchmark_qc.py 1000000 50 --unequal
```

## Filtering and plotting

These medians use three fresh processes per case. The synthetic AnnData
contains 1,000 variables with one stored nonzero per row in a CSR matrix,
three QC metrics, and uniformly sampled batch labels. The default QC fit
runs before timing. Filtering uses the default copy behavior. Plot timings
include figure construction and an Agg canvas draw after importing the
optional dependencies. Peak RSS includes input construction and shared
library imports. BLAS used one thread.

| Cells | Batches | Filter (ms / MiB) | Violin (ms / MiB) | Outlier summary (ms / MiB) |
|---:|---:|---:|---:|---:|
| 10,000 | 4 | 3 / 116.4 | 160 / 202.9 | 69 / 197.5 |
| 100,000 | 10 | 14 / 140.0 | 262 / 218.8 | 132 / 210.8 |
| 100,000 | 30 | 16 / 140.1 | 685 / 242.9 | 327 / 222.4 |
| 1,000,000 | 10 | 177 / 357.9 | 276 / 349.0 | 310 / 340.0 |

At one million cells, pre-operation peak RSS was 270.4 MiB for filtering,
309.5 MiB for the violin, and 309.4 MiB for the summary. Filtering materializes
retained expression rows, so a denser matrix or additional layers will use
more memory. The violin samples at most 2,000 values per metric and group
for rendering. More groups increase the number of densities and panels'
artists even with sampling. The outlier plot summarizes all current flags.

```bash
OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONPATH=src python benchmarks/benchmark_workflow.py 1000000 10 filter
OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONPATH=src python benchmarks/benchmark_workflow.py 1000000 10 violin
OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONPATH=src python benchmarks/benchmark_workflow.py 1000000 10 summary
```

## Plotting and export

The PBMC case uses cached observations and the stored QC fit for 22,203
cells across four donors. The synthetic case uses 100,000 observations,
three metrics and ten batches. Each row reports the median of three
fresh Agg processes with one BLAS thread. Time includes plotting and
canvas drawing. Peak RSS includes input, plotting imports, canvas
drawing, and export. File sizes are for default export settings at
180 dpi. The gallery uses its own SVG text settings.

| Cells | Plot | Draw (ms) | Peak RSS (MiB) | SVG (KiB) | PDF (KiB) |
|---:|---|---:|---:|---:|---:|
| 22,203 | Violin | 219.7 | 230.7 | 125 | 36 |
| 22,203 | Raincloud | 212.1 | 296.5 | 220 | 93 |
| 22,203 | Violin panel | 230.7 | 231.4 | 147 | 42 |
| 22,203 | Raincloud panel | 288.7 | 361.3 | 261 | 110 |
| 100,000 | Violin | 277.9 | 224.8 | 239 | 69 |
| 100,000 | Raincloud | 414.7 | 399.9 | 389 | 162 |
| 100,000 | Violin panel | 348.6 | 229.7 | 267 | 75 |
| 100,000 | Raincloud panel | 468.2 | 559.5 | 440 | 183 |

Raincloud density and boxplots use all finite values, so the point cap
bounds only the jitter layer. Rasterized dots increase canvas and export
memory. The violin is the lighter option at the larger tested size.

```bash
OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg python -m benchmarks.benchmark_plots raincloud-panel
OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg python -m benchmarks.benchmark_plots raincloud-panel --cells 100000
```
