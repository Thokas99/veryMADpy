# veryMADpy

MAD-based quality control for AnnData and pandas, designed to fit naturally into Scanpy workflows.

<p>
  <a href="https://github.com/Thokas99/veryMADpy/actions/workflows/tests.yml"><img src="https://github.com/Thokas99/veryMADpy/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
  <a href="https://github.com/Thokas99/veryMADpy/releases/latest"><img src="https://img.shields.io/github/v/release/Thokas99/veryMADpy?display_name=tag&sort=semver" alt="Latest GitHub release"></a>
  <a href="https://www.python.org/"><img src="https://img.shields.io/badge/python-%3E%3D3.10-blue.svg" alt="Python 3.10 or later"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="MIT license"></a>
</p>

## Overview

veryMADpy fits transparent median absolute deviation (MAD) thresholds to observation-level QC metrics. It flags potential outliers without removing cells, so you can review results before filtering. It reads metrics from `adata.obs`, writes flags there, and stores fit provenance in `adata.uns["verymad"]`. Scanpy is optional; veryMADpy does not calculate QC metrics or change expression values when flagging.

The default policy uses four scaled MADs in both tails of `log1p(total_counts)` and `log1p(n_genes_by_counts)`, and the upper tail of `pct_counts_mt`. Batch-aware fits, custom metrics and thresholds, tidy summaries, explicit filtering, and optional diagnostic plots are supported.

## Installation

Install the [0.1.0 GitHub release](https://github.com/Thokas99/veryMADpy/releases/tag/v0.1.0):

```bash
python -m pip install "git+https://github.com/Thokas99/veryMADpy.git@v0.1.0"
```

Scanpy is optional; install it separately to calculate QC metrics. Plotting is optional; install the release with its `plot` extra using:

```bash
python -m pip install "veryMADpy[plot] @ git+https://github.com/Thokas99/veryMADpy.git@v0.1.0"
```

veryMADpy is not currently on PyPI. See the [installation guide](https://thokas99.github.io/veryMADpy/installation.html) for source installation and local documentation builds.

## Quick start

Start with an `AnnData` containing count data in `X`, a Boolean `adata.var["mt"]` annotation, and `sample_id` in `adata.obs`:

```python
import scanpy as sc
import verymadpy as vm

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
adata_filtered = vm.pp.filter(adata)
```

For Scanpy versions before 1.13, use `inplace=True` instead of `out=False`. Filtering returns a new object by default; undefined QC flags raise until you choose an explicit policy such as `na_policy="keep"` or `"drop"`.

## Documentation

The mdBook source in `docs/` provides the [user guide, API reference, methodology, and PBMC validation](https://thokas99.github.io/veryMADpy/). The site is intended for this URL; the repository's GitHub Pages source setting still needs to be enabled. The repository also contains the [changelog](CHANGELOG.md) and [roadmap](ROADMAP.md).

## Methodological inspiration

The QC workflow is informed by published single-cell quality-control practice. These works motivate the methods; they did not introduce, evaluate, or endorse veryMADpy. Cite the software itself using [CITATION.cff](CITATION.cff).

- Lun, A. T. L., McCarthy, D. J., & Marioni, J. C. (2016). A step-by-step workflow for low-level analysis of single-cell RNA-seq data with Bioconductor. *F1000Research*, 5, 2122. [doi:10.12688/f1000research.9501.2](https://doi.org/10.12688/f1000research.9501.2).
- Heumos, L., et al. (2023). Best practices for single-cell analysis across modalities. *Nature Reviews Genetics*, 24, 550–572. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w).
- [Single-cell Best Practices: Quality control](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/).

## License

MIT. See [LICENSE](LICENSE).
