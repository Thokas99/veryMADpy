<h1>veryMADpy</h1>

**MAD-based quality control for Python and AnnData.**

[![Tests](https://github.com/Thokas99/veryMADpy/actions/workflows/tests.yml/badge.svg)](https://github.com/Thokas99/veryMADpy/actions/workflows/tests.yml)
[![Release](https://img.shields.io/github/v/release/Thokas99/veryMADpy)](https://github.com/Thokas99/veryMADpy/releases)
![Python](https://img.shields.io/badge/python-3.10+-blue)
[![License](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

veryMADpy provides median absolute deviation (MAD) based quality control, outlier detection and robust scaling for single-cell and other omics data.

## Installation

```bash
pip install git+https://github.com/Thokas99/veryMADpy.git@v0.1.0
```

With optional plotting support:

```bash
pip install "veryMADpy[plot] @ git+https://github.com/Thokas99/veryMADpy.git@v0.1.0"
```

## Quick start

Using an AnnData object with raw counts, mitochondrial gene annotations and sample identifiers:

```python
import scanpy as sc
import verymadpy as vm

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], out=False)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
adata_filtered = vm.pp.filter(adata)
```

Inspect flagged cells before filtering:

```python
vm.pp.summarize_mad(adata)
vm.pl.qc_summary(adata, kind="raincloud")
```

Flagging and filtering are separate operations. Undefined classifications require an explicit filtering decision.

## Documentation

The documentation covers installation, custom QC policies, sample-aware filtering, visualization, statistical methodology and the complete API.

See the [PBMC tutorial](docs/pbmc-vignette.md) and [validation report](docs/validation/pbmc-gem-x.md) for practical examples.

## References

The methodology is inspired by established MAD-based quality control approaches:

- Lun et al. (2016). [A step-by-step workflow for low-level analysis of single-cell RNA-seq data with Bioconductor](https://doi.org/10.12688/f1000research.9501.2).
- Heumos et al. (2023). [Best practices for single-cell analysis across modalities](https://doi.org/10.1038/s41576-023-00586-w).

To cite veryMADpy itself, see [CITATION.cff](CITATION.cff).

## License

[MIT](LICENSE).
