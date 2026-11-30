# Installation

veryMADpy requires Python 3.10 or later. Install the core package from PyPI:

```bash
python -m pip install veryMADpy
```

Scanpy is optional. Install it separately if you want to calculate QC metrics with `scanpy.pp.calculate_qc_metrics()`:

```bash
python -m pip install scanpy
```

Install plotting dependencies only when using `verymadpy.pl`:

```bash
python -m pip install "veryMADpy[plot]"
```

For development from a local checkout, see [Contributing](development/contributing.md). For Scanpy versions before the `out=False` convention, pass `inplace=True` to `calculate_qc_metrics()`; veryMADpy itself accepts the generated `.obs` metrics independently of Scanpy.
