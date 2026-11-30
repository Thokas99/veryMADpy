# Installation

veryMADpy requires Python 3.10 or later. Add the core package to a uv project:

```bash
uv add veryMADpy
```

Install plotting dependencies only when using `verymadpy.pl`:

```bash
uv add "veryMADpy[plot]"
```

Scanpy is optional. If you need `scanpy.pp.calculate_qc_metrics()`, install it with `uv add scanpy` or `python -m pip install scanpy`.

With pip, install veryMADpy using `python -m pip install veryMADpy`. Add the optional plotting dependencies with `python -m pip install "veryMADpy[plot]"`.

For development from a local checkout, see [Contributing](development/contributing.md). For Scanpy versions before the `out=False` convention, pass `inplace=True` to `calculate_qc_metrics()`; veryMADpy itself accepts the generated `.obs` metrics independently of Scanpy.
