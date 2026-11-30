# Installation

## Install veryMADpy

veryMADpy 0.1.0 is released on GitHub and is not currently published to PyPI or conda-forge. Install the tagged release with pip:

```bash
python -m pip install "git+https://github.com/Thokas99/veryMADpy.git@v0.1.0"
```

The package requires Python 3.10 or later. AnnData, NumPy, and pandas are core dependencies. Scanpy is optional; install it separately to calculate QC metrics:

```bash
python -m pip install scanpy
```

Plotting is optional. From a cloned checkout, install the `plot` extra:

```bash
git clone --branch v0.1.0 --depth 1 https://github.com/Thokas99/veryMADpy.git
cd veryMADpy
python -m pip install ".[plot]"
```

To build the documentation locally, install [mdBook](https://rust-lang.github.io/mdBook/guide/installation.html) version 0.5.4 and run:

```bash
mdbook build docs
```

The generated site is written to `docs/book/` and is not committed.
