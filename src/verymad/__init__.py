from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("veryMADpy")
except PackageNotFoundError:
    __version__ = "0+unknown"

from . import pp

__all__ = ["__version__", "pp"]
