import runpy
import subprocess
import sys
from pathlib import Path

from anndata import AnnData
from pandas import DataFrame


def test_generated_type_names_use_public_dependency_paths() -> None:
    script = Path(__file__).parents[1] / "docs" / "scripts" / "generate_api.py"
    type_name = runpy.run_path(str(script))["_type_name"]
    assert type_name(AnnData | DataFrame | None) == "anndata.AnnData | pandas.DataFrame | None"


def test_generated_api_reference_is_current() -> None:
    script = Path(__file__).parents[1] / "docs" / "scripts" / "generate_api.py"
    subprocess.run([sys.executable, str(script), "--check"], check=True)
