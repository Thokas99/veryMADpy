import subprocess
import sys
from pathlib import Path


def test_generated_api_reference_is_current() -> None:
    script = Path(__file__).parents[1] / "docs" / "scripts" / "generate_api.py"
    subprocess.run([sys.executable, str(script), "--check"], check=True)
