# Contributing

Contributions should preserve the package's focused scope: MAD-based QC over existing observation-level metrics.

```bash
python -m pip install -e ".[dev,test-scanpy,plot]"
pytest -q
ruff check .
ruff format --check .
python docs/scripts/generate_api.py --check
python docs/scripts/check_docs.py
```

Numerical changes need evidence: the frozen R-reference and seeded regression fixtures in `tests/data/golden_parity.json` must still pass at their existing tolerances. The full guide, including documentation and release notes, is in the
[development docs](https://thokas99.github.io/veryMADpy/development/contributing.html).
