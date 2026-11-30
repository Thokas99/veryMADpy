# Roadmap

## Implemented in 0.1.0

- Scanpy-style `vm.pp` and optional `vm.pl` namespaces, with legacy imports preserved.
- Pooled and independent per-sample MAD thresholds; configurable metrics, tails, transforms, and raw or scaled MAD.
- AnnData and pandas DataFrame flagging, summaries, explicit filtering, and saved fit provenance.
- Optional violin, raincloud, outlier summary, and QC composition plots.
- Four-donor 10x GEM-X PBMC validation, a reproducible workflow, and synthetic performance measurements.
- Python 3.10–3.13 CI and the mdBook documentation source with a GitHub Pages deployment workflow. The repository's Pages source setting still needs to be enabled.

## Possible extensions

- Installable PyPI or conda-forge distribution.
- Additional real-data validation across tissues and technologies.
- Reference thresholds or shared estimates for small batches.
- Multivariate or multimodal QC if supported by user needs.
