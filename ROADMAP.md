# Roadmap

## Implemented in 0.2.0

- Plot galleries on every plotting reference page and in the Visualization tutorial, generated from seeded example data.
- Executable numerical parity against frozen R veryMAD reference values, without R at test time.
- A ready-made agent skill (`skills/verymadpy`) installable with `npx skills add`.
- Simplified internals with identical public API and numerical results.

## Implemented in 0.1.0

- Scanpy-style `vm.pp` and optional `vm.pl` namespaces, with legacy imports preserved.
- Pooled and independent per-sample MAD thresholds; configurable metrics, tails, transforms, and raw or scaled MAD.
- AnnData and pandas DataFrame flagging, summaries, explicit filtering, and saved fit provenance.
- Optional violin, raincloud, outlier summary, and QC composition plots.
- Four-donor 10x GEM-X PBMC validation, a reproducible workflow, and synthetic performance measurements.
- Python 3.10–3.13 CI and the Zensical documentation source, deployed to GitHub Pages.

## Possible extensions

- A conda-forge distribution (PyPI is published).
- Additional real-data validation across tissues and technologies.
- Reference thresholds or shared estimates for small batches.
- Multivariate or multimodal QC if supported by user needs.
