# Roadmap

## Implemented for the next release

- Scanpy-style preprocessing namespace and legacy imports
- Pooled and independent per-sample MAD fits
- Per-metric tails, transforms, cutoffs, and MAD conventions
- AnnData and DataFrame flags, fit provenance, and summaries
- Regression coverage for Scanpy interoperability and H5AD serialization
- Synthetic fit, filter, and rendering measurements up to one million cells ([benchmarks](benchmarks/README.md))
- Default Scanpy QC policy and explicit filtering from saved flags
- Optional threshold violins, rainclouds, combined outcome plots, and QC panels
- Four-donor [PBMC validation](docs/validation/pbmc-gem-x.md) and local [release checks](docs/validation/release-readiness.md)

## Potential follow-ups

- Replicate the four-donor PBMC results on other tissues and technologies
- Separate fitting and application for reference thresholds
- Explicit sharing of threshold estimates across small batches
- Multivariate or multimodal QC if motivated by real workflows
