# Changelog

## [0.1.0] (unreleased)

- Add the preferred `verymadpy.pp` namespace with legacy imports preserved.
- Add batch-aware fits, per-metric configuration, and explicit MAD conventions.
- Record versioned provenance and provide per-batch and combined summaries.
- Add default Scanpy QC metrics and filtering with explicit undefined-value policies.
- Flag low and high count, detected-gene, and mitochondrial outliers at four
  scaled MADs by default.
- Add optional violin and outlier summary plots.
- Add rainclouds and compact QC panels using stored thresholds and flags.
- Add Python 3.13 CI coverage and software citation metadata.
- Validate the original lower-tail count/gene default on four 10x GEM-X PBMC
  donors against matched R scuttle settings.
- Remove the pandas in-place drop deprecation from DataFrame filtering.

## [0.0.1] - 2026-08-24

Initial release of the Python/scverse-native sibling of [veryMAD](https://github.com/Thokas99/veryMAD).

### Added

- `vm.pp.flag_mad_outliers()` for explicit observation-level MAD QC.
- AnnData and pandas DataFrame support.
- Explicit `lower`, `upper`, and `both` tails.
- `none`, `log1p`, and `log10` transformations.
- Nullable three-state outlier flags.
- Threshold and calculation metadata in `adata.uns["verymad"]`.
- `vm.pp.mad_scale()` for NumPy and pandas inputs.
- Scanpy integration testing and `.h5ad` serialization testing.
- Live R/Python parity testing against veryMAD when R is available.
- GitHub Actions CI across supported Python versions.

[0.0.1]: https://github.com/Thokas99/veryMADpy/releases/tag/v0.0.1
