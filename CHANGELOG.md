# Changelog

## [Unreleased]

### Changed

- Removed the live R dependency from tests and validation scripts. Numerical
  parity with the R veryMAD reference is checked against frozen fixtures
  (`tests/data/golden_parity.json`). The recorded R scuttle comparison in the
  PBMC report is kept as a frozen historical result.

## [0.1.0] - 2026-11-30

### Added

- Preferred `import verymadpy as vm` namespace with `vm.pp` and `vm.pl`; the
  legacy `verymad` import remains supported.
- AnnData and pandas DataFrame inputs, batch-aware fitting, named QC runs, and
  configurable per-metric tails, transforms, and MAD distances.
- `vm.pp.filter()`, tidy threshold and flag summaries, and H5AD-compatible
  fit provenance.
- Optional violin, raincloud, outlier summary, and composed QC plots. Plotting
  remains an optional dependency extra.
- A default Scanpy-compatible QC policy using four scaled MADs: both tails for
  `log1p(total_counts)` and `log1p(n_genes_by_counts)`, and the upper tail for
  `pct_counts_mt`.
- Reproducible four-donor 10x GEM-X PBMC validation assets, an executable
  vignette, and runtime and memory benchmarks.
- Python 3.13 CI coverage, a software citation file, and a focused roadmap.
- Published the 0.1.0 distribution to PyPI in addition to the GitHub release.

### Changed

- The default `n_mads` argument is now `None`, selecting four MADs for the
  built-in policy and retaining three MADs for explicitly selected metrics.
  An explicit global or per-metric value still overrides the default.
- QC plot legends use Matplotlib's native upper-right outside-axes placement.

### Validation and limitations

- The 10x PBMC report includes an R `scuttle::isOutlier()` numerical
  comparison. Its cached parity counts used the earlier three-scaled-MAD,
  lower-tail count/gene policy; they do not validate the current four-MAD,
  two-sided defaults. See the [validation report](docs/validation/pbmc-gem-x.md).
- Vendor cell-type labels were available for only one donor and are not
  ground-truth cell-quality labels.
- In-place DataFrame filtering uses pandas' private `_update_inplace()` hook
  to preserve duplicate indices. Use `copy=True` for a portable DataFrame
  workflow if that hook is unavailable.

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
[0.1.0]: https://github.com/Thokas99/veryMADpy/releases/tag/v0.1.0
