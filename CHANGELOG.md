# Changelog

## [Unreleased]

### Changed

- **Documentation moved from mdBook to [Zensical](https://zensical.org/).**
  Configuration is `zensical.toml` (navigation, theme, palettes); the Markdown
  sources in `docs/src` are unchanged apart from the overview page, which is now
  `index.md` and carries a version line that `generate_api.py` keeps current.
  The default Zensical theme replaces the custom mdBook theme, with built-in
  search, light and dark palettes and an accessible teal accent in
  `docs/src/stylesheets/extra.css`. Page URLs are now directory-style
  (`/guide/diagnostics/` instead of `/guide/diagnostics.html`).
- `generate_api.py` writes the API navigation into `zensical.toml`, and
  `check_docs.py` verifies that every page is in it. The docs workflow builds
  with `zensical build --clean` and no longer needs a Rust toolchain.
- New hex logo (`icon/veryMADpy-hex.svg`): the documentation header logo and favicon, a
  floating mark on the home page that centres on narrow screens, and the README header.
- The methodology formulas now render (MathJax, loaded from unpkg.com). Wide API
  tables keep parameter names whole and scroll on narrow screens, plots are dimmed
  slightly in dark mode, and prose wraps with fewer one-word last lines.

## [0.2.0] - 2026-12-15

This release simplifies the internals, makes the test suite independent of R,
and extends the documentation. The public API, numerical results and rendered
plots are unchanged: outputs were compared bit-for-bit (flags, thresholds,
summaries, `mad_scale`) and pixel-for-pixel (all four plot functions) against
0.1.0 on the four-donor PBMC data (22,203 cells) and on seeded synthetic data.

### Added

- **Plot galleries.** Every plotting reference page (`qc_summary`, `violin`,
  `raincloud`, `outlier_summary`) now has a Gallery with a caption, the exact
  call and the rendered figure for each case: default view, fitting units,
  single metric, percent view and combined outcomes. The Visualization tutorial
  shows one figure per function. Figures are generated from seeded data by
  `docs/scripts/plot_examples.py`, and `generate_api.py --check` keeps the
  galleries current.
- **Agent skill.** `skills/verymadpy` teaches coding agents to use veryMADpy
  correctly: setup, the three-call workflow, every public signature, custom
  policies, and the choices that change results (pooled vs sample-wise fitting,
  scaled vs raw MAD, undefined cells and `na_policy`). Install with
  `npx skills add Thokas99/veryMADpy --skill verymadpy`. Four runnable eval
  cases live in `skills/verymadpy/evals/`.
- **Frozen numerical parity tests** (`tests/test_golden_parity.py`, 28 cases,
  `rtol=1e-12`): 20 cases from the R veryMAD reference
  (`Thokas99/veryMAD` @ `4fdc084`, v0.7.0) plus seeded regression values from
  0.1.0. The provenance is stored in `tests/data/golden_parity.json`.
- Package classifiers, keywords and `date-released` in `CITATION.cff`.
- Repository health files: `CONTRIBUTING.md`, `SECURITY.md`, issue forms, a pull
  request template and Dependabot for GitHub Actions and pip.

### Changed

- **Internals consolidated** with no public change: the private modules
  `_groups`, `_run`, `_utils`, `pp/_filter`, `pp/_mad_outliers`, `pp/_scale` and
  `pp/_summary` are now `_fit`, `_results`, `_scale` and `_shared`, with the
  plotting code flattened. Source shrinks from 1,738 to 1,320 lines.
  `verymad.pp._mad_outliers` remains as a thin private view for the original
  private-helper tests.
- **Faster fitting.** Median best-of-five fit time on the PBMC data drops from
  132 ms to 48 ms pooled and from 57 ms to 50 ms per donor, and on 200,000
  synthetic cells from 37 ms to 15 ms. Peak Python allocation is unchanged;
  `mad_scale` timing is unchanged within noise.
- **R is no longer needed for anything.** Removed the live R parity test and
  `validation/scuttle.R`, and the scuttle step of `validation/compare_pbmc.py`.
  Numerical parity with R is checked against the frozen fixtures above. The
  recorded scuttle 1.22.0 comparison in the PBMC validation report is kept as a
  historical result and documented as such.
- **Documentation theme** restyled on mdBook's variables: grotesk headings, a
  serif body, mono code and figures, square ruled tables, one teal accent that
  matches the plots, and a shared palette across all five mdBook themes. Text
  contrast is at least 4.9:1 on every theme. Prose now uses mdBook's default
  measure, and the introduction's duplicate card block was removed.
- Documentation and validation scripts use the current Scanpy API
  (`calculate_qc_metrics(..., inplace=True)`) in place of the removed
  `out=False`, and the README and docs no longer carry version-specific caveats.
- `.gitignore` expanded for caches, environments and local tool state.
- The roadmap reflects the current state (PyPI is published; Pages is deployed).

### Fixed

- Ruff lint and format findings on the rewritten sources and scripts.

### Removed

- Live R dependency in tests and validation tooling (see above). The frozen
  R-reference fixtures and their provenance are retained.
- Four redundant `tests/test_nanolize_recovered_*.py` files: all 14 tests were
  syntax-tree-identical to tests that remain. The suite is 67 tests.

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

[Unreleased]: https://github.com/Thokas99/veryMADpy/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/Thokas99/veryMADpy/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/Thokas99/veryMADpy/releases/tag/v0.1.0
