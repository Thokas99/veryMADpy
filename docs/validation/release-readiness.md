# veryMADpy 0.1.0 release-readiness report

## Checks

The final Python 3.10–3.13 matrix passed locally against the current source
checkout, with development, Scanpy, and plotting dependencies installed.
Tests ran with the Agg backend. The Scanpy integration test uses the current
`out=False` convention.

| Python | pandas | Scanpy | AnnData | Tests |
|---|---|---|---|---:|
| 3.10.22 | 2.3.3 | 1.11.5 | 0.11.4 | 40 passed |
| 3.11.18 | 2.3.3 | 1.11.5 | 0.12.19 | 40 passed |
| 3.12.15 | 3.1.1 | 1.12.6 | 0.13.4 | 40 passed |
| 3.13.17 | 3.1.1 | 1.13.0 | 0.13.4 | 40 passed |

- `ruff check .`, `ruff format --check .`, and `git diff --check` passed.
- `uv build` produced the 0.1.0 wheel and source distribution. The wheel
  passed the full 40-test suite with extras. A separate clean source-distribution
  install ran default flagging and filtering with neither Scanpy nor
  Matplotlib installed. The lazy plotting import remains optional.
- Wheel contents include the plotting namespace and MIT license. The source
  archive also includes the changelog and software citation metadata. Both
  exclude the cached matrices and validation intermediates.
- The actual PBMC workflow and executable vignette completed on Scanpy
  1.13.0 using `out=False`. [Real-data validation](pbmc-gem-x.md)
- The seven plotting tests also passed on Matplotlib 3.6.3 with Seaborn
  0.13.2, pandas 2.3.3, and NumPy 1.26.4.
- Core preprocessing remains independent of Matplotlib and Seaborn.
  The `plot` extra installs both, and the headless plotting tests
  exercise figure composition and SVG, PDF, and PNG output.

## Plotting audit

The raincloud uses the public Matplotlib violin, boxplot, clip-path and
scatter APIs. This keeps the existing Seaborn and Matplotlib dependency
floor, avoids another optional dependency, and gives the same stored
threshold overlays as the existing violin. PtitPrince and the published
raincloud tutorial informed the composition. [PtitPrince](https://github.com/pog87/PtitPrince) · [Raincloud tutorial](https://python-graph-gallery.com/raincloud-plot-with-matplotlib-and-ptitprince/)

All QC legends use native `Axes.legend()` placement at the upper right outside
the axes. Tests verify this placement for the individual plots and composed
panels; external Matplotlib compositions should be saved with
`bbox_inches="tight"` to include outside legends.

The PBMC gallery uses cached observation data and fitted metadata.
The consolidated panels and tables were checked against the stored
combined outcomes. Unit tests cover headless drawing and exports,
transformed thresholds, sampled point reproducibility, missing or
constant values, named runs, and plotting after filtering. [PBMC gallery](pbmc-gem-x.md#user-facing-qc-figure-gallery) · [Plot benchmarks](../../benchmarks/README.md#plotting-and-export)

## Compatibility change

In-place DataFrame filtering now builds the positional subset first
and replaces the frame internals in one step. The original index is
preserved, including duplicate labels. This removes the deprecated
pandas `drop(inplace=True)` call and avoids temporarily changing the
caller's index. The implementation relies on pandas' private
`_update_inplace()` method. It passed with pandas 2.3.3 and 3.1.1.
Use the default `copy=True` for a portable DataFrame workflow.
The private hook is retained to preserve the existing in-place contract.
If the hook is unavailable, the call raises before changing the input and
directs users to `copy=True`. AnnData in-place behavior is unchanged.
Upstream AnnData `Pandas4Warning`s remain visible under pandas 3.1; they
originate in AnnData's compatibility handling for pandas options. The package
does not emit the removed `DataFrame.drop(inplace=True)` deprecation.

The audit found no need to add or change QC methods. The package build
excludes the downloaded matrices and large intermediates. Validation
applies to the four supplied Cell Ranger–filtered matrices. Vendor
labels are available for only one donor and cannot establish
cell-quality ground truth. This report covers local verification.
The PBMC numerical comparison predates the revised default, which adds
upper-tail count and detected-gene flags and sets the mitochondrial limit to
four scaled MADs. Its parity and real-data flag counts apply to the previous
three-scaled-MAD settings; the current defaults have not been re-evaluated in
the method comparison.

## Documentation process

The structured, evidence-labeled review used for this release follows the
workflow described by Kassis et al. (2026), *Scientific Agent Skills: A
Library of Procedural Knowledge for Research Agents*,
[doi:10.48550/arXiv.2609.00065](https://doi.org/10.48550/arXiv.2609.00065).
This reference describes the review process; it is not evidence for MAD
thresholds or biological QC recommendations.
