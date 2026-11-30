# veryMADpy

veryMADpy fits median absolute deviation (MAD) thresholds to cell-level quality-control metrics. It works with AnnData and pandas DataFrames and fits into Scanpy workflows: calculate QC metrics with Scanpy or another tool, flag candidate outliers with veryMADpy, review the results, then decide whether to filter.

Flagging reads observation columns and records flags and fitted thresholds. It does not recalculate QC metrics, change expression matrices, or remove observations. Filtering is a separate operation.

The default Scanpy policy uses four scaled MADs in both tails of log-transformed total counts and detected genes, and four scaled MADs in the upper tail of mitochondrial percentage. This is a convenient starting policy, not a universal biological rule. Sample-aware fits, custom metrics and thresholds, summaries, and optional diagnostic plots are also available.

Start with the [quick start](quickstart.md), or choose a [user guide](guide/quality-control.md). The [API reference](api.md) documents all public functions. For the statistical conventions and the limits of the four-donor PBMC comparison, see [methodology](methodology.md) and [validation](validation.md).

veryMADpy uses AnnData and Scanpy conventions where useful. It is not an official scverse package and does not claim scverse endorsement or ecosystem membership. See [scverse compatibility](compatibility.md) for the current status.
