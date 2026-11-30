# Summaries and plots

## Tabular summary

`vm.pp.summarize_mad()` returns a tidy pandas DataFrame. For each fitted metric and batch it reports the fitted median, raw and scaled MAD, MAD convention, thresholds, fit-time counts, current observation counts, flags, undefined classifications, flag rate, and diagnostic status. Add `include_combined=True` for unique combined counts and the number of observations flagged by multiple metrics.

The columns ending in `_fit` describe the observations used to fit thresholds. `n_obs`, `flagged`, and `undefined` describe the object passed to the current summary, including after filtering. `fraction_flagged` and `flagged_pct` use classified observations as the denominator. Metric-level rows can overlap because one observation may be flagged on several metrics.

```python
summary = vm.pp.summarize_mad(adata, include_combined=True)
summary.to_csv("qc_summary.csv", index=False)
summary.to_excel("qc_summary.xlsx", index=False)  # Needs openpyxl or xlsxwriter.
summary.to_markdown(index=False)  # Needs tabulate.
```

## Diagnostic plots

```python
vm.pl.violin(adata)
vm.pl.raincloud(adata)
vm.pl.outlier_summary(adata, percent=True)
vm.pl.qc_summary(adata, kind="raincloud", save="qc-review.svg", show=False)
```

`violin()` and `raincloud()` infer metrics and, when available, grouping from the fitted run. Threshold overlays come from the stored fit; plotting does not refit thresholds. By default, the violin samples up to 2,000 values per metric and group. The raincloud uses every valid value for its density and boxplot and samples only its jittered points (up to 1,000 per metric and group). The fixed random seeds affect display sampling only.

Raincloud layers use public Matplotlib APIs; PtitPrince is not a dependency. All plotting dependencies remain optional.

`outlier_summary(percent=True)` uses all current observations in each group as the percentage denominator, including undefined outcomes. Metric rows may overlap. `combined_only=True` instead plots mutually exclusive retained, flagged, and undefined groups. `qc_summary()` composes one distribution panel per metric with the combined outcomes panel; the default three-metric policy uses a 2×2 layout.

All plot functions accept `show` and `save`; violin, raincloud, and outlier summary also accept Matplotlib axes for external composition. `show=False` returns handles. SVG, PDF, and PNG export are supported. For externally composed figures with legends outside the axes, save with `bbox_inches="tight"`. Plotting requires `python -m pip install ".[plot]"` from a checkout.
