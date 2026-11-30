# Methodology

## Median absolute deviation

For finite observations \(x_1, \ldots, x_n\), the raw median absolute deviation is `median(abs(x_i - median(x)))`.

With `mad_scale="scaled"`, veryMADpy multiplies raw MAD by 1.4826, the normal-consistency factor. With `mad_scale="raw"`, it uses the unscaled MAD. Thresholds are the fitted median plus or minus `n_mads` times the selected MAD on the transformed scale. The factor and both MAD values are saved with the fit.

The default Scanpy policy uses four scaled MADs in both tails of `log1p(total_counts)` and `log1p(n_genes_by_counts)`, and in the upper tail of `pct_counts_mt`. Explicitly supplied metrics default to three MADs and two-sided flags unless their tail or `n_mads` is configured. `metrics=None` selects the opinionated default policy; it is not a universal biological cutoff.

For comparison, three scaled MADs are approximately 4.4478 raw MADs; five raw MADs are approximately 3.3725 scaled MADs. The Single-cell Best Practices example uses raw MADs, so its cutoff values should not be compared to scaled-MAD settings without accounting for this conversion.

## Tail directions and fitting groups

`tail="lower"` flags values below the lower threshold, `"upper"` flags values above the upper threshold, and `"both"` flags either tail. Transforms are applied before fitting and flagging. Supported transforms are `none`, `log1p`, and `log10`; thresholds are also stored in original units.

With `batch_key=None`, one pooled fit is used. Otherwise each observed batch receives its own median, MAD, and thresholds. Empty categorical levels are skipped. No pooled fallback is performed. Unequal sample sizes do not weight one batch's fit toward another.

## Missing and degenerate data

- Missing metric values remain undefined. Infinite metric values are rejected with an error.
- Missing batch labels remain undefined; they are not pooled together or assigned pooled thresholds.
- Groups with fewer than `min_n` finite values (five by default) have undefined flags and an `insufficient_n` status.
- All-missing groups have undefined flags and an `all_missing` status.
- A zero MAD has undefined flags by default (`zero_mad="na"`). `zero_mad="zero"` uses the median as the active threshold; `"error"` raises an exception.
- Combined flags use nullable Boolean OR semantics: any metric flagged `True` makes the combined result `True`; otherwise an undefined metric leaves the combined result undefined.

Filtering raises when any combined flag is undefined unless the caller explicitly chooses `na_policy="keep"` or `"drop"`. Undefined is not the same as passing QC.

## Interpretation and limits

veryMADpy labels statistical outliers in supplied QC metrics. It does not determine whether a cell is biologically invalid. Rare cell types, activated cells, and other real populations can lie in a distribution tail. Review per-metric flags, fitted thresholds, sample distributions, and available annotations before filtering. The flag thresholds are a review aid, not a substitute for dataset-specific judgement.

The general use of robust distribution-based QC thresholds is established practice, including OSCA and the Single-cell Best Practices workflow. veryMADpy implements a transparent configurable variant; it does not claim a new statistical method. See [methodological references](references.md).
