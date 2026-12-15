# veryMADpy

{{#include _version.md}}

MAD-based quality control for cell-level metrics in AnnData and pandas workflows.

veryMADpy fits transparent, pooled or sample-wise thresholds to existing QC metrics. It annotates potential outliers for review and leaves filtering decisions to you. It does not recalculate QC metrics or access expression matrices during fitting and plotting.

## Start with three calls

Given an AnnData object with raw counts in `X`, a Boolean mitochondrial annotation in `var["mt"]`, and `sample_id` in `.obs`:

```python
import scanpy as sc
import verymadpy as vm

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
adata_filtered = vm.pp.filter(adata)
```

The first call calculates standard Scanpy QC columns. The second stores flags and fitted thresholds; the third returns a filtered AnnData copy. Review the optional summary before filtering when the data or policy warrants it.

![QC metric distributions and fitted thresholds for four GEM-X PBMC donors.](assets/pbmc-qc-violin.svg)

*An example of sample-wise fits on the four-donor PBMC validation data. Thresholds shown are from the stored fit.*

<div class="docs-cards" aria-label="Documentation sections">
  <a class="docs-card" href="installation.html"><strong>Installation</strong><span>Install veryMADpy and optional plotting dependencies.</span></a>
  <a class="docs-card" href="quickstart.html"><strong>Tutorials</strong><span>Run QC, fit sample-wise thresholds, and review diagnostic plots.</span></a>
  <a class="docs-card" href="api.html"><strong>API reference</strong><span>Browse preprocessing and plotting functions.</span></a>
  <a class="docs-card" href="methodology.html"><strong>Methodology</strong><span>Review MAD conventions, policies, and limitations.</span></a>
</div>

## Project links

[GitHub repository](https://github.com/Thokas99/veryMADpy) · [Releases](https://github.com/Thokas99/veryMADpy/releases) · [Cite veryMADpy](https://github.com/Thokas99/veryMADpy/blob/main/CITATION.cff)

veryMADpy uses AnnData directly and follows Scanpy-style preprocessing and plotting namespaces. This describes interoperability; it is not a claim of official scverse ecosystem membership or endorsement.
