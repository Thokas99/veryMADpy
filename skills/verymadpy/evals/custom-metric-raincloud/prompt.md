---
tags: [verymadpy]
max_turns: 25
timeout_seconds: 600
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

from qc_metrics.csv (2 samples in sample_id) i want MAD outlier flags per sample (3 MADs, log1p on the two count metrics) on four metrics: total_counts and n_genes_by_counts (low is bad), pct_counts_mt and pct_counts_ribo (high is bad). ribo is a percentage column that is not part of the usual defaults. then save a raincloud plot of the metrics with the thresholds as raincloud.png and write summary.md with how many cells are flagged for ribo and how many in total.

Input files: qc_metrics.csv
