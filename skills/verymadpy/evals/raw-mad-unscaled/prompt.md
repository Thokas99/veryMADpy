---
tags: [verymadpy]
max_turns: 25
timeout_seconds: 600
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

qc_metrics.csv is one sample (S1). i need to reproduce a published pipeline: flag cells beyond 3 MADs from the median, where MAD is the plain median absolute deviation without the 1.4826 consistency constant (like scipy's median_abs_deviation with default scale). use log1p on total_counts and n_genes_by_counts (both tails) and the upper tail of pct_counts_mt. write summary.md with the number of cells flagged.

Input files: qc_metrics.csv
