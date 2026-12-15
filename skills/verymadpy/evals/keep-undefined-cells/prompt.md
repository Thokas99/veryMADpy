---
tags: [verymadpy]
max_turns: 25
timeout_seconds: 600
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

qc_metrics.csv has per-cell QC for one sample. 25 cells have no pct_counts_mt because it wasn't computed for them. i only want to remove cells that are actually outliers, so a cell shouldn't be thrown away just because its mito value is missing. write retained.csv and a summary.md saying how many cells were removed, how many retained and how many had an undefined status.

Input files: qc_metrics.csv
