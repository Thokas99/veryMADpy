---
tags: [verymadpy]
max_turns: 25
timeout_seconds: 600
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

i have qc_metrics.csv from a 10x run (barcodes in the first column, 3 samples in the sample_id column, they have very different sequencing depth). flag the low quality cells with MAD-based thresholds fitted separately per sample. write flagged.csv (every cell with its flags), thresholds.csv (one row per sample and metric) and summary.md with how many cells were flagged in each sample and in total.

Input files: qc_metrics.csv
