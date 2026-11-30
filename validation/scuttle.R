args <- commandArgs(trailingOnly = TRUE)
obs <- read.csv(args[[1]], check.names = FALSE)
options(digits = 17)
metrics <- c("total_counts", "n_genes_by_counts", "pct_counts_mt")
flags <- data.frame(cell_id = obs$cell_id)
rows <- list()
for (mode in c("pooled", "batch")) {
    batch <- if (mode == "batch") obs$sample_id else NULL
    for (metric in metrics) {
        counts <- metric != "pct_counts_mt"
        x <- if (counts) log1p(obs[[metric]]) else obs[[metric]]
        result <- scuttle::isOutlier(
            x, nmads = 3, type = if (counts) "lower" else "higher",
            batch = batch, share_missing = FALSE
        )
        flags[[paste(mode, metric, sep = "_")]] <- as.logical(result)
        threshold <- attr(result, "thresholds")
        if (is.null(dim(threshold))) {
            threshold <- matrix(threshold, ncol = 1, dimnames = list(names(threshold), "Pooled"))
        }
        rows[[length(rows) + 1]] <- data.frame(
            mode = mode, metric = metric, sample_id = colnames(threshold),
            cutoff = threshold[if (counts) 1 else 2, ]
        )
    }
}
write.csv(flags, args[[2]], row.names = FALSE)
write.csv(do.call(rbind, rows), args[[3]], row.names = FALSE)
cat(R.version.string, "| scuttle", as.character(packageVersion("scuttle")), "\n")
