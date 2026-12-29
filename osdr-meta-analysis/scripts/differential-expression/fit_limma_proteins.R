# Differential abundance of one table of log2 protein abundances with limma.
#
# Usage: Rscript fit_limma_proteins.R <input folder> <output csv>
#
# Input folder:
#   values.tsv       protein identifier, then one column of log2 abundance per sample (missing = NA)
#   samples.tsv      sample, group, and plex when the samples are in several TMT plexes
#   comparisons.tsv  group_a, group_b: the pairs to report (A against B)
#   annotation.tsv   optional: protein identifier, then annotation columns
#
# The values are median-centred per sample by prepare_model_inputs.py. Proteins with fewer than two
# finite values are removed. Model ~ group (~ group + plex when samples.tsv has a plex column) with
# group B as the reference, fitted on the available values of each protein; moderated t statistics from eBayes(trend = TRUE, robust = TRUE);
# Benjamini-Hochberg adjustment within each comparison. A protein without a value in group A or in
# group B has no statistic for that comparison.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})
source(file.path({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); dirname(sub("^--file=", "", a[1])) },
                 "table_layout.R"))

args <- commandArgs(trailingOnly = TRUE)
folder <- args[1]
output <- args[2]

samples <- as.data.frame(read_input(folder, "samples.tsv"))
samples$sample <- as.character(samples$sample)
values <- read_input(folder, "values.tsv")
id_column <- names(values)[1]
x <- as_matrix(values, samples$sample)
x <- x[rowSums(is.finite(x)) >= 2, , drop = FALSE]


group <- as.character(samples$group)
levels <- sort(unique(group))
pairs <- read_comparisons(folder, levels)
plex <- if ("plex" %in% names(samples) && length(unique(samples$plex)) > 1) factor(as.character(samples$plex)) else NULL
observed <- sapply(levels, function(g) rowSums(is.finite(x[, group == g, drop = FALSE])))
results_list <- list()
for (b in unique(pairs$b)) {
  f <- relevel(factor(group, levels = levels), ref = b)
  design <- if (is.null(plex)) model.matrix(~ f) else model.matrix(~ f + plex)
  if (qr(design)$rank < ncol(design)) stop("the design is not of full rank")
  fit <- eBayes(lmFit(x, design), trend = TRUE, robust = TRUE)
  for (i in which(pairs$b == b)) {
    coefficient <- paste0("f", pairs$a[i])
    result <- data.frame(Log2fc = fit$coefficients[, coefficient], Stat = fit$t[, coefficient],
                         P = fit$p.value[, coefficient])
    result[observed[, pairs$a[i]] == 0 | observed[, b] == 0, ] <- NA
    result$Adj <- p.adjust(result$P, "BH")
    results_list[[pairs$label[i]]] <- result
  }
}
results_list <- results_list[pairs$label]
rows <- write_table(folder, output, id_column, rownames(x), results_list, "T.stat_", x,
                    lapply(setNames(levels, levels), function(g) which(group == g)))
message(output, ": ", nrow(x), " proteins modelled, ", ncol(x), " samples, ",
        nrow(pairs), " comparisons, ", rows, " rows")
