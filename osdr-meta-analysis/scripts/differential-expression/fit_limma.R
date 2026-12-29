# Differential expression of one table of intensities or abundances with limma.
#
# Usage: Rscript fit_limma.R <input folder> <output csv> [log2]
#
# Input folder:
#   values.tsv       feature identifier, then one column per sample
#   samples.tsv      sample, group
#   comparisons.tsv  group_a, group_b: the pairs to report (A against B)
#   annotation.tsv   optional: feature identifier, then annotation columns
#
# Model: values are used as given (they are already on the log2 scale), or, with the third argument
# "log2", as log2(value + offset), where the offset is 1 - minimum when the table holds values of
# zero or less and 0 otherwise. Features with fewer than two finite values are removed. One model
# with a mean per group (~ 0 + group), contrasts for the requested pairs, moderated t statistics
# from eBayes(trend = TRUE, robust = TRUE), Benjamini-Hochberg adjustment within each comparison.
# Means and standard deviations are those of the modelled values.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})
source(file.path({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); dirname(sub("^--file=", "", a[1])) },
                 "table_layout.R"))

args <- commandArgs(trailingOnly = TRUE)
folder <- args[1]
output <- args[2]
transform <- if (length(args) > 2) args[3] else "none"

samples <- as.data.frame(read_input(folder, "samples.tsv"))
samples$sample <- as.character(samples$sample)
values <- read_input(folder, "values.tsv")
id_column <- names(values)[1]
x <- as_matrix(values, samples$sample)
offset <- NA
if (transform == "log2") {
  lowest <- min(x, na.rm = TRUE)
  offset <- if (lowest <= 0) 1 - lowest else 0
  x <- log2(x + offset)
} else if (transform != "none") stop("unknown transformation: ", transform)
x <- x[rowSums(is.finite(x)) >= 2, , drop = FALSE]

group <- as.character(samples$group)
levels <- sort(unique(group))
pairs <- read_comparisons(folder, levels)
design <- model.matrix(~ 0 + factor(group, levels = levels))
colnames(design) <- paste0("G", seq_along(levels))
contrasts <- matrix(0, nrow = length(levels), ncol = nrow(pairs), dimnames = list(colnames(design), pairs$label))
for (i in seq_len(nrow(pairs))) {
  contrasts[match(pairs$a[i], levels), i] <- 1
  contrasts[match(pairs$b[i], levels), i] <- -1
}
fit <- eBayes(contrasts.fit(lmFit(x, design), contrasts), trend = TRUE, robust = TRUE)

results_list <- list()
for (i in seq_len(nrow(pairs))) {
  p <- fit$p.value[, i]
  results_list[[pairs$label[i]]] <- data.frame(Log2fc = fit$coefficients[, i], Stat = fit$t[, i], P = p,
                                               Adj = p.adjust(p, "BH"))
}
rows <- write_table(folder, output, id_column, rownames(x), results_list, "T.stat_", x,
                    lapply(setNames(levels, levels), function(g) which(group == g)))
message(output, ": ", nrow(x), " features modelled, ", ncol(x), " samples, ", nrow(pairs), " comparisons, ",
        rows, " rows", if (!is.na(offset)) paste0("; log2(value + ", signif(offset, 6), ")") else "")
