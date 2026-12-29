# Differential expression for two-colour arrays hybridised with the two groups of a comparison on
# the same array (direct design with dye swaps), with limma.
#
# Usage: Rscript fit_limma_two_colour.R <input folder> <output csv> [largest absolute log ratio]
#
# Input folder:
#   values.tsv       probe identifier, then one column per array: log2 ratio Cy5 / Cy3 as published
#   samples.tsv      sample (array), group, reference_group, sign: +1 when the published ratio is
#                    group / reference_group, -1 when it is the inverse (dye swap)
#   comparisons.tsv  group_a, group_b: the pairs to report (A against B)
#   annotation.tsv   optional: probe identifier, then annotation columns
#
# Model, fitted separately on the arrays of each pair of groups: log ratio = dye + sign x effect,
# so that a probe-specific dye bias does not enter the effect. A probe is fitted when it has at
# least three finite arrays that include both dye orientations. Moderated t statistics from
# eBayes(trend = FALSE, robust = TRUE): the published tables give no intensities, so no intensity
# trend can be fitted. Benjamini-Hochberg adjustment within each comparison. With the third
# argument, spots with an absolute log ratio above that value are set to missing before the fit.
# Means and standard deviations are those of the log ratios oriented as group / reference_group.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})
source(file.path({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); dirname(sub("^--file=", "", a[1])) },
                 "table_layout.R"))

args <- commandArgs(trailingOnly = TRUE)
folder <- args[1]
output <- args[2]
largest <- if (length(args) > 2) as.numeric(args[3]) else NA

samples <- as.data.frame(read_input(folder, "samples.tsv"))
samples$sample <- as.character(samples$sample)
values <- read_input(folder, "values.tsv")
id_column <- names(values)[1]
x <- as_matrix(values, samples$sample)
if (!is.na(largest)) x[is.finite(x) & abs(x) > largest] <- NA
sign <- as.numeric(samples$sign)
pairs <- read_comparisons(folder, unique(c(samples$group, samples$reference_group)))

array_pair <- sprintf("(%s)v(%s)", samples$group, samples$reference_group)
fits <- list()
oriented <- list()
fitted_any <- rep(FALSE, nrow(x))
for (label in unique(array_pair)) {
  arrays <- which(array_pair == label)
  m <- x[, arrays, drop = FALSE]
  s <- sign[arrays]
  finite <- is.finite(m)
  ok <- rowSums(finite) >= 3 & rowSums(finite[, s > 0, drop = FALSE]) >= 1 & rowSums(finite[, s < 0, drop = FALSE]) >= 1
  fit <- eBayes(lmFit(m[ok, , drop = FALSE], cbind(dye = 1, effect = s)), trend = FALSE, robust = TRUE)
  result <- data.frame(Log2fc = rep(NA_real_, nrow(x)), Stat = NA_real_, P = NA_real_, Adj = NA_real_)
  result$Log2fc[ok] <- fit$coefficients[, "effect"]
  result$Stat[ok] <- fit$t[, "effect"]
  result$P[ok] <- fit$p.value[, "effect"]
  result$Adj[ok] <- p.adjust(result$P[ok], "BH")
  fits[[label]] <- result
  oriented[[label]] <- sweep(m, 2, s, "*")
  fitted_any <- fitted_any | ok
}

results_list <- list()
for (i in seq_len(nrow(pairs))) {
  inverse <- sprintf("(%s)v(%s)", pairs$b[i], pairs$a[i])
  if (pairs$label[i] %in% names(fits)) {
    result <- fits[[pairs$label[i]]]
  } else if (inverse %in% names(fits)) {
    result <- fits[[inverse]]
    result$Log2fc <- -result$Log2fc
    result$Stat <- -result$Stat
  } else stop("no arrays for ", pairs$label[i])
  results_list[[pairs$label[i]]] <- result[fitted_any, ]
}
all_oriented <- do.call(cbind, oriented)[fitted_any, , drop = FALSE]
columns <- split(seq_len(ncol(all_oriented)), rep(names(oriented), vapply(oriented, ncol, 1L)))[names(oriented)]
rows <- write_table(folder, output, id_column, rownames(x)[fitted_any], results_list, "T.stat_", all_oriented, columns)
message(output, ": ", sum(fitted_any), " probes fitted, ", ncol(x), " arrays, ", nrow(pairs), " comparisons, ", rows, " rows")
