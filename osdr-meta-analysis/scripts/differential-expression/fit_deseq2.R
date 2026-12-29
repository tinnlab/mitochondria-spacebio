# Differential expression of one count table with DESeq2, following the GeneLab RNA-seq pipeline.
#
# Usage: Rscript fit_deseq2.R <input folder> <output csv>
#
# Input folder:
#   values.tsv       gene identifier, then one column of counts per sample
#   samples.tsv      sample, group, and optionally covariates (every further column)
#   comparisons.tsv  group_a, group_b: the pairs to report (A against B)
#   lengths.tsv      optional: effective gene length per sample (RSEM effective_length)
#   annotation.tsv   optional: gene identifier, then annotation columns
#
# Model: counts are rounded to integers. With lengths.tsv the lengths enter as the avgTxLength
# assay (zero lengths set to 1), so DESeq2 uses gene- and sample-specific normalisation factors, as
# after tximport of RSEM results; without it, median-of-ratios size factors. Genes with a total
# count of 10 or less over the modelled samples are removed. Design: ~ covariates + group (numeric
# covariates are centred and scaled, others are factors). Each comparison is
# results(contrast = c("group", A, B)): Wald test, default Cook's distance cutoff and independent
# filtering, Benjamini-Hochberg adjustment. Means and standard deviations are those of the
# DESeq2-normalised counts.
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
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
counts <- as_matrix(values, samples$sample)
if (any(counts < 0, na.rm = TRUE)) stop("negative counts")
counts[is.na(counts)] <- 0
counts <- round(counts)
storage.mode(counts) <- "integer"

group <- as.character(samples$group)
levels <- sort(unique(group))
pairs <- read_comparisons(folder, levels)
design_table <- data.frame(group = factor(group, levels = levels), row.names = samples$sample)
covariates <- setdiff(names(samples), c("sample", "group"))
for (covariate in covariates) {
  v <- samples[[covariate]]
  design_table[[covariate]] <- if (is.numeric(v)) as.numeric(scale(v)) else factor(as.character(v))
}
design <- as.formula(paste("~", paste(c(covariates, "group"), collapse = " + ")))
model <- model.matrix(design, design_table)
if (qr(model)$rank < ncol(model)) stop("design is not of full rank: ", deparse(design))

dds <- DESeqDataSetFromMatrix(countData = counts, colData = design_table, design = design)
if (has_input(folder, "lengths.tsv")) {
  lengths <- as_matrix(read_input(folder, "lengths.tsv"), samples$sample)[rownames(counts), , drop = FALSE]
  if (anyNA(lengths)) stop("missing gene lengths")
  lengths[lengths == 0] <- 1
  assays(dds, withDimnames = FALSE)[["avgTxLength"]] <- lengths
}
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds, quiet = TRUE)

results_list <- list()
for (i in seq_len(nrow(pairs))) {
  r <- results(dds, contrast = c("group", pairs$a[i], pairs$b[i]))
  results_list[[pairs$label[i]]] <- data.frame(Log2fc = r$log2FoldChange, Stat = r$stat, P = r$pvalue, Adj = r$padj)
}
normalised <- counts(dds, normalized = TRUE)
rows <- write_table(folder, output, id_column, rownames(dds), results_list, "Stat_", normalised,
                    lapply(setNames(levels, levels), function(g) which(group == g)))
message(output, ": ", nrow(dds), " genes modelled, ", ncol(dds), " samples, ", nrow(pairs), " comparisons, ",
        rows, " rows; design ", deparse(design))
