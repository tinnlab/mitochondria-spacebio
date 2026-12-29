# Shared by the model scripts: reading a model-input folder and writing the result in the column
# layout of GeneLab differential expression tables.

read_input <- function(folder, file) {
  data.table::fread(file.path(folder, file), sep = "\t", header = TRUE, check.names = FALSE,
                    na.strings = c("", "NA", "NaN", "null", "NULL"), quote = "", strip.white = FALSE)
}

has_input <- function(folder, file) file.exists(file.path(folder, file))

# Numeric matrix (features x samples) from a table whose first column is the feature identifier.
as_matrix <- function(tab, samples) {
  ids <- as.character(tab[[1]])
  if (anyDuplicated(ids)) stop("repeated feature identifiers")
  missing <- setdiff(samples, names(tab))
  if (length(missing)) stop("samples missing from the table: ", paste(missing, collapse = ", "))
  x <- as.matrix(tab[, samples, with = FALSE])
  storage.mode(x) <- "double"
  rownames(x) <- ids
  x
}

# Ordered pairs (group A, group B) to report.
read_comparisons <- function(folder, groups) {
  cmp <- read_input(folder, "comparisons.tsv")
  pairs <- data.frame(a = as.character(cmp$group_a), b = as.character(cmp$group_b), stringsAsFactors = FALSE)
  unknown <- setdiff(c(pairs$a, pairs$b), groups)
  if (length(unknown)) stop("groups not in samples.tsv: ", paste(unknown, collapse = "; "))
  pairs$label <- sprintf("(%s)v(%s)", pairs$a, pairs$b)
  pairs
}

# Writes the table.
#   results    named list, one element per comparison label "(A)v(B)": data frame with the columns
#              Log2fc, Stat, P, Adj and one row per feature
#   statistic  "Stat_" (DESeq2 Wald statistic) or "T.stat_" (limma moderated t)
#   values     matrix the means and standard deviations are taken from (rows = features)
#   groups     named list of column indices of `values`
# Annotation (annotation.tsv, first column = feature identifier) is joined on the identifier. When
# it holds several rows for one feature, the output has one row per annotation row, in the order of
# the annotation, as in GeneLab microarray tables.
write_table <- function(folder, output, id_column, features, results, statistic, values, groups) {
  tab <- data.table::data.table(feature = features)
  for (label in names(results)) {
    r <- results[[label]]
    tab[[paste0("Log2fc_", label)]] <- r$Log2fc
    tab[[paste0(statistic, label)]] <- r$Stat
    tab[[paste0("P.value_", label)]] <- r$P
    tab[[paste0("Adj.p.value_", label)]] <- r$Adj
  }
  tab[["All.mean"]] <- rowMeans(values, na.rm = TRUE)
  tab[["All.stdev"]] <- apply(values, 1, sd, na.rm = TRUE)
  for (g in names(groups)) {
    sub <- values[, groups[[g]], drop = FALSE]
    tab[[sprintf("Group.Mean_(%s)", g)]] <- rowMeans(sub, na.rm = TRUE)
    tab[[sprintf("Group.Stdev_(%s)", g)]] <- apply(sub, 1, sd, na.rm = TRUE)
  }
  if (has_input(folder, "annotation.tsv")) {
    ann <- read_input(folder, "annotation.tsv")
    data.table::setnames(ann, 1, "feature")
    ann$feature <- as.character(ann$feature)
    if (anyDuplicated(ann$feature)) {
      tab <- merge(ann, tab, by = "feature", sort = FALSE)
    } else {
      tab <- cbind(tab[, "feature"], ann[match(features, ann$feature), -1], tab[, -1])
    }
  }
  data.table::setnames(tab, "feature", id_column)
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(tab, output, quote = TRUE, na = "NA")
  nrow(tab)
}

