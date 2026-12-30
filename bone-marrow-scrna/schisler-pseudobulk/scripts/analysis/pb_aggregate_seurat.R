# =============================================================================
# Pseudobulk from a Seurat object: sum raw counts per animal x bone x cell type.
#
#   Rscript scripts/analysis/pb_aggregate_seurat.R <object.rds> <out_counts.csv.gz> <out_samples.csv> \
#           assay=RNA  animal_id=<col> bone=<col> condition=<col> age=<col> cell_type=<col> \
#           [const:bone=Femur ...]
#
# Each std=col argument maps a standard metadata name to the object's column.
# const:std=value sets a standard column that the object does not carry (for a
# one-bone object, const:bone=Femur). Output layout:
#   counts:  gene, then one column per sample (sample = animal_id|bone|cell_type)
#   samples: sample, animal_id, bone, condition, age, cell_type, n_cells
# Raw integer counts are required; the script stops on non-integer values.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
a <- commandArgs(trailingOnly = TRUE)
f_in <- a[1]; f_counts <- a[2]; f_samples <- a[3]
kv <- a[-(1:3)]
opt <- setNames(sub("^[^=]+=", "", kv), sub("=.*$", "", kv))
STD <- c("animal_id", "bone", "condition", "age", "cell_type")

obj <- readRDS(f_in)
assay <- if ("assay" %in% names(opt)) opt[["assay"]] else DefaultAssay(obj)
x <- tryCatch(LayerData(obj, assay = assay, layer = "counts"),
              error = function(e) GetAssayData(obj, assay = assay, slot = "counts"))
x <- as(x, "CsparseMatrix")
if (any(x@x != round(x@x))) stop("counts layer is not integer: point at raw counts")
md <- obj[[]]

meta <- data.frame(row.names = colnames(x))
for (s in STD) {
  ck <- paste0("const:", s)
  if (ck %in% names(opt)) meta[[s]] <- opt[[ck]]
  else {
    col <- if (s %in% names(opt)) opt[[s]] else s
    if (!col %in% names(md)) stop("metadata column '", col, "' (for ", s, ") not in object; ",
                                  "columns are: ", paste(names(md), collapse = ", "))
    meta[[s]] <- as.character(md[colnames(x), col])
  }
}
if (anyNA(meta)) stop("NA in mapped metadata: ", paste(STD[colSums(is.na(meta)) > 0], collapse = ", "))

sample <- paste(meta$animal_id, meta$bone, meta$cell_type, sep = "|")
f <- factor(sample)
agg <- x %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                          dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
samples <- unique(data.frame(sample, meta, stringsAsFactors = FALSE))
# a sample must map to exactly one condition and age (an animal is one condition, one age)
if (anyDuplicated(samples$sample)) stop("an animal maps to more than one condition or age")
samples <- samples[match(levels(f), samples$sample), ]
samples$n_cells <- as.integer(table(f)[samples$sample])

out <- data.frame(gene = rownames(agg), as.matrix(agg), check.names = FALSE)
data.table::fwrite(out, f_counts)
write.csv(samples, f_samples, row.names = FALSE)
message(basename(f_in), ": ", ncol(x), " cells -> ", ncol(agg), " pseudobulk samples")
