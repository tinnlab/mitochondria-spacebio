# Per-cell UMAP and cell type for the bone marrow figure, from JangKeun's
# cells.tsv.gz (the stored Seurat embedding, one per bone; not a joint embedding).
# Writes the columns the figure reads: tissue, panel, umap_1, umap_2, celltype, plus
# dataset, cell_barcode and animal_id.
# Usage: Rscript scripts/analysis/bm_umap.R <cells.tsv.gz> <tissue> <out.csv>
suppressMessages(library(dplyr))
a <- commandArgs(TRUE)
d <- readr::read_tsv(a[1], show_col_types = FALSE)
stopifnot(!anyDuplicated(paste(d$dataset, d$cell_barcode)), !anyNA(d$UMAP_1), !anyNA(d$UMAP_2))
out <- d |> transmute(
  tissue = a[2],
  panel = paste0(c("Space Flight" = "Flight", "Ground Control" = "Ground")[condition], ", ",
                 c(young = "Young", old = "Old")[age_group]),
  umap_1 = UMAP_1, umap_2 = UMAP_2, celltype = gsub("[ -]", "_", predicted.id),
  dataset, cell_barcode, animal_id)
stopifnot(!anyNA(out$panel))
readr::write_csv(out, a[3])
cat(a[2], nrow(out), "cells\n")
