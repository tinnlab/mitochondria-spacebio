# =============================================================================
# Bone marrow fGSEA + UMAP inputs, shared by every bone marrow figure script.
# Source after scripts/figures/fig_helpers.R.
# =============================================================================

MODULES <- c("OXPHOS", "Metabolism", "Immune")
CONTRAST_LABEL <- c("Flight vs Ground" = "All ages",
                    "Young age: Flight vs Ground" = "Young",
                    "Old age: Flight vs Ground" = "Old")
TISSUES <- c(femur = "Femur", humerus = "Humerus")

# Display fixes only. The source table is not edited; see the README.
# Necroptosis/Pyroptosis: the RDS sets carry the source's swapped labels, relabelled
# here as in the corrected GMT (config gene_sets.rds_relabel, decided 2026-12-04).
# Complex I-IV: shown as Complex I-V, as renamed in the corrected GMT (Afshin, 2026-12-04).
PATHWAY_DISPLAY <- c("Gluconeogenesi" = "Gluconeogenesis", unlist(CFG$gene_sets$rds_relabel))

read_fgsea <- function() {
  bind_rows(lapply(names(TISSUES), function(t)
    read_csv(CFG$bone_marrow$fgsea[[t]], show_col_types = FALSE) |>
      mutate(tissue = TISSUES[[t]]))) |>
    mutate(
      pathway  = recode(pathway, !!!PATHWAY_DISPLAY),
      module   = factor(info, MODULES),
      contrast = factor(CONTRAST_LABEL[timepoint], CONTRAST_LABEL),
      celltype = factor(celltype, jf()$celltype_order),
      tissue   = factor(tissue, TISSUES),
      sig      = !is.na(padj) & padj < CFG$bone_marrow$fdr,
      dir      = ifelse(NES < 0, "down", "up"))
}

read_umap <- function() {
  bind_rows(lapply(names(TISSUES), function(t)
    read_csv(CFG$bone_marrow$umap[[t]], show_col_types = FALSE))) |>
    mutate(tissue   = factor(TISSUES[tissue], TISSUES),
           celltype = factor(celltype, jf()$celltype_order))
}

# Short cell-type labels from journal_fig.json. Two-line form for header caps,
# one_line = TRUE everywhere else. A soft hyphen (U+00AD) before a break is a
# wrapping hyphen: shown as "-" when wrapped, dropped on one line.
ct_label <- function(x, one_line = FALSE) {
  lab <- unname(unlist(jf()$celltype_label)[as.character(x)])
  if (one_line) gsub("\n", " ", gsub("-\n", "-", gsub("\u00ad\n", "", lab)))
  else gsub("\u00ad", "-", lab)
}

# Facets of the main figure, in config bone_marrow.facets order ("Femur, Young", ...),
# and the panel spacing that puts a wider gap between the femur and humerus pairs.
FACETS <- vapply(CFG$bone_marrow$facets$order, function(f) paste(f[[1]], f[[2]], sep = ", "), "")
facet_key <- function(bone, age) factor(paste(bone, age, sep = ", "), FACETS)
facet_spacing <- function() {
  g <- CFG$bone_marrow$facets$gap_mm
  bones <- vapply(CFG$bone_marrow$facets$order, `[[`, "", 1)
  unit(ifelse(bones[-1] == bones[-length(bones)], g$within, g$between), "mm")
}

# Row labels for panels B and C: the highlighted cell types (config bone_marrow.highlight)
# bold in their panel A colour, as ggtext markdown; every other label plain black.
# Use with theme(axis.text.y = ggtext::element_markdown()).
ct_markdown <- function(labels) {
  hi <- setNames(unlist(PAL$celltype)[CFG$bone_marrow$highlight],
                 ct_label(CFG$bone_marrow$highlight, one_line = TRUE))
  ifelse(labels %in% names(hi), sprintf("<b style='color:%s'>%s</b>", hi[labels], labels), labels)
}
