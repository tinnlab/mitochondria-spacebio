# =============================================================================
# camera (and fry) results on the pseudobulk fits, shaped like read_fgsea() for
# the panel functions. Source after scripts/figures/fig_helpers.R and scripts/figures/bm_data.R.
#   pathway    paper pathway name where config `pathways` maps one to the set, else the set
#   set        the clean GMT set
#   module     the set's module (GMT description field)
#   NES        camera z: signed z of camera's two-sided p (sign = Direction)
#   sig        camera FDR < bone_marrow fdr
#   fry_sig    fry FDR < bone_marrow fdr (flight_young / flight_old only; FALSE elsewhere)
#   unresolved set listed in gene_sets.unresolved
# Contrasts: Young = flight_young, Old = flight_old, All ages = flight_mean.
# =============================================================================

source("scripts/analysis/lib_pathways.R")
PB_RUN <- "work/results/pseudobulk/real"
UNRES  <- unlist(CFG$gene_sets$unresolved)
PB_TEST_LABEL <- c(flight_mean = "All ages", flight_young = "Young", flight_old = "Old")

read_camera <- function(run = PB_RUN) {
  gmt <- strsplit(readLines(CFG$pseudobulk$runs$real$gene_sets), "\t")
  module <- setNames(sapply(gmt, `[`, 2), sapply(gmt, `[`, 1))
  key <- c("cell_type", "model", "test", "pathway")
  fry <- read_csv(file.path(run, "fry.csv"), show_col_types = FALSE) |>
    filter(!is.na(pval)) |> transmute(cell_type, model, test, pathway, fry_padj = padj, fry_direction = direction)
  fg <- read_csv(file.path(run, "camera.csv"), show_col_types = FALSE) |>
    filter(grepl("^age_x_flight_", model), test %in% names(PB_TEST_LABEL), !is.na(pval)) |>
    left_join(fry, by = key) |>
    mutate(
      set        = pathway,
      unresolved = pathway %in% names(UNRES),
      tissue     = factor(sub("age_x_flight_", "", model), TISSUES),
      module     = module[pathway],
      pathway    = paper_label(CFG, pathway),
      contrast   = factor(PB_TEST_LABEL[test], CONTRAST_LABEL),
      celltype   = factor(cell_type, jf()$celltype_order),
      NES        = ifelse(direction == "Up", 1, -1) * qnorm(pval / 2, lower.tail = FALSE),
      sig        = padj < CFG$bone_marrow$fdr,
      fry_sig    = !is.na(fry_padj) & fry_padj < CFG$bone_marrow$fdr)
  stopifnot(!anyNA(fg$tissue), !anyNA(fg$module), !anyNA(fg$celltype), !anyNA(fg$NES),
            all(!is.na(fg$fry_padj[fg$test != "flight_mean"])))
  fg
}
