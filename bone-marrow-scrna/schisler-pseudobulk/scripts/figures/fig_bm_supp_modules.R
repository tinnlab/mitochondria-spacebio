# =============================================================================
# Supplementary figure: Metabolism and Immune pathway x cell type matrices, drawn
# exactly as bone marrow figure panel D (OXPHOS): camera and fry on the
# animal-level pseudobulk fits (work/results/pseudobulk/real, clean GMT).
#   A  Metabolism
#   B  Innate immune (Innate Immune and mtDNA/dsRNA Innate Immune modules)
#   C  Adaptive immune (Adaptive Immune module and the combined
#      Innate/Adaptive/mtDNA/dsRNA Immune set), at reduced width with the legend beside it
# The immune sets are split over B and C because 19 columns in one row of four
# facets put their labels into each other at 174 mm.
# fill = camera z, black outline = fry FDR < 0.05, constant dot size; one row of
# facets in config bone_marrow.facets order (Femur Young, Femur Old, Humerus Young,
# Humerus Old); every cell type as a row, untested ones empty; Gran, Mono and Imm. B
# labels in their panel B colours. Columns are grouped by module in GMT order, each
# module's parent set first; labels are the config pathway labels, otherwise the set
# name without its module prefix. Sets with no camera test (too few genes in the
# objects) are not drawn.
# Until 2026-12-10 this figure showed JangKeun's cell-level fgsea (RDS gene sets, NES
# fill, -log10 FDR size, ages as rows); that comparison stays in fig_bm_supp_cell_fgsea.
#
# Run from this folder:  Rscript scripts/figures/fig_bm_supp_modules.R
# Writes work/figures/fig_bm_supp_modules.{svg,pdf,png}.
# =============================================================================

source("scripts/figures/fig_helpers.R")
source("scripts/figures/bm_data.R")
source("scripts/figures/bm_camera_data.R")
source("scripts/figures/fig_bm_age_matrix.R")

FDR <- CFG$bone_marrow$fdr
ty  <- jf()$type_pt
cam <- read_camera()

MODULES <- list(
  Metabolism = "Metabolism",
  Innate     = c("Innate Immune", "mtDNA/dsRNA Innate Immune"),
  Adaptive   = c("Adaptive Immune", "Innate / Adaptive / mtDNA/dsRNA Immune"))

# set order of the GMT the fits used
gmt_sets <- sapply(strsplit(readLines(CFG$pseudobulk$runs$real$gene_sets), "\t"), `[`, 1)

panel <- function(mods) {
  d <- cam |> filter(module %in% mods)
  sets <- d |> distinct(module, set, pathway) |>
    mutate(m = match(module, mods), g = match(set, gmt_sets),
           pre = paste0(module, ": "),
           label = ifelse(pathway == set & startsWith(set, pre), substring(set, nchar(pre) + 1), pathway)) |>
    arrange(m, g)
  stopifnot(!anyNA(sets$g), !anyDuplicated(sets$label))
  d <- d |> mutate(pathway = sets$label[match(set, sets$set)])
  age_matrix_panel(d, levels = sets$label, highlight = TRUE, all_rows = TRUE,
    value = list(name = "camera z", limits = c(-3, 3), breaks = c(-2, 0, 2), size = "constant",
                 rim = "fry_sig", rim_name = sprintf("fry FDR < %.2f", FDR)))
}

pa <- panel(MODULES$Metabolism)
pb <- panel(MODULES$Innate)
pc <- panel(MODULES$Adaptive)
bottom <- (pc | guide_area()) + plot_layout(widths = c(0.68, 0.32), guides = "collect")
fig <- wrap_plots(pa + theme(legend.position = "none"), pb + theme(legend.position = "none"), bottom,
                  ncol = 1, heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", ""))) &
  theme(plot.tag = element_text(size = ty$panel_label, face = "bold", family = FONT))
save_fig(fig, "fig_bm_supp_modules", height_mm = 240, fmt = c("svg", "pdf", "png"))

# panel data next to the figure: what is drawn, per facet
write_csv(bind_rows(A = pa$data, B = pb$data, C = pc$data, .id = "panel") |>
            transmute(panel, facet, cell_type = as.character(celltype), module, set, label = as.character(pathway),
                      camera_z = sprintf("%.5g", NES), camera_padj = sprintf("%.5g", padj),
                      fry_padj = sprintf("%.5g", fry_padj), fry_sig = rim),
          "work/results/pseudobulk/real/supp_modules_data.csv")
