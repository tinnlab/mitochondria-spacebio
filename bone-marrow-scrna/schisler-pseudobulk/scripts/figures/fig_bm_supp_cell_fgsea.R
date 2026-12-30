# =============================================================================
# Supplementary: the original cell-level fgsea result (JangKeun's tables: SCT
# FindMarkers avg_log2FC ranking, cells as replicates), kept as the historical
# comparison for the main bone marrow figure, which now shows camera on the
# animal-level pseudobulk fits (decided 2026-12-03).
#   A  OXPHOS pathway x cell type matrix, young and old, by bone (cell-level NES)
#   B  femur vs humerus NES concordance, by age contrast
# Also writes one paired-bone lollipop per contrast (fig_bm_lollipop_{all,young,old}),
# the significant-test counts (results/bm_significant_counts.csv) and the
# concordance table (results/bm_femur_humerus_concordance.csv). These moved here
# unchanged from scripts/figures/fig_bone_marrow.R.
# The cell-level Necroptosis and Pyroptosis sets carry the source's swapped labels
# and are shown under the corrected names (scripts/figures/bm_data.R). Antioxidant Defenses in these
# tables is the copy of Nucleotide Synthesis (gene_sets.unresolved_rds), so panel B
# leaves it out (2026-12-10; previously drawn as open circles). The flagged CSV keeps
# rho with and without it.
#
# Run from this folder:  Rscript scripts/figures/fig_bm_supp_cell_fgsea.R
# =============================================================================

source("scripts/figures/fig_helpers.R")
source("scripts/figures/bm_data.R")
source("scripts/figures/fig_bm_age_matrix.R")
source("scripts/figures/fig_bm_concordance.R")

ty  <- jf()$type_pt
st  <- jf()$stroke_pt
FDR <- CFG$bone_marrow$fdr
CT_COL  <- unlist(PAL$celltype)
DIR_COL <- unlist(PAL$direction)
GREY    <- jf()$colour$annotation
TISSUE_SHAPE <- c(Femur = 16, Humerus = 15)
# black or white text, whichever has the higher WCAG contrast on the fill
ink_on <- function(hex) {
  lin <- function(c) ifelse(c <= 0.03928, c / 12.92, ((c + 0.055) / 1.055)^2.4)
  rgb <- grDevices::col2rgb(hex) / 255
  L <- 0.2126 * lin(rgb[1, ]) + 0.7152 * lin(rgb[2, ]) + 0.0722 * lin(rgb[3, ])
  ifelse((L + 0.05) / 0.05 >= 1.05 / (L + 0.05), "black", "white")
}

fg <- read_fgsea()

# -------------------------- supplementary: paired-bone lollipop per contrast
lollipop_panel <- function(ctr) {
  d <- fg |> filter(contrast == ctr, !is.na(NES))
  keep <- d |> filter(sig) |> distinct(pathway)
  d <- d |> semi_join(keep, by = "pathway")
  # rows: most consistently down at the top of each module
  ord <- d |> group_by(module, pathway) |>
    summarise(m = mean(NES), .groups = "drop") |> arrange(module, desc(m))
  d <- d |> mutate(pathway = factor(pathway, c(" ", "  ", ord$pathway)),
                   module  = factor(module, c(" ", MODULES)),
                   y = ifelse(tissue == "Femur", 0.2, -0.2))
  # header: its own facet, two discrete rows tall so two-line labels fit
  hdr <- tibble(celltype = factor(jf()$celltype_order, jf()$celltype_order),
                module = factor(" ", c(" ", MODULES)),
                pathway = factor("  ", levels(d$pathway)))
  hdr2 <- hdr |> mutate(pathway = factor(" ", levels(d$pathway)))

  ggplot(d) +
    geom_vline(xintercept = 0, colour = jf()$colour$structure,
               linewidth = lw(st$floor)) +
    # n.s. context: faint stem, no head
    geom_segment(data = ~ filter(.x, !sig),
                 aes(x = 0, xend = NES, y = pathway, yend = pathway),
                 position = position_nudge(y = d$y[!d$sig]),
                 colour = DIR_COL[["ns"]], linewidth = lw(st$floor)) +
    geom_segment(data = ~ filter(.x, sig),
                 aes(x = 0, xend = NES, y = pathway, yend = pathway, colour = dir),
                 position = position_nudge(y = d$y[d$sig]),
                 linewidth = lw(st$data)) +
    geom_point(data = ~ filter(.x, sig),
               aes(NES, pathway, colour = dir, shape = tissue),
               position = position_nudge(y = d$y[d$sig]),
               size = 1.5, stroke = 0) +
    # header row: one coloured cap per cell type, label inside
    geom_blank(data = hdr2, aes(x = 0, y = pathway), inherit.aes = FALSE) +
    geom_rect(data = hdr, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
              fill = CT_COL[as.character(hdr$celltype)],
              inherit.aes = FALSE, show.legend = FALSE) +
    geom_text(data = hdr, aes(x = 0, y = pathway, label = ct_label(celltype)),
              position = position_nudge(y = 0.5),
              colour = ink_on(CT_COL[as.character(hdr$celltype)]),
              size = tx(ty$annotation), lineheight = 0.85,
              family = FONT, inherit.aes = FALSE, show.legend = FALSE) +
    facet_grid(module ~ celltype, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = DIR_COL, breaks = c("down", "up"), name = NULL,
                        labels = c(down = "Lower in flight", up = "Higher in flight")) +
    scale_shape_manual(values = TISSUE_SHAPE, name = NULL,
                       labels = c(Femur = "Femur (upper)", Humerus = "Humerus (lower)")) +
    scale_x_continuous(limits = c(-4, 4), breaks = c(-3, 0, 3),
                       labels = c("−3", "0", "3"), expand = c(0, 0)) +
    scale_y_discrete(limits = rev, expand = expansion(add = 0.6)) +
    labs(x = sprintf("NES, flight vs ground (%s)", tolower(ctr)), y = NULL) +
    guides(shape = guide_legend(order = 2, override.aes = list(colour = "black", size = 1.8)),
           colour = guide_legend(order = 1, override.aes = list(shape = 16, size = 1.8,
                                                                linetype = 0))) +
    theme_fig("2col", ticks = "x") +
    theme(strip.text.x = element_blank(),
          strip.text.y = element_text(angle = -90, face = "bold", size = ty$axis_text),
          panel.spacing.x = unit(0.8, "mm"), panel.spacing.y = unit(1.2, "mm"),
          axis.line.y = element_blank(),
          axis.text.x = element_text(size = ty$axis_text),
          legend.position = "top", legend.justification = "right",
          legend.box.margin = margin(0, 0, -2, 0, "mm"))
}

# ------------------------------------------------ D: bone concordance scatter
cc <- concordance(fg)
conc_panel <- cc$panel
# 4 significant figures so the tracked CSV does not drift in the last digits between machines
write_csv(cc$stats |> mutate(rho = signif(rho, 4), p = signif(p, 4)),
          "work/results/bm_femur_humerus_concordance.csv")

# ---------------- significant tests by direction/module (table only, no panel)
cnt <- fg |> filter(!is.na(NES)) |>
  group_by(contrast, tissue, module) |>
  summarise(tests = n(), down = sum(sig & dir == "down"), up = sum(sig & dir == "up"),
            .groups = "drop")
write_csv(cnt, "work/results/bm_significant_counts.csv")


# ---------------------------------------------- lollipops, one per contrast
for (k in seq_along(CONTRAST_LABEL)) {
  lp <- lollipop_panel(CONTRAST_LABEL[[k]])
  save_fig(lp, paste0("fig_bm_lollipop_", c("all", "young", "old")[k]),
           height_mm = 130, fmt = c("svg", "pdf", "png"))
}

# ----------------------------------------------------------- A, B
# B leaves out the unresolved RDS sets; the CSV above is the full table, unchanged
UNRES <- names(unlist(CFG$gene_sets$unresolved_rds))
cc_flag <- concordance(fg |> mutate(unresolved = pathway %in% UNRES))
cc_b <- concordance(fg |> filter(!pathway %in% UNRES))
stopifnot(all.equal(cc_b$stats$rho, cc_flag$stats$rho_resolved))
fig <- (age_matrix_panel(fg, "OXPHOS") / cc_b$panel) +
  plot_layout(heights = c(80, 76)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = ty$panel_label, face = "bold", family = FONT))
save_fig(fig, "fig_bm_supp_cell_fgsea", height_mm = 160, fmt = c("svg", "pdf", "png"))
write_csv(cc_flag$stats |> mutate(across(c(rho, rho_resolved, p), ~ signif(.x, 4))),
          "work/results/bm_femur_humerus_concordance_flagged.csv")
