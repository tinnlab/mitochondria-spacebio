# =============================================================================
# Pathway x cell type matrix by age and bone (bone marrow figure panel C and
# the supplementary module figure). Source after scripts/figures/fig_helpers.R and scripts/figures/bm_data.R.
#
# Dot fill = NES (diverging, the sign is the meaning), size = -log10 FDR capped
# at 6, n.s. = small grey dot. Young and Old only: the pooled contrast is shown
# in the per-contrast lollipops and panel D.
#
# layout = "row":  one row of facets in config bone_marrow.facets order (Femur Young |
#                  Femur Old | Humerus Young | Humerus Old), wider gap between the bones
# layout = "grid": ages as rows, bones as columns, for modules with many pathways
#
# value: NULL for NES (above). For a test with no enrichment score (camera), a list
#   (name, limits, breaks, and optionally rim = a logical column and rim_name):
#   fill = that signed value for EVERY test, size = -log10 FDR from 0, and a black
#   rim on the tests where `rim` is TRUE (default: sig), so direction shows even
#   where nothing is significant. value$size = "constant" draws every dot at one
#   size and drops the size legend.
# highlight: TRUE draws the config bone_marrow.highlight row labels bold in their
#   panel A colour (ct_markdown(), scripts/figures/bm_data.R).
# all_rows: TRUE keeps every cell type of journal_fig.json celltype_order as a row,
#   empty where nothing was fitted (untested), so rows match a composition panel.
# levels: a fixed pathway order (left to right) shared by every facet, used instead
#   of module_name and the mean-NES order; module_name is then ignored.
# =============================================================================

age_matrix_panel <- function(fg, module_name, layout = c("row", "grid"), value = NULL, levels = NULL,
                             highlight = FALSE, all_rows = FALSE) {
  layout <- match.arg(layout)
  ty <- jf()$type_pt

  d <- fg |>
    filter(if (is.null(levels)) module == module_name else pathway %in% levels,
           contrast != "All ages", !is.na(NES)) |>
    mutate(age = factor(as.character(contrast), c("Young", "Old")),
           ct  = factor(ct_label(celltype, one_line = TRUE),
                       rev(ct_label(jf()$celltype_order, one_line = TRUE))),
           nlp = pmin(-log10(padj), 6),
           facet = facet_key(tissue, age))
  # columns: most down on the left
  ord <- d |> group_by(pathway) |> summarise(m = mean(NES), .groups = "drop") |> arrange(m)
  d <- d |> mutate(pathway = factor(pathway, if (is.null(levels)) ord$pathway else levels))

  facets <- if (layout == "row") {
    facet_grid(. ~ facet)
  } else {
    facet_grid(age ~ tissue)
  }
  spacing <- if (layout == "row") {
    theme(panel.spacing.x = facet_spacing())
  } else {
    theme(panel.spacing.x = unit(1.2, "mm"), panel.spacing.y = unit(2, "mm"),
          strip.text.y = element_text(angle = -90, face = "bold"))
  }

  if (highlight || all_rows)
    spacing <- list(spacing, scale_y_discrete(labels = if (highlight) ct_markdown else waiver(), drop = !all_rows),
                    if (highlight) theme(axis.text.y = ggtext::element_markdown()))
  if (!is.null(value)) return(value_matrix(d, value, facets, spacing, ty))
  ggplot(d, aes(pathway, ct)) +
    geom_point(data = ~ filter(.x, !sig), colour = PAL$direction$ns,
               size = 0.5, stroke = 0) +
    # white rim at the 0.5 pt stroke floor: point stroke 0.27 is ~0.51 pt in
    # the exported SVG (0.15 in the prototype measured 0.28 pt and failed the check)
    geom_point(data = ~ filter(.x, sig), aes(fill = NES, size = nlp),
               shape = 21, colour = "white", stroke = 0.27) +
    facets +
    scale_fill_gradient2(low = PAL$direction$down, mid = "#F7F7F7", high = PAL$direction$up,
                         midpoint = 0, limits = c(-3.5, 3.5), breaks = c(-3, 0, 3),
                         labels = c("−3", "0", "3"), name = "NES", oob = scales::squish) +
    scale_size_continuous(range = c(0.9, 2.6), limits = c(-log10(CFG$bone_marrow$fdr), 6),
                          breaks = c(2, 4, 6), labels = c("2", "4", "≥6"),
                          name = "−log10 FDR") +
    guides(size = guide_legend(override.aes = list(fill = "#7F7F7F", colour = "white"))) +
    labs(x = NULL, y = NULL) +
    theme_fig("2col") +
    theme(axis.line = element_blank(),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = ty$axis_text),
          strip.text = element_text(face = "bold"),
          panel.grid.major = element_line(colour = "#F0F0F0", linewidth = lw(0.5)),
          legend.position = "right", legend.key.height = unit(3, "mm")) +
    spacing
}

minus <- function(b) sub("^-", "\u2212", format(b, trim = TRUE))

value_matrix <- function(d, value, facets, spacing, ty) {
  FDR <- CFG$bone_marrow$fdr
  d <- d |> mutate(nlp = pmin(-log10(padj), 3),
                   rim = if (is.null(value$rim)) sig else .data[[value$rim]])
  rim_name <- if (is.null(value$rim_name)) sprintf("FDR < %.2f", FDR) else value$rim_name
  size_name <- if (is.null(value$size_name)) "\u2212log10 FDR" else value$size_name
  const <- identical(value$size, "constant")
  pts <- if (const) {
    geom_point(aes(fill = NES, colour = rim), shape = 21, size = 1.9, stroke = 0.4, show.legend = TRUE)
  } else {
    geom_point(aes(fill = NES, size = nlp, colour = rim), shape = 21, stroke = 0.27, show.legend = TRUE)
  }
  ggplot(d, aes(pathway, ct)) +
    pts +
    facets +
    scale_fill_gradient2(low = PAL$direction$down, mid = "#F7F7F7", high = PAL$direction$up,
                         midpoint = 0, limits = value$limits, breaks = value$breaks,
                         labels = minus(value$breaks), name = value$name, oob = scales::squish) +
    (if (!const) scale_size_continuous(range = c(0.5, 2.6), limits = c(0, 3), breaks = c(1, 2, 3),
                          labels = c("1", "2", "\u22653"), name = size_name)) +
    scale_colour_manual(values = c(`FALSE` = "white", `TRUE` = "black"), limits = c(FALSE, TRUE),
                        labels = c(`FALSE` = "No", `TRUE` = "Yes"),
                        name = rim_name) +
    (if (const) guides(colour = guide_legend(override.aes = list(fill = "#7F7F7F", size = 1.9,
                                                     colour = c("white", "black"))))
     else guides(size = guide_legend(override.aes = list(fill = "#7F7F7F", colour = "white")),
           colour = guide_legend(override.aes = list(fill = "#7F7F7F", size = 1.8,
                                                     colour = c("white", "black"))))) +
    labs(x = NULL, y = NULL) +
    theme_fig("2col") +
    theme(axis.line = element_blank(),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = ty$axis_text),
          strip.text = element_text(face = "bold"),
          panel.grid.major = element_line(colour = "#F0F0F0", linewidth = lw(0.5)),
          legend.position = "right", legend.key.height = unit(3, "mm")) +
    spacing
}
