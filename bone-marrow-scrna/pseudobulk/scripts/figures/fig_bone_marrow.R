# =============================================================================
# Combined bone marrow figure (replaces manuscript Figures 6 and 7). Clean GMT
# (config gene_sets.custom), animal-level pseudobulk throughout.
#   A  study design schematic (scripts/figures/fig_bm_design.R), every value from the OSDR ISA
#      metadata (results/bone_marrow/study_design.csv, scripts/analysis/bm_study_design.R)
#   B  femur UMAP as the cell-type key: granulocytes, immature B and monocytes (the
#      old-femur fry cell types) in their palette colours, every other type light
#      grey; all types labelled
#   C  differential abundance: per-animal cell-type proportions (log10
#      % of the animal's cells), cell types as rows in panel D's order, the same facets;
#      ground above flight in each row, animals as beeswarm points over a light median and
#      IQR box (n = 4, no notch). The tests (propeller with an edgeR check and 70
#      within-age relabellings, scripts/analysis/bm_abundance.R) pass for no cell type and stay
#      out of the panel
#   C, D, E facets: config bone_marrow.facets (Femur Young, Femur Old, Humerus Young,
#      Humerus Old); Gran, Mono and Imm. B row labels bold in their panel B colours
#   D  pathway rows (config bone_marrow.panel_c, one fixed order for every facet) x
#      every cell type (untested ones left empty), young and old, by bone: fill =
#      camera z, black outline = fry FDR < 0.05, constant dot size
#   E  OXPHOS module test: per-animal module score (mean over cell types), flight vs
#      ground within each bone x age, one point per animal, plain boxes (n = 4, no
#      notches); effect, 95% CI and exact permutation p from the mixed model
#      (scripts/analysis/pb_oxphos_module.R). The post hoc interaction is added when its
#      exact p < 0.05 (scripts/analysis/pb_oxphos_aggregate.R)
# Code sections below keep their pre-2026-12-04 names (panel_a = UMAP, panel_b =
# composition, panel_c_plot = matrix, panel_d = module test).
# The concordance scatter and its null, the humerus UMAP, the full-colour femur UMAP
# and the cell-level fgsea panels are supplementary.
#
# Run from the repo root:  LC_ALL=en_US.UTF-8 Rscript scripts/figures/fig_bone_marrow.R
# =============================================================================

source("scripts/figures/fig_helpers.R")
source("scripts/figures/bm_data.R")
source("scripts/figures/bm_camera_data.R")
source("scripts/figures/fig_bm_age_matrix.R")
source("scripts/figures/fig_bm_design.R")
library(ggrastr)
library(ggbeeswarm)

ty   <- jf()$type_pt
FDR  <- CFG$bone_marrow$fdr
GREY <- jf()$colour$annotation
CT_COL  <- unlist(PAL$celltype)
COND_COL <- c(Ground = PAL$condition$ground, Flight = PAL$condition$flight)
HIGHLIGHT <- c("granulocyte", "immature_B_cell", "monocyte")
BG_GREY <- "#D9D9D9"
AGES <- c("Young", "Old")

# ---------------------------------------------------------------- A: femur key
um <- read_umap() |> filter(tissue == "Femur")
lab <- um |> group_by(celltype) |>
  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), .groups = "drop") |>
  mutate(label = ct_label(celltype, one_line = TRUE), hi = celltype %in% HIGHLIGHT)
panel_a <- ggplot(um, aes(umap_1, umap_2)) +
  rasterise(geom_point(data = ~ filter(.x, !celltype %in% HIGHLIGHT), colour = BG_GREY,
                       size = 0.12, stroke = 0, alpha = 0.55, shape = 16),
            dpi = jf()$raster_dpi, dev = "ragg") +
  rasterise(geom_point(data = ~ filter(.x, celltype %in% HIGHLIGHT), aes(colour = celltype),
                       size = 0.12, stroke = 0, alpha = 0.7, shape = 16),
            dpi = jf()$raster_dpi, dev = "ragg") +
  ggrepel::geom_text_repel(data = lab, aes(label = label, fontface = ifelse(hi, "bold", "plain")),
    size = tx(ty$annotation), family = FONT, colour = "black", bg.colour = "white", bg.r = 0.12,
    seed = 1, min.segment.length = Inf, box.padding = 0.3, point.padding = 0) +
  annotate_stat(sprintf("Femur, n = %s cells", format(nrow(um), big.mark = ",")),
                x = Inf, y = -Inf, hjust = 1, vjust = 3.4) +
  scale_colour_manual(values = CT_COL, guide = "none") +
  coord_equal(clip = "off") +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_fig("2col") +
  theme(axis.text = element_blank(), axis.text.x = element_blank(), axis.text.y = element_blank(),
        axis.ticks = element_blank(), axis.line = element_blank(),
        plot.margin = margin(1, 1, 4, 1, "mm"),
        axis.title = element_text(size = ty$axis_text, face = "plain", colour = GREY, hjust = 0))

# ------------------------------------------------------------ C: camera matrix
# built first: panel B takes its rows from C
cam <- read_camera()
pc <- panel_c(CFG)
stopifnot(all(pc$label %in% cam$pathway))
panel_c_plot <- age_matrix_panel(cam, levels = pc$label, highlight = TRUE, all_rows = TRUE,
  value = list(name = "camera z", limits = c(-3, 3), breaks = c(-2, 0, 2), size = "constant",
               rim = "fry_sig", rim_name = sprintf("fry FDR < %.2f", FDR)))
ROWS <- levels(panel_c_plot$data$ct)   # every cell type, bottom to top, as drawn in the matrix
stopifnot(length(ROWS) == length(jf()$celltype_order))

# ---------------------------------------------------- B: differential abundance
# cell types as rows in C's order, the same facets; per row ground above flight, animals
# as beeswarm points over a light median and IQR box (n = 4 animals, no notch). Tests
# (scripts/analysis/bm_abundance.R) stay out of the panel: no cell type passes.
ab <- read_csv("work/results/bone_marrow/abundance_tests.csv", show_col_types = FALSE)
stopifnot(!any(ab$pass))
pr <- read_csv("work/results/bone_marrow/abundance_props.csv", show_col_types = FALSE) |>
  mutate(ct = ct_label(cell_type, one_line = TRUE)) |>
  filter(ct %in% ROWS) |>
  mutate(ct = factor(ct, ROWS), facet = facet_key(bone, age), pct = 100 * prop,
         # dodge order: the first level sits lower, so flight first puts ground on top
         condition = factor(ifelse(condition == "FLT", "Flight", "Ground"), c("Flight", "Ground")))
stopifnot(nrow(pr) == length(ROWS) * 4 * 8, all(pr$pct > 0))
box_b <- pr |> group_by(facet, ct, condition) |>
  summarise(n = n(), lo = 10^quantile(log10(pct), 0.25), mid = 10^median(log10(pct)),
            hi = 10^quantile(log10(pct), 0.75), .groups = "drop")
stopifnot(all(box_b$n == 4))
DODGE <- 0.72
panel_b <- ggplot(pr, aes(pct, ct, group = condition)) +
  geom_crossbar(data = box_b, aes(x = mid, xmin = lo, xmax = hi, y = ct, fill = condition, group = condition),
                inherit.aes = FALSE, orientation = "y", position = position_dodge(DODGE),
                width = 0.62, colour = NA, show.legend = FALSE) +
  geom_crossbar(data = box_b, aes(x = mid, xmin = mid, xmax = mid, y = ct, group = condition),
                inherit.aes = FALSE, orientation = "y", position = position_dodge(DODGE),
                width = 0.62, colour = "#7F7F7F", linewidth = lw(0.6), show.legend = FALSE) +
  geom_quasirandom(aes(colour = condition), orientation = "y", dodge.width = DODGE, width = 0.13,
                   method = "quasirandom", size = 0.6, stroke = 0) +
  facet_grid(. ~ facet) +
  scale_x_log10(breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10")) +
  scale_y_discrete(labels = ct_markdown) +
  scale_colour_manual(values = COND_COL, breaks = c("Ground", "Flight"), name = NULL) +
  scale_fill_manual(values = c(Ground = "#ECECEC", Flight = "#D4D4D4")) +
  guides(colour = guide_legend(override.aes = list(size = 1.6))) +
  labs(x = "% of marrow cells", y = NULL) +
  theme_fig("2col", ticks = "x") +
  theme(axis.text.y = ggtext::element_markdown(), axis.line.y = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = lw(0.5)),
        legend.position = "right", panel.spacing.x = facet_spacing())

# ------------------------------------------------------- D: OXPHOS module test
mt <- read_csv("work/results/pseudobulk/real/oxphos_module_test.csv", show_col_types = FALSE)
an <- read_csv("work/results/pseudobulk/real/oxphos_animal_scores.csv", show_col_types = FALSE) |>
  filter(scope %in% TISSUES) |>
  mutate(bone = factor(scope, TISSUES), age = factor(age, AGES), facet = facet_key(scope, age),
         condition = factor(ifelse(condition == "FLT", "Flight", "Ground"), c("Ground", "Flight")))
ag <- read_csv("work/results/pseudobulk/real/oxphos_aggregate_tests.csv", show_col_types = FALSE)
num <- function(x) sub("^-", "−", sprintf("%+.2f", x))
mlab <- mt |> mutate(facet = facet_key(bone, age),
  # three lines (effect, CI, p) so the full text sits inside each facet
  label = sprintf("%s SD\n(%s to %s)\np = %d/70", num(effect), num(ci_lo), num(ci_hi), n_perm_as_extreme))
inter <- ag |> filter(grepl("^\\(b\\)", test), scope %in% TISSUES, p_perm < 0.05)
ylim_d <- range(an$score) + c(-0.15, 0.85) * diff(range(an$score))
panel_d <- ggplot(an, aes(condition, score)) +
  geom_hline(yintercept = 0, colour = jf()$colour$structure, linewidth = lw(jf()$stroke_pt$floor)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = lw(0.6), colour = "#7F7F7F", fill = NA) +
  geom_quasirandom(aes(colour = condition), width = 0.15, method = "quasirandom", size = 1.1,
                   stroke = 0, show.legend = FALSE) +
  geom_text(data = mlab, aes(x = 0.5, y = Inf, label = label), hjust = 0, vjust = 1.15,
            size = tx(ty$annotation), colour = GREY, family = FONT, lineheight = 0.9, inherit.aes = FALSE) +
  (if (nrow(inter)) geom_text(data = inter |> mutate(facet = facet_key(scope, "Old"),
       label = sprintf("age x flight (post hoc)\n%s, p = %d/4,900", num(effect), n_as_extreme)),
       aes(x = 2.5, y = -Inf, label = label), hjust = 1, vjust = -0.3, size = tx(ty$annotation),
       colour = GREY, family = FONT, lineheight = 0.9, inherit.aes = FALSE)) +
  facet_grid(. ~ facet) +
  scale_colour_manual(values = COND_COL) +
  scale_y_continuous(labels = function(b) sub("^-", "−", format(b, trim = TRUE))) +
  coord_cartesian(ylim = ylim_d) +
  labs(x = NULL, y = "OXPHOS module score,\nanimal mean (SD)") +
  theme_fig("2col", ticks = "y") +
  theme(strip.text = element_text(face = "bold"), panel.spacing.x = facet_spacing())

# ----------------------------------------------------------- assembly
HA <- 52; HBC <- 46; HD <- 31; FIG_H <- 240
# Top row: design (A) then UMAP (B), so the letters run in reading order. C, D and E
# stacked in one column so their facets share columns (patchwork aligns the panel
# areas); C and D get equal panel heights over the same 14 rows, so their rows line up.
top <- (design_panel() | panel_a) + plot_layout(widths = c(104, 70))
fig <- (top / panel_b / panel_c_plot / panel_d) +
  plot_layout(heights = c(HA, HBC, HBC, HD)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = ty$panel_label, face = "bold", family = FONT))
save_fig(fig, "fig_bone_marrow", height_mm = FIG_H, fmt = c("svg", "pdf", "png"))

# panel data next to the figure
write_csv(bind_rows(
  cam |> filter(pathway %in% pc$label, contrast != "All ages") |>
    transmute(bone = tissue, age = contrast, cell_type, pathway, set, camera_z = signif(NES, 4),
              camera_padj = signif(padj, 4), fry_padj = signif(fry_padj, 4), fry_sig)),
  file.path(PB_RUN, "main_panel_c_data.csv"))
