# =============================================================================
# Supplementary: femur and humerus marrow atlases and the agreement between bones
# (merged 2026-12-10 from fig_bm_supp_umap and fig_bm_supp_concordance; 174 mm wide).
#   A, B  UMAPs of femur (OSD-402) and humerus (OSD-403) in full cell-type color,
#         each bone its own embedding. The main figure keeps the femur UMAP as a
#         highlighted key.
#   C     femur vs humerus camera z (clean GMT) per age, shaded by fry FDR < 0.05. The
#         flagged sets (gene_sets.unresolved) are left out; rho and its permutation p
#         are on the same resolved pairs.
#   D     the two exact permutation nulls (scripts/analysis/pb_concordance_perm.R): 70
#         relabelings of the old animals (young as observed) and 70 of the young
#         animals (old as observed), rho on the resolved pairs.
# p = share of the null with rho >= observed rho (one-sided, observed included).
# Swapping every label in a stratum flips camera z in both bones and leaves rho
# unchanged, so each value occurs twice and the smallest attainable p is 2/70.
# The all-ages null (4,900 joint relabelings) was not run.
# Also writes concordance_perm_p.csv (resolved pairs; all-pairs p alongside) and
# femur_humerus_concordance_camera.csv.
#
# Run from the repo root:  LC_ALL=en_US.UTF-8 Rscript scripts/figures/fig_bm_supp_atlas.R
# =============================================================================
source("scripts/figures/fig_helpers.R")
source("scripts/figures/bm_data.R")
source("scripts/figures/bm_camera_data.R")
source("scripts/figures/fig_bm_concordance.R")
library(ggrastr)
ty <- jf()$type_pt
RUN <- "work/results/pseudobulk/real"

x <- read_csv(file.path(RUN, "concordance_perm.csv"), show_col_types = FALSE)
stopifnot(nrow(x) == 139, !anyDuplicated(x$job), sum(x$identity) == 1,
          n_distinct(x$n_pairs) == 1, n_distinct(x$n_pairs_resolved) == 1)
o <- x |> filter(identity)
mk <- function(d, which) bind_rows(
  d |> filter(young_flight == o$young_flight) |>
    transmute(contrast = "Old", pairs = which, rho = .data[[paste0("rho_old", which)]], obs = o[[paste0("rho_old", which)]]),
  d |> filter(old_flight == o$old_flight) |>
    transmute(contrast = "Young", pairs = which, rho = .data[[paste0("rho_young", which)]], obs = o[[paste0("rho_young", which)]]))
nulls_all <- bind_rows(mk(x, "_resolved"), mk(x, "")) |>
  mutate(contrast = factor(contrast, CONTRAST_LABEL), pairs = ifelse(pairs == "", "all", "resolved"))
p <- nulls_all |> group_by(pairs, contrast) |>
  summarise(rho_obs = first(obs), n_perm = n(), n_ge = sum(rho >= first(obs) - 1e-9),
            p = n_ge / n_perm, null_median = median(rho), null_max = max(rho),
            n_distinct = n_distinct(signif(rho, 6)), .groups = "drop") |>
  mutate(n_pairs = ifelse(pairs == "all", o$n_pairs, o$n_pairs_resolved),
         p_label = sprintf("%s (%s of %s)", formatC(p, format = "g", digits = 2), n_ge, n_perm))
stopifnot(all(p$n_perm == 70))
write.csv(p |> mutate(across(c(rho_obs, p, null_median, null_max), ~ signif(.x, 4))),
          file.path(RUN, "concordance_perm_p.csv"), row.names = FALSE)
print(as.data.frame(p))

# C: scatter, resolved sets only, young and old
# points shaded by fry FDR < 0.05 (the main figure's call; camera passes no set here)
cam <- read_camera() |> filter(!unresolved, contrast %in% c("Young", "Old")) |> droplevels() |>
  mutate(sig = fry_sig) |> select(-unresolved)
perm <- p |> filter(pairs == "resolved") |> select(contrast, p_label)
cc <- concordance(cam, value = "camera z", sig_name = sprintf("fry FDR < %.2f in", CFG$bone_marrow$fdr), xlim = c(-4.5, 4.5), ylim = c(-4, 5), breaks = c(-3, 0, 3), perm = perm)
stopifnot(all(cc$stats$n == o$n_pairs_resolved),
          all(abs(cc$stats$rho[match(c("Young", "Old"), cc$stats$contrast)] -
                  c(o$rho_young_resolved, o$rho_old_resolved)) < 1e-4))   # perm file holds 6 s.f.
write.csv(cc$stats |> mutate(across(c(rho, p), ~ signif(.x, 4))),
          file.path(RUN, "femur_humerus_concordance_camera.csv"), row.names = FALSE)

# D: the nulls (resolved pairs)
nulls <- nulls_all |> filter(pairs == "resolved")
lab <- p |> filter(pairs == "resolved") |> mutate(label = sprintf("observed rho = %+.2f\np = %s", rho_obs, p_label))
g <- ggplot(nulls, aes(rho)) +
  geom_histogram(bins = 30, fill = "#B3B3B3", colour = "white", linewidth = lw(0.5)) +
  geom_vline(data = lab, aes(xintercept = rho_obs), colour = "black", linewidth = lw(jf()$stroke_pt$data)) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.2,
            size = tx(ty$annotation), colour = jf()$colour$annotation, family = FONT, lineheight = 0.9) +
  facet_wrap(~ contrast, nrow = 1, scales = "free_y") +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("−1", "−0.5", "0", "0.5", "1")) +
  scale_y_continuous(breaks = function(l) unique(floor(pretty(l)))) +   # counts: integer ticks
  coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Femur vs humerus Spearman rho of camera z, relabeled animals", y = "Relabelings") +
  theme_fig("2col", ticks = "both") +
  theme(strip.text = element_text(face = "bold"))


# ------------------------------------------------------------ A, B: UMAPs
GREY <- jf()$colour$annotation; CT_COL <- unlist(PAL$celltype)
um <- read_umap()
umap_panel <- function(t) {
  d <- um |> filter(tissue == t)
  lab <- d |> group_by(celltype) |>
    summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), .groups = "drop") |>
    mutate(label = ct_label(celltype, one_line = TRUE))
  ggplot(d, aes(umap_1, umap_2)) +
    rasterise(geom_point(aes(colour = celltype), size = 0.12, stroke = 0, alpha = 0.55, shape = 16),
              dpi = jf()$raster_dpi, dev = "ragg") +
    ggrepel::geom_text_repel(data = lab, aes(label = label), size = tx(ty$annotation), family = FONT,
      colour = "black", bg.colour = "white", bg.r = 0.12, seed = 1, min.segment.length = Inf,
      box.padding = 0.3, point.padding = 0) +
    annotate_stat(sprintf("%s, n = %s cells", t, format(nrow(d), big.mark = ",")),
                  x = Inf, y = -Inf, hjust = 1, vjust = 3.4) +
    scale_colour_manual(values = CT_COL, guide = "none") +
    coord_equal(clip = "off") +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_fig("2col") +
    theme(axis.text = element_blank(), axis.text.x = element_blank(), axis.text.y = element_blank(),
        axis.ticks = element_blank(), axis.line = element_blank(), plot.margin = margin(1, 1, 4, 1, "mm"),
          axis.title = element_text(size = ty$axis_text, face = "plain", colour = GREY, hjust = 0))
}

# ------------------------------------------------------------ assembly
top <- umap_panel("Femur") | umap_panel("Humerus")
fig <- (top / cc$panel / g) + plot_layout(heights = c(80, 80, 50)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = ty$panel_label, face = "bold", family = FONT))
save_fig(fig, "fig_bm_supp_atlas", height_mm = 230, fmt = c("svg", "pdf", "png"))
