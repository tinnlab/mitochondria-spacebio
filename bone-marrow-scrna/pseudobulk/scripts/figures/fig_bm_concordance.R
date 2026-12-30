# =============================================================================
# Femur vs humerus NES concordance (bone marrow figure panel D, and its
# pseudobulk version). Source after scripts/figures/fig_helpers.R and scripts/figures/bm_data.R.
# fg needs contrast, celltype, pathway, tissue, NES, sig; an optional logical
# column `unresolved` draws those sets as open circles and adds rho without them.
# value / lim / breaks relabel and rescale the axes for a score other than NES.
# perm (contrast, p_label): rho is annotated with its permutation p instead of the
# correlation-test p and the agreement count.
# Returns list(panel, stats); stats are written by the caller.
# =============================================================================

concordance <- function(fg, value = "NES", sig_name = sprintf("FDR < %.2f in", FDR), xlim = c(-4, 4), ylim = c(-4.5, 5.5),
                        breaks = c(-3, 0, 3), perm = NULL) {
  flag <- "unresolved" %in% names(fg)
  if (!flag) fg$unresolved <- FALSE
  ty <- jf()$type_pt; st <- jf()$stroke_pt; FDR <- CFG$bone_marrow$fdr
  GREY <- jf()$colour$annotation
  conc <- fg |>
    select(contrast, celltype, pathway, unresolved, tissue, NES, sig) |>
    pivot_wider(names_from = tissue, values_from = c(NES, sig)) |>
    filter(!is.na(NES_Femur), !is.na(NES_Humerus)) |>
    mutate(status = case_when(sig_Femur & sig_Humerus ~ "Both",
                              sig_Femur | sig_Humerus ~ "One",
                              TRUE ~ "Neither") |> factor(c("Neither", "One", "Both")))

  stats <- conc |> group_by(contrast) |>
    summarise(n = n(),
              rho = cor(NES_Femur, NES_Humerus, method = "spearman"),
              p = cor.test(NES_Femur, NES_Humerus, method = "spearman",
                           exact = FALSE)$p.value,
              both = sum(status == "Both"),
              same = sum(status == "Both" & sign(NES_Femur) == sign(NES_Humerus)),
              n_resolved = sum(!unresolved),
              rho_resolved = cor(NES_Femur[!unresolved], NES_Humerus[!unresolved],
                                 method = "spearman"),
              .groups = "drop") |>
    mutate(label = sprintf("rho = %+.2f\np = %.2g\n%d of %d agree", rho, p, same, both))
  if (!flag) stats <- select(stats, -n_resolved, -rho_resolved)
  if (!is.null(perm)) stats <- stats |> left_join(perm, by = "contrast") |>
    mutate(label = sprintf("rho = %+.2f\npermutation p = %s", rho, p_label))
  # left-justified at a fixed inset: a negative hjust shifts the lines of a
  # multi-line label by different amounts (kept as is without perm, so the
  # supplementary panels do not change)
  lab_pos <- if (is.null(perm)) list(x = -Inf, y = Inf, hjust = -0.08, vjust = 1.2) else
    list(x = xlim[1] + 0.15, y = ylim[2] - 0.15, hjust = 0, vjust = 1)

  panel <- ggplot(conc |> arrange(status), aes(NES_Femur, NES_Humerus)) +
    geom_hline(yintercept = 0, colour = jf()$colour$structure, linewidth = lw(st$floor)) +
    geom_vline(xintercept = 0, colour = jf()$colour$structure, linewidth = lw(st$floor)) +
    # flagged sets: dark open circles on top, so they show at any status
    (if (flag) list(
      geom_point(data = ~ filter(.x, !unresolved), aes(colour = status, size = status),
                 stroke = 0, shape = 16),
      geom_point(data = ~ filter(.x, unresolved), aes(shape = "Unresolved gene set"),
                 colour = GREY, size = 1.3, stroke = 0.27),
      scale_shape_manual(values = c("Unresolved gene set" = 1), name = NULL))
     else geom_point(aes(colour = status, size = status), stroke = 0, shape = 16)) +
    # white box so the zero line cannot show through the stats
    geom_label(data = stats |> mutate(lx = lab_pos$x, ly = lab_pos$y), aes(x = lx, y = ly, label = label),
               hjust = lab_pos$hjust, vjust = lab_pos$vjust, size = tx(ty$annotation), colour = GREY,
               fill = "white", label.size = 0, label.padding = unit(0.6, "mm"),
               family = FONT, lineheight = 0.9, inherit.aes = FALSE) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_colour_manual(values = c(Neither = "#DADADA", One = "#8C8C8C", Both = "black"),
                        labels = c(Neither = "Neither bone", One = "One bone", Both = "Both bones"),
                        name = sig_name) +
    scale_size_manual(values = c(Neither = 0.35, One = 0.6, Both = 1.1),
                      labels = c(Neither = "Neither bone", One = "One bone", Both = "Both bones"),
                      name = sig_name) +
    guides(colour = guide_legend(override.aes = list(size = 1.8))) +
    scale_x_continuous(limits = xlim, breaks = breaks, labels = sub("^-", "−", breaks)) +
    scale_y_continuous(limits = ylim, breaks = breaks, labels = sub("^-", "−", breaks)) +
    coord_fixed() +
    labs(x = paste0(value, ", femur"), y = paste0(value, ", humerus")) +
    theme_fig("2col", ticks = "both") +
    theme(legend.position = "bottom", legend.margin = margin(-1, 0, 0, 0, "mm"),
          strip.text = element_text(face = "bold"))
  list(panel = panel, stats = stats, data = conc)
}
