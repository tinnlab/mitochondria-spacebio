# =============================================================================
# Study design schematic for the bone marrow figure (panel A), drawn in ggplot from
# results/bone_marrow/study_design.csv (OSDR ISA metadata of OSD-402 and OSD-403,
# scripts/analysis/bm_study_design.R). Every number and name comes from that table.
# Flight black, ground grey (journal_fig.json condition palette); structure grey.
# Source after scripts/figures/fig_helpers.R. Coordinates are about mm of the panel at its slot in the
# figure (104 x 52 mm), drawn without a fixed aspect so it fills that slot.
# =============================================================================

design_panel <- function(path = "work/results/bone_marrow/study_design.csv", w = 104, h = 52) {
  ty <- jf()$type_pt
  sd <- read_csv(path, show_col_types = FALSE)
  one <- function(x) { u <- unique(x); stopifnot(length(u) == 1); u }
  dur <- one(sd$duration); rec <- one(sd$recovery); n <- one(sd$animals)
  strain <- one(sd$strain); sex <- tolower(one(sd$sex))
  ages <- sort(unique(sd$age)); stopifnot(length(ages) == 2)
  osd <- sd |> distinct(osd, material) |>
    mutate(bone = sub("^Bone marrow of ", "", material))
  osd_txt <- paste(sprintf("%s (%s)", osd$bone, osd$osd), collapse = "\n+ ")
  osd_txt <- paste0(toupper(substr(osd_txt, 1, 1)), substr(osd_txt, 2, nchar(osd_txt)))
  FLT <- PAL$condition$flight; GC <- PAL$condition$ground; STRUCT <- jf()$colour$structure
  sz <- tx(ty$annotation); LW <- lw(0.6)
  txt <- function(x, y, label, ...) annotate("text", x = x, y = y, label = label, size = sz,
                                             family = FONT, lineheight = 0.9, ...)

  # timeline: flight (black) and ground (grey) lanes, then the Earth recovery as an outline
  x0 <- 17; k <- (w - 4 - x0) / (dur + rec); xr <- x0 + dur * k; xe <- x0 + (dur + rec) * k
  yF <- h - 8; yG <- h - 14; bh <- 4
  lanes <- tibble(y = c(yF, yG), fill = c(FLT, GC),
                  first = c(sprintf("ISS, %d days", dur), sprintf("Ground habitat, %d days", dur)))
  # groups: ages as columns, flight and ground rows of animal points
  gx <- c(12, 38); gyF <- 20; gyG <- 14.5
  pts <- expand.grid(i = seq_len(n), age = seq_along(ages), cond = c("Flight", "Ground")) |>
    mutate(x = gx[age] + (i - (n + 1) / 2) * 3.2, y = ifelse(cond == "Flight", gyF, gyG),
           col = ifelse(cond == "Flight", FLT, GC))
  # sample flow, a column on the right
  fx <- 80; fy <- c(24.5, 15, 7.5)
  arrows <- tibble(y = c(fy[1] - 4.6, fy[2] - 1.8), yend = c(fy[2] + 1.8, fy[3] + 1.6))
  ggplot() +
    txt(0, h - 1, sprintf("RRRM-2, %s %s mice, live animal return", sex, strain), hjust = 0, fontface = "bold") +
    # lanes
    geom_rect(data = lanes, aes(xmin = x0, xmax = xr, ymin = y - bh / 2, ymax = y + bh / 2),
              fill = lanes$fill, colour = NA) +
    geom_rect(data = lanes, aes(xmin = xr, xmax = xe, ymin = y - bh / 2, ymax = y + bh / 2),
              fill = "white", colour = lanes$fill, linewidth = LW) +
    geom_text(data = lanes, aes(x = (x0 + xr) / 2, y = y, label = first), colour = "white",
              size = sz, family = FONT) +
    geom_text(data = lanes, aes(x = (xr + xe) / 2, y = y), label = sprintf("Earth, %d days", rec),
              colour = c(FLT, "black"), size = sz, family = FONT) +
    txt(x0 - 1.5, yF, "Flight", hjust = 1, colour = FLT, fontface = "bold") +
    txt(x0 - 1.5, yG, "Ground", hjust = 1, colour = GC, fontface = "bold") +
    annotate("segment", x = c(x0, xr, xe), xend = c(x0, xr, xe), y = yG - bh / 2 - 0.5,
             yend = yG - bh / 2 - 1.7, colour = STRUCT, linewidth = LW) +
    txt(c(x0, xr, xe), yG - bh / 2 - 3.5, c("Launch", "Return", "Sacrifice"),
        hjust = c(0.5, 0.5, 1), colour = "black") +
    # groups
    txt(gx, gyF + 5, sprintf("%s, %d wk", c("Young", "Old"), ages), fontface = "bold") +
    geom_point(data = pts, aes(x, y), colour = pts$col, size = 1.6, stroke = 0) +
    txt(mean(gx), gyG - 6.5, sprintf("Age at launch\n%d flight + %d ground mice per age", n, n)) +
    # flow
    txt(fx, fy[1], paste0(osd_txt, "\nfrom every mouse")) +
    annotate("segment", x = fx, xend = fx, y = arrows$y, yend = arrows$yend, colour = STRUCT,
             linewidth = LW, arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    txt(fx, fy[2], "scRNA-seq") +
    txt(fx, fy[3], "Pooled per animal and cell type") +
    coord_cartesian(xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off") +
    theme_void(base_family = FONT)
}
