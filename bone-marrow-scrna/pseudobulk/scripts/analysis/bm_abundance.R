# =============================================================================
# Differential abundance of bone marrow cell types, flight vs
# ground within each bone x age, animals as units.
#
#   Rscript scripts/analysis/bm_abundance.R <config.yaml> <inventory_cells.csv> <out_tests.csv> \
#           <out_props.csv> <out_counts_wide.csv> <out_null.csv>
#
# Counts: cells per animal x cell type (bm_inventory, the objects' predicted.id).
# Test: speckle::propeller, logit transform, per bone x age (4 FLT vs 4 GC animals,
#   moderated t), FDR over the cell types of that bone x age.
# Check: edgeR on the counts, one row per cell type, library size = total cells of
#   the animal (offset log total), QL F test, FDR over cell types.
# Exact p: for every cell type, propeller's t over all choose(8, 4) = 70 within-age
#   relabellings; p = share with |t| >= |t_obs|, observed included (smallest 2/70).
# A hit passes when propeller FDR < fdr, edgeR FDR < fdr in the same direction,
#   and the relabelling p < fdr.
# =============================================================================
suppressPackageStartupMessages({ library(speckle); library(limma); library(edgeR); library(dplyr)
  library(tidyr); library(readr); library(yaml) })
a <- commandArgs(TRUE); cfg <- read_yaml(a[1]); q <- cfg$bone_marrow$fdr
inv <- read_csv(a[2], show_col_types = FALSE) |>
  mutate(bone = tools::toTitleCase(bone), age = tools::toTitleCase(age_group),
         condition = ifelse(condition == "Space Flight", "FLT", "GC"))

wide <- inv |> select(bone, animal_id, age, condition, cell_type, n_cells) |>
  pivot_wider(names_from = cell_type, values_from = n_cells, values_fill = 0) |>
  arrange(bone, age, condition, animal_id)
wide$total <- rowSums(wide[, setdiff(names(wide), c("bone", "animal_id", "age", "condition"))])
write_csv(wide, a[5])

run_propeller <- function(d, flt) {
  cells <- d[rep(seq_len(nrow(d)), d$n_cells), ]
  grp <- ifelse(cells$animal_id %in% flt, "FLT", "GC")
  r <- suppressMessages(propeller(clusters = cells$cell_type, sample = cells$animal_id, group = grp,
                                  transform = "logit"))
  # propeller orders groups alphabetically: the t is FLT relative to GC
  r$cell_type <- rownames(r); r
}
res <- list(); props <- list(); null <- list()
for (b in intersect(c("Femur", "Humerus", "Spleen"), unique(inv$bone))) for (ag in c("Young", "Old")) {
  d <- inv |> filter(bone == b, age == ag, n_cells > 0)
  an <- distinct(inv |> filter(bone == b, age == ag), animal_id, condition)
  stopifnot(nrow(an) == 8, sum(an$condition == "FLT") == 4)
  flt <- an$animal_id[an$condition == "FLT"]
  p0 <- run_propeller(d, flt)
  tcol <- intersect(c("Tstatistic", "t"), names(p0))[1]
  splits <- combn(sort(an$animal_id), 4, simplify = FALSE)
  tn <- sapply(splits, function(f) { r <- run_propeller(d, f); r[[tcol]][match(p0$cell_type, r$cell_type)] })
  rownames(tn) <- p0$cell_type
  null[[length(null) + 1]] <- as_tibble(t(tn)) |> mutate(bone = b, age = ag, split = seq_along(splits), .before = 1)
  perm_p <- rowMeans(abs(tn) >= abs(p0[[tcol]]) - 1e-9)

  # edgeR on counts with the animal's total as library size
  m <- inv |> filter(bone == b, age == ag) |> select(animal_id, cell_type, n_cells) |>
    pivot_wider(names_from = animal_id, values_from = n_cells, values_fill = 0)
  cm <- as.matrix(m[, -1]); rownames(cm) <- m$cell_type
  grp <- factor(ifelse(colnames(cm) %in% flt, "FLT", "GC"), c("GC", "FLT"))
  y <- DGEList(cm, lib.size = colSums(cm), group = grp)
  design <- model.matrix(~ grp)
  y <- estimateDisp(y, design)
  ft <- glmQLFTest(glmQLFit(y, design), coef = 2)
  et <- topTags(ft, n = Inf, sort.by = "none")$table

  res[[length(res) + 1]] <- tibble(bone = b, age = ag, cell_type = p0$cell_type,
    prop_flt = p0$PropMean.FLT, prop_gc = p0$PropMean.GC, prop_ratio = p0$PropRatio,
    propeller_t = p0[[tcol]], propeller_p = p0$P.Value, propeller_fdr = p0$FDR,
    edger_logfc = et[p0$cell_type, "logFC"], edger_p = et[p0$cell_type, "PValue"], edger_fdr = et[p0$cell_type, "FDR"],
    perm_n = length(splits), perm_p = perm_p[p0$cell_type])
  tot <- d |> group_by(animal_id) |> summarise(total = sum(n_cells), .groups = "drop")
  props[[length(props) + 1]] <- inv |> filter(bone == b, age == ag) |> left_join(tot, by = "animal_id") |>
    transmute(bone, age, condition, animal_id, cell_type, n_cells, total, prop = n_cells / total)
}
res <- bind_rows(res) |> mutate(
  direction = ifelse(prop_ratio > 1, "up in flight", "down in flight"),
  edger_same_dir = sign(edger_logfc) == sign(log(prop_ratio)),
  pass = propeller_fdr < q & edger_fdr < q & edger_same_dir & perm_p < q)
write_csv(res |> mutate(across(where(is.double), ~ signif(.x, 5))), a[3])
write_csv(bind_rows(props) |> mutate(prop = signif(prop, 6)), a[4])
write_csv(bind_rows(null) |> mutate(across(where(is.double), ~ signif(.x, 5))), a[6])
options(width = 220)
print(as.data.frame(res |> arrange(propeller_p) |> head(15) |>
  mutate(across(where(is.double), ~ signif(.x, 3)))), row.names = FALSE)
cat(sprintf("\npassing hits: %d of %d bone x age x cell type tests\n", sum(res$pass), nrow(res)))
