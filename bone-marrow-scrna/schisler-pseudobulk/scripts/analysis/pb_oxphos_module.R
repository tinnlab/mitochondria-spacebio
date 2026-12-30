# =============================================================================
# OXPHOS module test: one pre-specified test per bone x age.
#
#   Rscript scripts/analysis/pb_oxphos_module.R <config.yaml> <edger_fits.rds> <out_scores.csv> \
#           <out_test.csv> <out_null.csv> [rows key]
#
# Score: for every animal x cell type pseudobulk in a bone's age x flight fits, the
# mean over the union of OXPHOS-module genes (the sets of the rows in config
# bone_marrow.oxphos_module, the pre-specified list, or bone_marrow.<rows key> for a
# post hoc variant; via config pathways, in the run's GMT) kept in that fit of
# the gene's logCPM z-score (edgeR cpm, log, TMM, prior count 2; z across that
# cell type's animals in that bone).
# Model, per bone:  score ~ age + age:condition + (1 | cell_type) + (1 | animal)
#   The age:condition coefficients are the flight effects within each age, in SD
#   units of between-animal variation. Cell type is a random effect as specified.
#   Because z-scoring centres each cell type, its variance is expected at 0 (a
#   singular fit, recorded). Animal is added because each animal contributes up to
#   13 cell types, so without it the interval would treat them as independent.
#   Fitted by REML. The interval is Wald 95%.
# p: exact permutation. Within the age tested, the flight/ground labels of the 8
#   animals are permuted (all choose(8, 4) = 70, the other age as observed), the
#   model is refitted, and p = share of the 70 with |t| >= observed |t|. Swapping all
#   labels negates t, so the smallest attainable p is 2 / 70 = 0.029.
# =============================================================================
suppressPackageStartupMessages({ library(edgeR); library(lme4); library(dplyr); library(readr); library(yaml) })
a <- commandArgs(TRUE); cfg <- read_yaml(a[1])
source("scripts/analysis/lib_pathways.R")
gmt <- strsplit(readLines(cfg$pseudobulk$runs$real$gene_sets), "\t")
names(gmt) <- sapply(gmt, `[`, 1)
pc <- oxphos_module(cfg, if (length(a) >= 6) a[6] else "oxphos_module"); stopifnot(all(pc$set %in% names(gmt)))
ox <- unique(unlist(lapply(gmt[pc$set], `[`, -(1:2))))
message(sprintf("OXPHOS module: %d sets, %d genes (union)", nrow(pc), length(ox)))
fits <- Filter(function(f) grepl("^age_x_flight_", f$model), readRDS(a[2]))

scores <- bind_rows(lapply(fits, function(f) {
  lc <- cpm(f$y, log = TRUE, prior.count = 2)
  g <- intersect(ox, rownames(lc))
  z <- t(scale(t(lc[g, , drop = FALSE])))
  z <- z[apply(is.finite(z), 1, all), , drop = FALSE]        # drop genes constant across animals
  grp <- as.character(f$y$samples$group)
  tibble(bone = sub("age_x_flight_", "", f$model), cell_type = f$cell_type,
         animal = sub("\\|.*", "", colnames(lc)), age = sub("\\..*", "", grp),
         condition = sub(".*\\.", "", grp), n_genes = nrow(z), score = colMeans(z))
})) |> mutate(age = factor(age, c("Young", "Old")), condition = factor(condition, c("GC", "FLT")))
write_csv(scores |> mutate(score = signif(score, 6)), a[3])

ctrl <- lmerControl(check.conv.singular = "ignore")
fit1 <- function(d) {
  m <- lmer(score ~ age + age:condition + (1 | cell_type) + (1 | animal), data = d, REML = TRUE, control = ctrl)
  cf <- summary(m)$coefficients
  vc <- as.data.frame(VarCorr(m))
  list(m = m, cf = cf, var_celltype = vc$vcov[vc$grp == "cell_type"], var_animal = vc$vcov[vc$grp == "animal"],
       var_resid = vc$vcov[vc$grp == "Residual"], singular = isSingular(m))
}
term <- function(age) sprintf("age%s:conditionFLT", age)

res <- list(); null <- list()
for (b in intersect(c("Femur", "Humerus", "Spleen"), unique(scores$bone))) {
  d <- scores |> filter(bone == b)
  # animals of this site (a run can hold sites with different animals)
  animals <- distinct(d, animal, age, condition)
  stopifnot(all(table(animals$age, animals$condition) == 4))
  f0 <- fit1(d)
  for (ag in c("Young", "Old")) {
    tt <- term(ag); est <- f0$cf[tt, "Estimate"]; se <- f0$cf[tt, "Std. Error"]; t0 <- f0$cf[tt, "t value"]
    pool <- sort(animals$animal[animals$age == ag])
    tp <- vapply(combn(pool, 4, simplify = FALSE), function(flt) {
      dp <- d |> mutate(condition = factor(ifelse(age == ag, ifelse(animal %in% flt, "FLT", "GC"),
                                                  as.character(condition)), c("GC", "FLT")))
      fit1(dp)$cf[tt, "t value"]
    }, 0)
    null[[length(null) + 1]] <- tibble(bone = b, age = ag, perm = seq_along(tp), t = tp)
    da <- d |> filter(age == ag)
    res[[length(res) + 1]] <- tibble(bone = b, age = ag, effect = est, se = se,
      ci_lo = est - qnorm(0.975) * se, ci_hi = est + qnorm(0.975) * se, t = t0,
      n_perm = length(tp), n_perm_as_extreme = sum(abs(tp) >= abs(t0) - 1e-9),
      p_perm = mean(abs(tp) >= abs(t0) - 1e-9),
      animals_flt = n_distinct(da$animal[da$condition == "FLT"]),
      animals_gc = n_distinct(da$animal[da$condition == "GC"]),
      samples = nrow(da), cell_types = n_distinct(da$cell_type),
      genes_median = median(da$n_genes), genes_range = paste(range(da$n_genes), collapse = "-"),
      var_celltype = f0$var_celltype, var_animal = f0$var_animal, var_resid = f0$var_resid,
      singular = f0$singular)
  }
}
res <- bind_rows(res); write_csv(res |> mutate(across(where(is.double), ~ signif(.x, 5))), a[4])
write_csv(bind_rows(null) |> mutate(t = signif(t, 6)), a[5])
options(width = 220); print(as.data.frame(res), row.names = FALSE)
