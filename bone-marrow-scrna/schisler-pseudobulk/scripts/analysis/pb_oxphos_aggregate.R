# =============================================================================
# POST HOC aggregate direction tests on the per-animal OXPHOS module scores
# (pb_oxphos_module.R scores; no refits). Decided after the per bone x age results
# were seen, so these are not pre-specified.
#
#   Rscript scripts/analysis/pb_oxphos_aggregate.R <config.yaml> <scores.csv> <out_tests.csv> <out_null.csv> <out_animal.csv>
#
# Animal score: mean of that animal's module scores over cell types (and bones).
# (a) Old animals, both bones: flight minus ground in mean animal score. 95% CI from
#     the two-sample t interval (pooled variance, 4 + 4 animals, df 6). Exact p: all
#     choose(8, 4) = 70 relabellings of the old animals, two-sided, |d| >= |d_obs|.
# (b) Age x flight interaction, per bone and with both bones together:
#     (FLT - GC in old) - (FLT - GC in young) of the animal scores. Labels permuted
#     independently within each age: 70 x 70 = 4,900 relabellings, two-sided. 95% CI
#     from the t interval for a difference of two differences (pooled variance, df 12).
# (c) Cross-check, not the p value: lmer(score ~ condition * age + bone +
#     (1 | animal) + (1 | cell_type)) on all animal x bone x cell type scores; the
#     flight effect in old and the interaction, Wald 95% CI.
# =============================================================================
suppressPackageStartupMessages({ library(lme4); library(dplyr); library(readr); library(yaml) })
a <- commandArgs(TRUE)
sc <- read_csv(a[2], show_col_types = FALSE) |>
  mutate(age = factor(age, c("Young", "Old")), condition = factor(condition, c("GC", "FLT")))

animal_scores <- function(d) d |> group_by(animal, age, condition) |>
  summarise(score = mean(score), n_scores = n(), .groups = "drop")
scopes <- list("Both bones" = sc, Femur = filter(sc, bone == "Femur"), Humerus = filter(sc, bone == "Humerus"))
an <- bind_rows(lapply(names(scopes), function(s) animal_scores(scopes[[s]]) |> mutate(scope = s, .before = 1)))
write_csv(an |> mutate(score = signif(score, 6)), a[5])

pool <- distinct(an, animal, age, condition)
stopifnot(all(table(pool$age, pool$condition) == 4))
splits <- lapply(c(Young = "Young", Old = "Old"), function(g)
  combn(sort(pool$animal[pool$age == g]), 4, simplify = FALSE))
obs_flt <- pool$animal[pool$condition == "FLT"]

diff_age <- function(d, g, flt) { x <- d[d$age == g, ]; mean(x$score[x$animal %in% flt]) - mean(x$score[!x$animal %in% flt]) }
pooled_sd <- function(d) {
  v <- d |> group_by(age, condition) |> summarise(v = var(score), n = n(), .groups = "drop")
  list(sd = sqrt(sum((v$n - 1) * v$v) / sum(v$n - 1)), df = sum(v$n - 1))
}

res <- list(); null <- list()
# (a) old, both bones
d <- an |> filter(scope == "Both bones")
obs <- diff_age(d, "Old", obs_flt)
nl <- vapply(splits$Old, function(f) diff_age(d, "Old", f), 0)
ps <- pooled_sd(d |> filter(age == "Old")); se <- ps$sd * sqrt(1 / 4 + 1 / 4)
res[[1]] <- tibble(test = "(a) old flight vs ground, both bones", scope = "Both bones", effect = obs,
  ci_lo = obs - qt(0.975, ps$df) * se, ci_hi = obs + qt(0.975, ps$df) * se, ci = sprintf("t, df %d", ps$df),
  n_perm = length(nl), n_as_extreme = sum(abs(nl) >= abs(obs) - 1e-12), p_perm = mean(abs(nl) >= abs(obs) - 1e-12),
  animals = "4 FLT + 4 GC old")
null[[1]] <- tibble(test = "(a)", scope = "Both bones", stat = nl)

# (b) interaction, per bone and both bones
for (s in names(scopes)) {
  d <- an |> filter(scope == s)
  inter <- function(fy, fo) diff_age(d, "Old", fo) - diff_age(d, "Young", fy)
  obs <- inter(obs_flt, obs_flt)
  grid <- expand.grid(y = seq_along(splits$Young), o = seq_along(splits$Old))
  nl <- mapply(function(y, o) inter(splits$Young[[y]], splits$Old[[o]]), grid$y, grid$o)
  ps <- pooled_sd(d); se <- ps$sd * sqrt(4 * (1 / 4))
  res[[length(res) + 1]] <- tibble(test = "(b) age x flight interaction", scope = s, effect = obs,
    ci_lo = obs - qt(0.975, ps$df) * se, ci_hi = obs + qt(0.975, ps$df) * se, ci = sprintf("t, df %d", ps$df),
    n_perm = length(nl), n_as_extreme = sum(abs(nl) >= abs(obs) - 1e-12), p_perm = mean(abs(nl) >= abs(obs) - 1e-12),
    animals = "4 FLT + 4 GC per age")
  null[[length(null) + 1]] <- tibble(test = "(b)", scope = s, stat = nl)
}

# (c) mixed-model cross-check
m <- lmer(score ~ condition * age + bone + (1 | animal) + (1 | cell_type), data = sc, REML = TRUE,
          control = lmerControl(check.conv.singular = "ignore"))
cf <- summary(m)$coefficients
L <- rbind(old_flight = setNames(c(0, 1, 0, 0, 1), rownames(cf)), interaction = setNames(c(0, 0, 0, 0, 1), rownames(cf)))
stopifnot(rownames(cf)[c(2, 5)] == c("conditionFLT", "conditionFLT:ageOld"))
V <- as.matrix(vcov(m))
for (k in rownames(L)) {
  est <- sum(L[k, ] * cf[, "Estimate"]); se <- sqrt(drop(t(L[k, ]) %*% V %*% L[k, ]))
  res[[length(res) + 1]] <- tibble(test = sprintf("(c) mixed model cross-check: %s", sub("_", " ", k)),
    scope = "Both bones", effect = est, ci_lo = est - qnorm(0.975) * se, ci_hi = est + qnorm(0.975) * se,
    ci = "Wald", animals = sprintf("%d scores, %s", nrow(sc), if (isSingular(m)) "singular fit" else "regular fit"))
}
out <- bind_rows(res)
write_csv(out |> mutate(across(where(is.double), ~ signif(.x, 5))), a[3])
write_csv(bind_rows(null) |> mutate(stat = signif(stat, 6)), a[4])
options(width = 220); print(as.data.frame(out), row.names = FALSE)
