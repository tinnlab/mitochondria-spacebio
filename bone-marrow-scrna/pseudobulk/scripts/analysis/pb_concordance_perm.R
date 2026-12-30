# =============================================================================
# Exact permutation null for femur vs humerus concordance of camera z.
#
#   Rscript scripts/analysis/pb_concordance_perm.R <config.yaml> <edger_fits.rds> <out.csv> <workers>
#
# Within each age, the flight/ground labels of the 8 animals are permuted; the
# same relabelling applies to both bones because every animal gave both. All
# choose(8, 4) = 70 flight sets per age are enumerated. Jobs are indexed on the
# 70 x 70 = 4,900 joint grid, but only its two margins are run (139 relabellings):
#   old       the 70 relabellings of old animals with young labels as observed
#   young     the 70 relabellings of young animals with old labels as observed
# The all-ages null (the full grid, flight_mean) was not run: the two strata
# decide the question (decided 2026-12-03).
# For each relabelling, every age x flight fit of the cell types tested in both
# bones is refitted (same filtered TMM DGEList and design columns, dispersions
# re-estimated), camera runs on flight_young and flight_old as in pb_camera.R, and
# the femur vs humerus Spearman rho of camera z is computed over the same
# pathway x cell type pairs as panel D. p values: scripts/figures/fig_bm_supp_atlas.R.
# Rows are appended in chunks, and a rerun skips the relabellings already written
# and drops any off-margin rows (an earlier full-grid run) from the output.
# =============================================================================
suppressPackageStartupMessages({ library(edgeR); library(dplyr); library(readr); library(yaml); library(parallel) })
a <- commandArgs(TRUE); cfg <- read_yaml(a[1]); out <- a[3]; workers <- as.integer(a[4])
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
pb <- cfg$pseudobulk; lo <- pb$fgsea$min_size; hi <- pb$fgsea$max_size
gmt <- strsplit(readLines(pb$runs$real$gene_sets), "\t")
sets <- setNames(lapply(gmt, `[`, -(1:2)), sapply(gmt, `[`, 1))
unres <- names(unlist(cfg$gene_sets$unresolved))   # rho also without these (supplementary scatter)

fits <- Filter(function(f) grepl("^age_x_flight_", f$model), readRDS(a[2]))
bone_of <- function(f) sub("age_x_flight_", "", f$model)
both <- intersect(sapply(Filter(function(f) bone_of(f) == "Femur", fits), `[[`, "cell_type"),
                  sapply(Filter(function(f) bone_of(f) == "Humerus", fits), `[[`, "cell_type"))
fits <- Filter(function(f) f$cell_type %in% both, fits)
TESTS <- c(young = "flight_young", old = "flight_old")

# animals: age and observed condition, from every fit's sample names (animal|bone|cell type)
an <- bind_rows(lapply(fits, function(f) tibble(animal = sub("\\|.*", "", colnames(f$y)),
                                                 group = as.character(f$y$samples$group)))) |>
  distinct() |> mutate(age = sub("\\..*", "", group), flt = grepl("FLT$", group))
stopifnot(!anyDuplicated(an$animal), all(table(an$age) == 8), all(table(an$age, an$flt) == 4))
ages <- split(an$animal, an$age)                     # 8 animals per age, sorted
combs <- lapply(ages, function(x) combn(sort(x), 4, simplify = FALSE))   # 70 each
obs <- sapply(names(ages), function(g) which(sapply(combs[[g]], setequal, an$animal[an$age == g & an$flt])))
jobs <- expand.grid(old = seq_along(combs$Old), young = seq_along(combs$Young))

sets_idx <- lapply(fits, function(f) { i <- ids2indices(sets, rownames(f$y)); i[lengths(i) >= lo & lengths(i) <= hi] })

one <- function(k) {
  flt <- c(combs$Old[[jobs$old[k]]], combs$Young[[jobs$young[k]]])
  z <- list()
  for (i in seq_along(fits)) {
    f <- fits[[i]]; y <- f$y
    animal <- sub("\\|.*", "", colnames(y))
    age <- sub("\\..*", "", as.character(y$samples$group))
    grp <- factor(paste(age, ifelse(animal %in% flt, "FLT", "GC"), sep = "."), colnames(f$design))
    design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
    stopifnot(all(colSums(design) > 0))
    y$common.dispersion <- y$trended.dispersion <- y$tagwise.dispersion <- NULL
    y <- estimateDisp(y, design)
    for (t in names(TESTS)) {
      r <- camera(y, sets_idx[[i]], design = design, contrast = f$contrasts[[TESTS[t]]],
                  inter.gene.cor = NA, sort = FALSE)
      z[[length(z) + 1]] <- tibble(bone = bone_of(f), cell_type = f$cell_type, test = t, pathway = rownames(r),
        z = ifelse(r$Direction == "Up", 1, -1) * qnorm(r$PValue / 2, lower.tail = FALSE))
    }
  }
  w <- bind_rows(z) |> tidyr::pivot_wider(names_from = bone, values_from = z) |>
    filter(!is.na(Femur), !is.na(Humerus))
  r <- w |> group_by(test) |> summarise(n = n(), rho = cor(Femur, Humerus, method = "spearman"),
    n_res = sum(!pathway %in% unres),
    rho_res = cor(Femur[!pathway %in% unres], Humerus[!pathway %in% unres], method = "spearman"), .groups = "drop")
  tibble(job = k, old = jobs$old[k], young = jobs$young[k],
         old_flight = paste(combs$Old[[jobs$old[k]]], collapse = "+"),
         young_flight = paste(combs$Young[[jobs$young[k]]], collapse = "+"),
         n_pairs = r$n[r$test == "old"],
         rho_old = r$rho[r$test == "old"], rho_young = r$rho[r$test == "young"],
         n_pairs_resolved = r$n_res[r$test == "old"],
         rho_old_resolved = r$rho_res[r$test == "old"], rho_young_resolved = r$rho_res[r$test == "young"])
}

# observed labelling first (checked against the panel D table)
first <- which(jobs$old == obs["Old"] & jobs$young == obs["Young"])
done <- if (file.exists(out)) read_csv(out, show_col_types = FALSE)$job else integer(0)
# the old and young nulls: one age relabelled, the other as observed
marg <- which(jobs$young == obs["Young"] | jobs$old == obs["Old"])
stopifnot(length(marg) == 139)
todo <- setdiff(unique(c(first, marg)), done)
message(sprintf("%d cell types in both bones, %d relabellings, %d to do, %d workers",
                length(both), length(marg), length(todo), workers))
for (ch in split(todo, ceiling(seq_along(todo) / (workers * 4)))) {
  t0 <- Sys.time()
  res <- mclapply(ch, one, mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) stop("relabelling failed: ", paste(ch[bad], collapse = ","), "\n", res[bad][[1]])
  res <- bind_rows(res) |> mutate(identity = job == first,
                                  across(starts_with("rho"), ~ signif(.x, 7)))
  write_csv(res, out, append = file.exists(out))
  message(sprintf("%s: %d done (%.0f s per chunk of %d)", format(Sys.time(), "%H:%M"),
                  length(done) + sum(todo %in% ch) , as.numeric(difftime(Sys.time(), t0, units = "secs")), length(ch)))
  done <- c(done, ch)
}

# keep the margins only, in job order, with the columns written by this version
x <- read_csv(out, show_col_types = FALSE) |> filter(job %in% marg) |> arrange(job) |>
  select(job, old, young, old_flight, young_flight, n_pairs, rho_old, rho_young,
         n_pairs_resolved, rho_old_resolved, rho_young_resolved, identity)
stopifnot(nrow(x) == 139, !anyDuplicated(x$job), sum(x$identity) == 1)
write_csv(x, out)
