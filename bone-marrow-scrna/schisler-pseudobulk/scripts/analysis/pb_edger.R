# =============================================================================
# Per-cell-type pseudobulk differential expression, edgeR quasi-likelihood.
#
#   Rscript scripts/analysis/pb_edger.R <min_cells> <out_results.csv.gz> <out_design.csv> \
#           <out_contrast_samples.csv> <out_dropped.csv> <out_fits.rds> \
#           <counts_1.csv.gz> <samples_1.csv> [<counts_2> <samples_2> ...] [sites=Femur,Spleen]
#
# sites= names the two sites (default Femur,Humerus); the second is the one whose
# within-animal difference from the first enters the site x flight contrasts.
#
# condition and age values are normalised through a fixed alias table (GC / Ground
# Control, FLT / Space Flight, Young / young, Old / old) and anything else stops.
# cell_type spaces and hyphens become underscores (journal_fig.json keys).
# out_contrast_samples lists, for every fitted contrast, the samples and animals in
# each group it uses; out_dropped lists the samples under min_cells. out_fits keeps,
# per cell type x model, the filtered TMM DGEList with its dispersions, the design and
# the contrasts, so set tests (pb_camera.R) run on exactly these fits.
#
# Samples are animal x bone x cell type pseudobulks (pb_aggregate_seurat.R). Those with
# fewer than <min_cells> cells are dropped. Per cell type, after filterByExpr
# and TMM:
#
# Age x flight, per bone:  ~ 0 + age.condition
#   flight_young, flight_old, flight_mean, age_x_flight (= old - young)
#
# Site x flight, both bones:
#   paired (an animal gives both bones): ~ 0 + animal + humerus:age:condition,
#     so bone differences are estimated within animal. Animal absorbs every
#     between-animal term (condition, age), which is why only the humerus terms
#     appear. Contrasts: site_x_flight_young, site_x_flight_old, site_x_flight_mean,
#     each (humerus - femur in FLT) - (humerus - femur in GC).
#   unpaired fallback (fewer than 2 paired animals per age x condition):
#     ~ 0 + bone.age.condition, same contrasts between animals.
#
# A contrast is fitted only when every group it uses has >= 2 samples; the
# design table records what was fitted and why anything was skipped.
# rank_stat = sign(logFC) * sqrt(F), the ranking for fgsea.
# =============================================================================

suppressPackageStartupMessages({ library(edgeR); library(dplyr); library(readr) })
a <- commandArgs(trailingOnly = TRUE)
SITES <- c("Femur", "Humerus")
if (any(grepl("^sites=", a))) { SITES <- strsplit(sub("^sites=", "", grep("^sites=", a, value = TRUE)), ",")[[1]]
  a <- a[!grepl("^sites=", a)] }
stopifnot(length(SITES) == 2)
min_cells <- as.integer(a[1]); f_res <- a[2]; f_design <- a[3]
f_csamp <- a[4]; f_drop <- a[5]; f_fits <- a[6]
pairs <- matrix(a[-(1:6)], ncol = 2, byrow = TRUE)
ALIAS <- list(condition = c("GC" = "GC", "Ground Control" = "GC", "FLT" = "FLT", "Space Flight" = "FLT"),
              age = c("Young" = "Young", "young" = "Young", "Old" = "Old", "old" = "Old"),
              bone = c("Femur" = "Femur", "femur" = "Femur", "Humerus" = "Humerus", "humerus" = "Humerus",
                       "Spleen" = "Spleen", "spleen" = "Spleen"))
norm <- function(x, k) { v <- unname(ALIAS[[k]][x])
  if (anyNA(v)) stop(k, " values not in the alias table: ", paste(unique(x[is.na(v)]), collapse = ", "))
  v }

# ------------------------------------------------------------ combine objects
cnt <- NULL; smp <- NULL
for (i in seq_len(nrow(pairs))) {
  ci <- as.data.frame(read_csv(pairs[i, 1], show_col_types = FALSE, progress = FALSE))
  rownames(ci) <- ci$gene; ci$gene <- NULL
  si <- read_csv(pairs[i, 2], show_col_types = FALSE, col_types = cols(.default = "c", n_cells = "i"))
  stopifnot(setequal(colnames(ci), si$sample))
  if (is.null(cnt)) { cnt <- as.matrix(ci) } else {
    g <- intersect(rownames(cnt), rownames(ci))
    if (length(g) < max(nrow(cnt), nrow(ci)))
      message("gene sets differ between objects; keeping the ", length(g), " shared genes")
    cnt <- cbind(cnt[g, ], as.matrix(ci)[g, ])
  }
  smp <- bind_rows(smp, si)
}
stopifnot(!anyDuplicated(smp$sample))
cnt <- cnt[, smp$sample]
smp <- smp |> mutate(condition = norm(condition, "condition"), age = norm(age, "age"),
                     bone = norm(bone, "bone"), cell_type = gsub("[ -]", "_", cell_type))
drop <- smp$n_cells < min_cells
message("dropping ", sum(drop), " of ", nrow(smp), " samples with < ", min_cells, " cells")
write_csv(smp[drop, ], f_drop)
smp <- smp[!drop, ]; cnt <- cnt[, smp$sample, drop = FALSE]
smp <- smp |> mutate(condition = factor(condition, c("GC", "FLT")),
                     age = factor(age, c("Young", "Old")),
                     bone = factor(bone, SITES))
stopifnot(!anyNA(smp$condition), !anyNA(smp$age), !anyNA(smp$bone))

res <- list(); dlog <- list(); csamp <- list(); fits <- list()
log_design <- function(...) dlog[[length(dlog) + 1]] <<- tibble(...)
# samples behind each contrast: every group with a nonzero contrast weight
log_samples <- function(ct, model, con, design, s) {
  for (nm in colnames(con)) {
    cols <- rownames(con)[con[, nm] != 0]
    for (cl in cols) {
      used <- design[, cl] != 0
      # paired site x flight: a humerus term is estimated against the same animals' femur
      if (grepl("^hum\\.", cl)) used <- s$animal_id %in% s$animal_id[used]
      csamp[[length(csamp) + 1]] <<- tibble(cell_type = ct, model = model, test = nm, term = cl,
        weight = con[cl, nm], n_samples = sum(used), n_animals = n_distinct(s$animal_id[used]),
        # animals informing the term: both bones kept (paired) or any sample (per-bone models)
        n_informative = if (grepl("^hum\\.", cl)) sum(table(s$animal_id[used]) == 2) else sum(used),
        n_cells = sum(s$n_cells[used]),
        animals = paste(sort(unique(s$animal_id[used])), collapse = "+"))
    }
  }
}

fit_contrasts <- function(y, design, contrasts, ct, model) {
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE)
  fits[[paste(ct, model, sep = "|")]] <<- list(cell_type = ct, model = model, y = y,
                                              design = design, contrasts = contrasts)
  for (nm in names(contrasts)) {
    q <- glmQLFTest(fit, contrast = contrasts[[nm]])
    tt <- topTags(q, n = Inf, sort.by = "none")$table
    res[[length(res) + 1]] <<- tibble(cell_type = ct, model = model, test = nm, gene = rownames(tt),
                                      logFC = tt$logFC, logCPM = tt$logCPM, F = tt$F,
                                      PValue = tt$PValue, FDR = tt$FDR,
                                      # F can come out a hair below 0 by rounding (-5e-11)
                                      rank_stat = sign(tt$logFC) * sqrt(pmax(tt$F, 0)))
  }
}
enough <- function(groups, need) all(table(factor(groups, levels = need)) >= 2)

for (ct in sort(unique(smp$cell_type))) {
  s <- smp |> filter(cell_type == ct)
  x <- cnt[, s$sample, drop = FALSE]

  # ---- age x flight, per bone
  for (b in levels(s$bone)) {
    sb <- s |> filter(bone == b)
    grp <- factor(paste(sb$age, sb$condition, sep = "."))
    need <- c("Young.GC", "Young.FLT", "Old.GC", "Old.FLT")
    if (!enough(grp, need)) {
      log_design(cell_type = ct, model = paste0("age_x_flight_", b), fitted = FALSE, paired = NA,
                 n_samples = nrow(sb), note = "fewer than 2 samples in an age x condition group")
      next
    }
    y <- DGEList(x[, sb$sample], group = grp)
    y <- y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE] |> normLibSizes()
    design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
    con <- makeContrasts(flight_young = Young.FLT - Young.GC,
                         flight_old = Old.FLT - Old.GC,
                         flight_mean = (Old.FLT - Old.GC + Young.FLT - Young.GC) / 2,
                         age_x_flight = (Old.FLT - Old.GC) - (Young.FLT - Young.GC),
                         levels = design)
    fit_contrasts(y, design, as.list(as.data.frame(con)), ct, paste0("age_x_flight_", b))
    log_samples(ct, paste0("age_x_flight_", b), con, design, sb)
    log_design(cell_type = ct, model = paste0("age_x_flight_", b), fitted = TRUE, paired = FALSE,
               n_samples = nrow(sb), genes = nrow(y),
               note = paste(names(table(grp)), table(grp), sep = "=", collapse = " "))
  }

  # ---- site x flight, both bones
  both <- s |> count(animal_id) |> filter(n == 2) |> pull(animal_id)
  pa <- s |> filter(animal_id %in% both) |> distinct(animal_id, age, condition)
  ac <- paste(pa$age, pa$condition, sep = ".")
  need <- c("Young.GC", "Young.FLT", "Old.GC", "Old.FLT")
  paired <- enough(ac, need)
  grp_all <- factor(paste(s$bone, s$age, s$condition, sep = "."))
  if (paired) {
    animal <- factor(s$animal_id)
    hum <- as.numeric(s$bone == SITES[2])         # "hum." terms: the second site
    design <- model.matrix(~ 0 + animal)
    # animal IDs such as RRRM-2_FL_LAR_01 are not syntactic names; makeContrasts needs them to be
    colnames(design) <- make.names(colnames(design), unique = TRUE)
    for (g in need) {
      ag <- strsplit(g, ".", fixed = TRUE)[[1]]
      design <- cbind(design, hum * (s$age == ag[1] & s$condition == ag[2]))
      colnames(design)[ncol(design)] <- paste0("hum.", g)
    }
    # animals seen in one bone only still help estimate dispersion through their animal term
    stopifnot(qr(design)$rank == ncol(design))
    con <- makeContrasts(
      site_x_flight_young = hum.Young.FLT - hum.Young.GC,
      site_x_flight_old = hum.Old.FLT - hum.Old.GC,
      site_x_flight_mean = (hum.Young.FLT - hum.Young.GC + hum.Old.FLT - hum.Old.GC) / 2,
      levels = design)
  } else if (enough(grp_all, as.vector(outer(SITES, need, paste, sep = ".")))) {
    design <- model.matrix(~ 0 + grp_all); colnames(design) <- make.names(levels(grp_all))
    sx <- function(a) sprintf("(%2$s.%1$s.FLT - %3$s.%1$s.FLT) - (%2$s.%1$s.GC - %3$s.%1$s.GC)", a, SITES[2], SITES[1])
    con <- makeContrasts(contrasts = c(sx("Young"), sx("Old"),
                                       sprintf("(%s + %s) / 2", sx("Young"), sx("Old"))),
                         levels = design)
    colnames(con) <- c("site_x_flight_young", "site_x_flight_old", "site_x_flight_mean")
  } else {
    log_design(cell_type = ct, model = "site_x_flight", fitted = FALSE, paired = FALSE,
               n_samples = nrow(s), note = "fewer than 2 samples in a bone x age x condition group")
    next
  }
  y <- DGEList(x, group = grp_all)
  y <- y[filterByExpr(y, group = grp_all), , keep.lib.sizes = FALSE] |> normLibSizes()
  fit_contrasts(y, design, as.list(as.data.frame(con)), ct, "site_x_flight")
  log_samples(ct, "site_x_flight", con, design, s)
  log_design(cell_type = ct, model = "site_x_flight", fitted = TRUE, paired = paired,
             n_samples = nrow(s), genes = nrow(y),
             note = sprintf("%d animals with both bones", length(both)))
}

res <- bind_rows(res) |> mutate(across(c(logFC, logCPM, F, PValue, FDR, rank_stat), ~ signif(.x, 6)))
data.table::fwrite(res, f_res)
write_csv(bind_rows(dlog), f_design)
write_csv(bind_rows(csamp), f_csamp)
saveRDS(fits, f_fits)
print(as.data.frame(bind_rows(dlog)))
