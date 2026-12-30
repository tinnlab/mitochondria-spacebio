# =============================================================================
# Correlation-aware set tests on the pseudobulk edgeR fits (pb_edger.R out_fits).
#
#   Rscript scripts/analysis/pb_camera.R <config.yaml> <run> <edger_fits.rds> <out_camera.csv> <out_fry.csv> [<gmt>]
# The optional <gmt> replaces the run's gene sets (MitoCarta3.0 alongside the clean GMT).
#
# camera (competitive): every contrast of every fitted cell type x model, with the
#   inter-gene correlation ESTIMATED per set from the data (inter.gene.cor = NA),
#   not the 0.01 default. fgsea's gene-permutation null assumes it is zero.
# fry (self-contained): the within-bone, within-age flight contrasts
#   (pseudobulk.set_tests.fry_tests in the age x flight models), animals as units.
# Both use edgeR's DGEList methods: counts become NB z-scores under the null model
# with the fit's own design, TMM factors and tagwise dispersions (the QL F of the
# gene tables is not used). Sets are the run's GMT restricted to the fit's genes,
# with the set size limits of config pseudobulk.fgsea. FDR is BH across
# sets within cell type x model x test, as fgsea's padj.
# set_status flags the sets in gene_sets.unresolved; those not in the GMT get a
# row with no test.
# =============================================================================

suppressPackageStartupMessages({ library(edgeR); library(dplyr); library(readr); library(yaml) })
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_yaml(a[1]); run <- a[2]; fits <- readRDS(a[3])
pb <- cfg$pseudobulk; lo <- pb$fgsea$min_size; hi <- pb$fgsea$max_size
gmt_path <- if (length(a) >= 6) a[6] else pb$runs[[run]]$gene_sets
sets <- strsplit(readLines(gmt_path), "\t")
sets <- setNames(lapply(sets, `[`, -(1:2)), sapply(sets, `[`, 1))
unres <- unlist(cfg$gene_sets$unresolved)
status <- function(p) ifelse(p %in% names(unres), unres[p], "resolved")

cam <- list(); fr <- list()
for (f in fits) {
  idx <- ids2indices(sets, rownames(f$y))
  n <- lengths(idx); idx <- idx[n >= lo & n <= hi]
  for (nm in names(f$contrasts)) {
    con <- f$contrasts[[nm]]
    k <- tibble(cell_type = f$cell_type, model = f$model, test = nm, n_samples = ncol(f$y),
                genes = nrow(f$y))
    r <- camera(f$y, idx, design = f$design, contrast = con, inter.gene.cor = NA, sort = FALSE)
    cam[[length(cam) + 1]] <- bind_cols(k, tibble(pathway = rownames(r), size = r$NGenes,
      correlation = r$Correlation, direction = r$Direction, pval = r$PValue, padj = r$FDR))
    if (grepl("^age_x_flight_", f$model) && nm %in% pb$set_tests$fry_tests) {
      r <- fry(f$y, idx, design = f$design, contrast = con, sort = "none")
      fr[[length(fr) + 1]] <- bind_cols(k, tibble(pathway = rownames(r), size = r$NGenes,
        direction = r$Direction, pval = r$PValue, padj = r$FDR,
        pval_mixed = r$PValue.Mixed, padj_mixed = r$FDR.Mixed))
    }
  }
}
# sets flagged unresolved that are not in the GMT: listed, never tested
missing <- if (length(a) >= 6) character(0) else setdiff(names(unres), names(sets))
tidy <- function(d) {
  d <- d |> mutate(across(where(is.double), ~ signif(.x, 6)))
  bind_rows(d, tibble(pathway = missing)) |> mutate(set_status = status(pathway))
}
cam <- tidy(bind_rows(cam)); fr <- tidy(bind_rows(fr))
write_csv(cam, a[4]); write_csv(fr, a[5])
message(sprintf("camera: %d tests in %d cell type x model x test; fry: %d tests in %d",
                sum(!is.na(cam$pval)), nrow(distinct(cam, cell_type, model, test)) - 1L,
                sum(!is.na(fr$pval)), nrow(distinct(fr, cell_type, model, test)) - 1L))
