# fgsea for one ranked list against every gene-set collection of its organism.
#
# Usage: Rscript fgsea_one_comparison.R <ranked list> <gene-set folder> <gene-name table or ""> <output tsv>
#                                       <seed> <minimum fraction measured> [collection]
#
# - Each collection (one .gmt file in the gene-set folder) is its own multiple-testing family.
# - A gene set is tested when at least 5 of its genes are in the ranked list and these are at least
#   <minimum fraction measured> of the set (0.5 for transcriptomic lists, 0 for proteomic lists).
#   Other sets are written with status "not_testable".
# - fgseaMultilevel, eps = 0, minSize = 5, no upper size limit, one thread, fixed seed.
# - Sets for which fgsea returns no p value are run again with nPermSimple = 10000, and the
#   adjusted p values of the collection are recomputed (Benjamini-Hochberg).
# - Gene-name table (mouse, fly): a gene listed under an alternative name is renamed to its main
#   name when the main name is absent from the ranked list and the alternative name belongs to one
#   gene only.
suppressPackageStartupMessages({ library(fgsea); library(data.table); library(BiocParallel) })
register(SerialParam())
data.table::setDTthreads(1)
a <- commandArgs(trailingOnly = TRUE)
rnk_path <- a[1]; gmt_dir <- a[2]; names_path <- a[3]; out <- a[4]
seed <- as.integer(a[5]); min_fraction <- as.numeric(a[6]); only <- if (length(a) >= 7) a[7] else ""

r <- fread(rnk_path, header = FALSE, sep = "\t", col.names = c("g", "s"))
r <- r[!is.na(s) & is.finite(s) & g != ""]
stats <- setNames(r$s, r$g)
stats <- stats[!duplicated(names(stats))]

n_renamed <- 0L
if (nzchar(names_path) && file.exists(names_path)) {
  nm <- fread(names_path, sep = "\t", colClasses = "character")[nzchar(alternative_names)]
  alt <- if (nrow(nm)) nm[, .(alt_name = unlist(strsplit(alternative_names, " ;; ", fixed = TRUE))), by = .(name)] else
    data.table(name = character(), alt_name = character())
  alt <- alt[!duplicated(alt)]
  shared <- alt[, .N, by = alt_name][N > 1, alt_name]
  alt <- alt[!alt_name %in% shared & alt_name %in% names(stats) & !name %in% names(stats)]
  if (nrow(alt)) {
    alt[, s := stats[alt_name]]
    alt <- alt[order(-abs(s))][!duplicated(name)]
    names(stats)[match(alt$alt_name, names(stats))] <- alt$name
    n_renamed <- nrow(alt)
  }
}

files <- sort(list.files(gmt_dir, pattern = "\\.gmt$", full.names = TRUE))
names(files) <- sub("\\.gmt$", "", basename(files))
if (nzchar(only)) files <- files[names(files) == only]
res <- list()
for (cn in names(files)) {
  pw <- gmtPathways(files[[cn]])
  pw <- lapply(pw, function(x) unique(x[nzchar(x)]))
  set_size <- vapply(pw, length, 1L)
  measured <- vapply(pw, function(x) sum(x %in% names(stats)), 1L)
  fraction <- ifelse(set_size > 0, measured / set_size, 0)
  ok <- measured >= 5 & fraction >= min_fraction
  tab <- data.table(collection = cn, pathway = names(pw), set_size = set_size, measured = measured,
                    fraction_measured = round(fraction, 4), status = ifelse(ok, "tested", "not_testable"))
  if (any(ok)) {
    set.seed(seed)
    fr <- fgseaMultilevel(pathways = pw[ok], stats = stats, minSize = 5, maxSize = Inf, eps = 0, nproc = 1)
    fr[, second_run := ""]
    bad <- fr[is.na(pval), pathway]
    if (length(bad)) {
      set.seed(seed)
      fr2 <- fgseaMultilevel(pathways = pw[bad], stats = stats, minSize = 5, maxSize = Inf, eps = 0, nproc = 1,
                             nPermSimple = 10000)
      fr2[, second_run := "nPermSimple10000"]
      fr <- rbind(fr[!pathway %in% bad], fr2, fill = TRUE)
      fr[, padj := p.adjust(pval, method = "BH")]
    }
    fr[, leadingEdge := vapply(leadingEdge, function(x) paste(x, collapse = ";"), "")]
    fr <- fr[, .(pathway, ES, NES, pval, padj, log2err, size, leadingEdge, second_run)]
    tab <- merge(tab, fr, by = "pathway", all.x = TRUE, sort = FALSE)
    tab[status == "tested" & is.na(pval), status := "not_computed"]
  }
  res[[cn]] <- tab
}
out_dt <- rbindlist(res, fill = TRUE)
out_dt[, `:=`(n_genes_ranked = length(stats), n_genes_renamed = n_renamed, seed = seed)]
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
fwrite(out_dt, paste0(out, ".part"), sep = "\t")
invisible(file.rename(paste0(out, ".part"), out))
