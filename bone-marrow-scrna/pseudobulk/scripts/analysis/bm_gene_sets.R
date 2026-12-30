# =============================================================================
# Gene sets for the pseudobulk set tests.
#
#   Rscript scripts/analysis/bm_gene_sets.R <config.yaml> <bm_object_genes.txt>
#
# 1. gene-sets/MT-SpaceBio_mouse_clean.gmt (145 sets, committed) plus the MitoCarta3.0
#    sets of config gene_sets.clean.additions, read from the MitoCarta3.0 mouse
#    workbook (not redistributed here; see README). Each addition is cleaned to current
#    MGI symbols by the rules that cleaned the 145 (scripts/analysis/lib_symbols.R:
#    exact, case, alias; repeats after mapping dropped). Written to gene_sets.gmt.
# 2. That GMT translated to the gene names of the bone marrow objects, which use an
#    older annotation: every object gene is mapped to a current symbol by the same
#    rules, and a clean symbol is replaced by the object gene that maps to it (exact
#    name preferred; a symbol two object genes map to, neither exactly, is dropped).
#    Sets with no gene left are dropped. Written to gene_sets.bm_gmt.
# The rules and the per-entry mapping of the 145 sets are in manifest/gene-set-symbols.tsv.
# =============================================================================
suppressPackageStartupMessages({ library(limma); library(org.Mm.eg.db); library(org.Hs.eg.db); library(dplyr)
  library(tidyr); library(readr); library(yaml) })
a <- commandArgs(TRUE); cfg <- read_yaml(a[1]); gs <- cfg$gene_sets; cl <- gs$clean
bm_genes <- readLines(a[2])
source("scripts/analysis/lib_symbols.R")

read_gmt <- function(path) {
  r <- strsplit(readLines(path), "\t", fixed = TRUE)
  tibble(set = sapply(r, `[`, 1), module = sapply(r, `[`, 2), genes = lapply(r, function(x) x[-(1:2)]))
}
write_gmt <- function(d, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  writeLines(paste(d$set, d$module, sapply(d$genes, paste, collapse = "\t"), sep = "\t"), path)
}

clean <- read_gmt(gs$clean_gmt)
stopifnot(nrow(clean) == 145, !anyDuplicated(clean$set))

# --- 1. MitoCarta3.0 additions ------------------------------------------------
mp <- readxl::read_excel(gs$mitocarta, sheet = "C MitoPathways")
add <- bind_rows(lapply(cl$additions, function(x) {
  g <- mp$Genes[mp$MitoPathway == x$mitopathway]; stopifnot(length(g) == 1)
  tibble(set = x$set, module = x$module, entry = strsplit(g, ",\\s*")[[1]])
})) |> mutate(original = trimws(entry)) |> filter(original != "") |> distinct(set, module, original)
m <- map_symbol(unique(add$original))
add <- add |> left_join(m, by = "original") |> group_by(set) |>
  mutate(rule = ifelse(!is.na(mapped) & duplicated(mapped), "dup_in_set", rule)) |> ungroup() |>
  filter(rule %in% c("exact", "case", "alias")) |>
  group_by(set, module) |> summarise(genes = list(mapped), .groups = "drop")
add <- add[match(sapply(cl$additions, `[[`, "set"), add$set), ]
stopifnot(!anyNA(add$set), !any(add$set %in% clean$set))
full <- bind_rows(clean, add)
write_gmt(full, gs$gmt)

# --- 2. translation to the objects' gene names --------------------------------
om <- map_symbol(bm_genes, allow_human_flag = FALSE) |> filter(!is.na(mapped))
obj_of <- om |> mutate(pref = original == mapped) |> group_by(mapped) |>
  summarise(obj = if (any(pref)) original[pref][1] else if (n() == 1) original else NA_character_,
            .groups = "drop")
bm <- full |> mutate(genes = lapply(genes, function(g) {
  o <- obj_of$obj[match(g, obj_of$mapped)]; unique(o[!is.na(o)]) }))
write_gmt(bm |> filter(lengths(genes) > 0), gs$bm_gmt)

cat(sprintf("%d sets (%d + %d MitoCarta3.0); %d of %d set-gene pairs found in the objects\n",
            nrow(full), nrow(clean), nrow(add), sum(lengths(bm$genes)), sum(lengths(full$genes))))
