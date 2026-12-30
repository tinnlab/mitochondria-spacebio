# Bone marrow object inventory (OSD-402 femur, OSD-403 humerus).
# Animals per bone x age x condition and cells per animal x cell type, from the
# Seurat object metadata, checked against cells.tsv.gz and mouse_sample_key.tsv.
# Usage: Rscript scripts/analysis/bm_inventory.R <config.yaml> <out_animals.csv> <out_cells.csv>
suppressMessages({library(SeuratObject); library(dplyr); library(yaml)})
a <- commandArgs(TRUE); cfg <- read_yaml(a[1])$bone_marrow
key <- read.delim(cfg$sample_key)

meta <- bind_rows(lapply(names(cfg$objects), function(b) {
  o <- cfg$objects[[b]]
  m <- readRDS(o$rds)[[]]
  ct <- read.delim(gzfile(o$cells))
  stopifnot(identical(rownames(m), ct$cell_barcode))
  for (k in c("animal_id", "condition", "age_group", "predicted.id", "legacy_sample"))
    stopifnot(identical(as.character(m[[k]]), as.character(ct[[k]])))
  m$bone <- b; m$cell_barcode <- rownames(m); m
}))

# sample key agrees with the cells on every library -> animal link
k2 <- distinct(meta, dataset, legacy_sample, animal_id, condition, age_group, current_sample)
chk <- inner_join(k2, key, by = c("dataset", "legacy_sample"), suffix = c("", ".key"))
stopifnot(nrow(chk) == nrow(k2), nrow(k2) == nrow(key),
          all(chk$animal_id == chk$animal_id.key), all(chk$condition == chk$condition.key),
          all(chk$age_group == chk$age_group.key), all(chk$current_sample == chk$current_sample.key))
# one animal = one condition and age; every animal in both bones
an <- distinct(meta, animal_id, condition, age_group, bone)
stopifnot(nrow(distinct(an, animal_id, condition, age_group)) == n_distinct(an$animal_id))

ct_key <- function(x) gsub("[ -]", "_", x)
animals <- meta |> group_by(bone, age_group, condition) |>
  summarise(n_animals = n_distinct(animal_id), n_cells = n(),
            animals = paste(sort(unique(animal_id)), collapse = "+"), .groups = "drop")
both <- an |> count(animal_id) |> filter(n == 2) |> nrow()
cat(sprintf("animals %d, in both bones %d\n", n_distinct(an$animal_id), both))
print(as.data.frame(animals[, 1:5]))
write.csv(animals, a[2], row.names = FALSE)

cells <- meta |> mutate(cell_type = ct_key(predicted.id)) |>
  count(bone, age_group, condition, animal_id, cell_type, name = "n_cells")
# animal x cell type combinations with no cells are kept as zero
grid <- tidyr::expand_grid(distinct(cells, bone, age_group, condition, animal_id),
                           cell_type = unique(cells$cell_type))
cells <- left_join(grid, cells, by = names(grid)) |> mutate(n_cells = coalesce(n_cells, 0L))
write.csv(cells, a[3], row.names = FALSE)
