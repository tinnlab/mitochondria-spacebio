# Figure-row mapping (config `pathways`): paper pathway name -> clean GMT set.
# Shared by the pipeline scripts and the figure scripts. Needs dplyr; `cfg` is the
# parsed config.
#   pathway_table(cfg)  paper, module, set, label, approved, flag (one row per paper name, config order)
#   panel_c(cfg)        bone marrow panel C rows (bone_marrow.panel_c), same columns
#   paper_label(cfg, sets)  row label (label, else paper name) for a set where one maps to it, else the set name
pathway_table <- function(cfg) {
  p <- cfg$pathways
  chr <- function(k) vapply(p, function(r) if (is.null(r[[k]])) NA_character_ else as.character(r[[k]]), "")
  dplyr::tibble(paper = names(p),
                module = vapply(p, function(r) r$module, ""),
                set = chr("set"),
                label = dplyr::coalesce(chr("label"), names(p)),
                approved = chr("approved"),
                flag = vapply(p, function(r) isTRUE(r$flag), TRUE))
}
#   oxphos_module(cfg, key)  rows of the pre-specified OXPHOS module test (bone_marrow.oxphos_module)
panel_c <- function(cfg, key = "panel_c") {
  pt <- pathway_table(cfg)
  rows <- unlist(cfg$bone_marrow[[key]])
  stopifnot(all(rows %in% pt$paper))
  d <- pt[match(rows, pt$paper), ]
  stopifnot(!anyNA(d$set))
  d
}
paper_label <- function(cfg, sets) {
  pt <- pathway_table(cfg); pt <- pt[!is.na(pt$set) & !duplicated(pt$set), ]
  ifelse(sets %in% pt$set, pt$label[match(sets, pt$set)], sets)
}
oxphos_module <- function(cfg, key = "oxphos_module") panel_c(cfg, key)
