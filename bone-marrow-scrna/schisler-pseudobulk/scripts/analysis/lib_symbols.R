# Symbol mapping used by scripts/analysis/bm_gene_sets.R (and by the cleaning that
# produced gene-sets/MT-SpaceBio_mouse_clean.gmt). Source after library(limma),
# library(org.Mm.eg.db), library(org.Hs.eg.db), library(dplyr); needs `cl` (config
# gene_sets.clean). Rules: see manifest/gene-set-symbols.tsv and the README.
current <- keys(org.Mm.eg.db, "SYMBOL")
cur_lc <- split(current, tolower(current))
human <- keys(org.Hs.eg.db, "SYMBOL")
human_re <- paste(cl$human_only, collapse = "|")

map_symbol <- function(x, allow_human_flag = TRUE) {
  out <- tibble(original = x, mapped = NA_character_, rule = NA_character_, note = "")
  ex <- x %in% current
  out$mapped[ex] <- x[ex]; out$rule[ex] <- "exact"
  if (allow_human_flag) {
    hu <- is.na(out$rule) & grepl(human_re, x, ignore.case = TRUE)
    out$rule[hu] <- "human_only"
  }
  todo <- which(is.na(out$rule))
  cf <- sapply(cur_lc[tolower(x[todo])], function(v) if (length(v) == 1) v else NA_character_)
  ok <- !is.na(cf)
  out$mapped[todo[ok]] <- cf[ok]; out$rule[todo[ok]] <- "case"
  todo <- which(is.na(out$rule))
  if (length(todo)) {
    allcaps <- grepl("^[A-Z0-9-]+$", x[todo]) & grepl("[A-Z]{2}", x[todo])
    # case-fixed form for the alias lookup: Title case, keeping mt- prefixes
    tc <- ifelse(grepl("^mt-", x[todo], ignore.case = TRUE),
                 sub("^mt-", "mt-", x[todo], ignore.case = TRUE),
                 paste0(toupper(substr(x[todo], 1, 1)), tolower(substring(x[todo], 2))))
    al <- suppressWarnings(alias2SymbolTable(ifelse(allcaps, NA, x[todo]), species = "Mm"))
    al2 <- suppressWarnings(alias2SymbolTable(ifelse(allcaps, NA, tc), species = "Mm"))
    al <- ifelse(is.na(al), al2, al)
    ok <- !is.na(al)
    out$mapped[todo[ok]] <- al[ok]; out$rule[todo[ok]] <- "alias"
    out$note[todo[ok & tc != x[todo]]] <- "case-fixed before alias"
    out$note[todo[allcaps & !ok]] <- "human-format symbol; alias lookup not applied"
  }
  out$rule[is.na(out$rule)] <- "unresolved"
  # alias hits whose original is a current human (HGNC) symbol and whose mouse target
  # has a different name: the alias may be the human name of another gene (Tp63 ->
  # Tcp1). Kept as mapped under the rule, flagged for review.
  out$review <- out$rule == "alias" & toupper(out$original) %in% human &
    toupper(out$original) != toupper(out$mapped)
  # accepted only if the target keeps the original's root under the mouse naming
  # conventions (Tp53 -> Trp53, Znf148 -> Zfp148, Txn -> Txn1, Supt5h -> Supt5);
  # otherwise rejected (Tp63 -> Tcp1, Mmp1 -> Mmp13) and listed as unresolved
  norm <- function(v) { v <- tolower(v); v <- sub("^tp([0-9])", "trp\\1", v); sub("^znf", "zfp", v) }
  o <- norm(out$original); t <- norm(out$mapped)
  # one name extends the other, and the extension does not continue a number (Mmp1 -> Mmp13)
  short <- ifelse(nchar(o) <= nchar(t), o, t); long <- ifelse(nchar(o) <= nchar(t), t, o)
  ext <- substr(long, nchar(short) + 1, nchar(short) + 1)
  same_root <- startsWith(long, short) &
    !(grepl("[0-9]$", short) & grepl("^[0-9]", ext))
  rej <- out$review & !same_root
  out$note[rej] <- paste0("alias target ", out$mapped[rej], " is another gene name; rejected")
  out$rule[rej] <- "alias_rejected"; out$mapped[rej] <- NA
  out
}

