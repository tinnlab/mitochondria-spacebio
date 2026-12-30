# =============================================================================
# Study design of the bone marrow data from the OSDR ISA metadata of OSD-402 (femur)
# and OSD-403 (humerus): one row per study x age x condition with the strain, sex,
# animals, flight (or matched ground) duration and Earth recovery, and the source
# names, so the figure schematic reads its values rather than typing them.
#
#   Rscript scripts/analysis/bm_study_design.R <out.csv> <OSD-402 ISA zip> <OSD-403 ISA zip>
#
# Asserts that both studies hold the same 16 mice, one duration and one recovery for
# every sample, and 4 animals per age x condition.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })
a <- commandArgs(TRUE)
rd <- function(zip) {
  d <- tempfile(); dir.create(d); unzip(zip, exdir = d)
  f <- list.files(d, "^s_.*\\.txt$", full.names = TRUE); stopifnot(length(f) == 1)
  s <- read.delim(f, check.names = FALSE, colClasses = "character")
  unit <- function(n) { i <- which(names(s) == n); stopifnot(length(i) == 1, names(s)[i + 1] == "Unit"); s[[i + 1]] }
  tibble(osd = sub("^s_(OSD-[0-9]+)\\.txt$", "\\1", basename(f)), source = s[["Source Name"]],
         strain = s[["Characteristics[Strain]"]], sex = s[["Characteristics[Sex]"]],
         age = s[["Factor Value[Age]"]], age_unit = unit("Factor Value[Age]"),
         condition = s[["Factor Value[Spaceflight]"]],
         duration = s[["Parameter Value[Duration]"]], duration_unit = unit("Parameter Value[Duration]"),
         recovery = s[["Parameter Value[Recovery Duration on Earth]"]],
         recovery_unit = unit("Parameter Value[Recovery Duration on Earth]"),
         material = s[["Characteristics[Material Type]"]])
}
s <- bind_rows(lapply(a[-1], rd))
stopifnot(setequal(s$source[s$osd == "OSD-402"], s$source[s$osd == "OSD-403"]),
          n_distinct(s$duration) == 1, n_distinct(s$recovery) == 1, n_distinct(s$strain) == 1,
          n_distinct(s$sex) == 1, all(s$duration_unit == "day"), all(s$recovery_unit == "day"))
out <- s |> group_by(osd, material, strain, sex, age, age_unit, condition, duration, duration_unit,
                     recovery, recovery_unit) |>
  summarise(animals = n_distinct(source), sources = paste(sort(source), collapse = "+"), .groups = "drop")
stopifnot(all(out$animals == 4), nrow(out) == 8)
write_csv(out, a[1])
print(as.data.frame(out |> select(-sources)), row.names = FALSE)
