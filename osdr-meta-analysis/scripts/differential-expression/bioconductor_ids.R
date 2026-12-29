# Gene symbol and Entrez gene identifier of a list of keys, from a Bioconductor annotation package.
#
# Usage: Rscript bioconductor_ids.R <package> <key type> <file with one key per line> <output tsv>
#
# Output: key, SYMBOL, ENTREZID. A key with several genes has their values joined by "|", in the
# order in which the package returns them; a key the package does not know has empty values.
suppressPackageStartupMessages(library(AnnotationDbi))
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(args[1], character.only = TRUE))
package <- get(args[1])
key_type <- args[2]
keys <- unique(readLines(args[3]))
keys <- keys[!is.na(keys) & keys != ""]
known <- keys[keys %in% keys(package, keytype = key_type)]
columns <- intersect(c("SYMBOL", "ENTREZID"), columns(package))
found <- if (length(known)) suppressMessages(select(package, keys = known, columns = columns, keytype = key_type)) else NULL
joined <- function(x) { x <- unique(x[!is.na(x) & x != ""]); if (length(x)) paste(x, collapse = "|") else "" }
out <- data.frame(key = keys, SYMBOL = "", ENTREZID = "", stringsAsFactors = FALSE)
if (!is.null(found)) {
  found <- found[!is.na(found$SYMBOL), , drop = FALSE]
  for (column in columns) {
    value <- tapply(found[[column]], found[[key_type]], joined)
    hit <- match(out$key, names(value))
    out[[column]][!is.na(hit)] <- unname(value[hit[!is.na(hit)]])
  }
}
write.table(out, args[4], sep = "\t", quote = FALSE, row.names = FALSE)
message(args[1], " ", as.character(packageVersion(args[1])), ", ", key_type, ": ", sum(out$SYMBOL != ""), " of ",
        length(keys), " keys with a gene symbol")
