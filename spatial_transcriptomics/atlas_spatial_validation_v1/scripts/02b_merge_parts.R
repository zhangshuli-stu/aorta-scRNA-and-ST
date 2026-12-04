#!/usr/bin/env Rscript
# Join the parts of a split RCTD run (rctd/<ds>_<lev>_part<k>of<K>) into rctd/<ds>_<lev>, in the same
# file layout as an unsplit run, so 03_summarise_validation.R reads it unchanged.
# Usage: Rscript 02b_merge_parts.R <asv1 dir> <ds> <lev> <K>
args <- commandArgs(trailingOnly = TRUE)
asv <- args[[1]]; ds <- args[[2]]; lev <- args[[3]]; K <- as.integer(args[[4]])
suppressPackageStartupMessages(library(data.table))
rd <- function(f) fread(cmd = paste("gzip -dc", shQuote(f)))
dirs <- file.path(asv, "rctd", sprintf("%s_%s_part%dof%d", ds, lev, seq_len(K), K))
stopifnot(all(file.exists(file.path(dirs, "sessionInfo.txt"))))
out <- file.path(asv, "rctd", paste0(ds, "_", lev)); dir.create(out, showWarnings = FALSE)
for (f in c("weights_full.tsv.gz", "results_doublet.tsv.gz")) {
  p <- file.path(dirs, f); if (!all(file.exists(p))) next
  x <- rbindlist(lapply(p, rd), use.names = TRUE, fill = TRUE)
  stopifnot(!anyDuplicated(x$unit_id))
  fwrite(x, file.path(out, f), sep = "\t")
  message(f, ": ", nrow(x), " units")
}
file.copy(file.path(dirs[1], "label_map.tsv"), file.path(out, "label_map.tsv"), overwrite = TRUE)
fwrite(data.table(part = seq_len(K), dir = basename(dirs),
                  units = sapply(dirs, function(d) nrow(rd(file.path(d, "weights_full.tsv.gz"))))),
       file.path(out, "parts.tsv"), sep = "\t")
writeLines(c(sprintf("merged from %d parts", K), readLines(file.path(dirs[1], "sessionInfo.txt"))), file.path(out, "sessionInfo.txt"))
message("done")
