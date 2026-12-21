#!/usr/bin/env Rscript
# 06_rs7933433_insertions.R -- Figure 5d: Tn5 insertion sites around rs7933433 in the CD8+ CM T cells.
# Reads the fragments within 5 kb of rs7933433 (chr11:128,194,450, hg19) from each sample's fragment file of the
# hematopoiesis data (tabix-indexed <...>_<sample>.fragments.tsv.gz), keeps those of the 1,685 cells of
# fig5d_cd8cm_cells.tsv (04_variant_bins.R) and writes both Tn5 cut sites of each fragment (start + 1 of the 0-based
# start, and end). Check: the insertions inside the variant's peak equal the peak's reads in the count matrix.
# Writes <out dir>/fig5d_rs7933433_insertions.tsv (cell, pos).
# Usage: Rscript 06_rs7933433_insertions.R <fig5d_cd8cm_cells.tsv> <fig5c_variant_bins.tsv> <fragment file dir> <out dir>
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(Rsamtools) })
a <- commandArgs(TRUE); CELLS <- a[1]; VB <- a[2]; FR <- a[3]; OUT <- a[4]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SNP_BP <- 128194450
d5 <- fread(CELLS)
reg <- GRanges("chr11", IRanges(SNP_BP - 5000, SNP_BP + 5000))
ff <- list.files(FR, "fragments.tsv.gz$", full.names = TRUE)
ins <- rbindlist(lapply(unique(d5$sample), function(g) {
  f <- grep(paste0("_", g, ".fragments"), ff, value = TRUE, fixed = TRUE); stopifnot(length(f) == 1)
  v <- scanTabix(TabixFile(f), param = reg)[[1]]
  if (!length(v)) return(NULL)
  z <- tstrsplit(v, "\t"); fr <- data.table(start = as.integer(z[[2]]), end = as.integer(z[[3]]), barcode = z[[4]])
  fr <- fr[barcode %in% d5[sample == g, barcode]]
  fr[, cell := d5[sample == g][match(fr$barcode, barcode), cell]]
  rbind(fr[, .(cell, pos = start + 1L)], fr[, .(cell, pos = end)])          # Tn5 cut sites
}))
ins <- ins[pos >= start(reg) & pos <= end(reg)]
pk <- as.integer(strsplit(fread(VB)[SNP == "rs7933433"]$peak, "_")[[1]][2:3])
cat("samples", uniqueN(d5$sample), "; insertions within 5 kb", nrow(ins), "; in the peak", pk[1], "-", pk[2], ":",
    ins[pos >= pk[1] & pos <= pk[2], .N], "(count matrix reads:", fread(VB)[SNP == "rs7933433"]$reads, ")\n")
fwrite(ins, file.path(OUT, "fig5d_rs7933433_insertions.tsv"), sep = "\t")
