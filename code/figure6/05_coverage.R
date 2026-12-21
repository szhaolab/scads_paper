#!/usr/bin/env Rscript
# Figure 6, step 5: chromatin accessibility at rs1317209 and rs7553638 by SCADS score (lower part of panel c).
#
# Cells: the significant cells of the epithelial subset (step 2), split by score rank into three equal-sized bins.
# 1. Tn5 insertions over chr1:20,130,000-20,200,000 (hg19) from the 10x fragment files of Hickey et al. 2023. The fragments
#    are hg38 and the peaks, fine-mapping and S-LDSC are hg19, so the window is lifted hg19 -> hg38 to query the fragments
#    and every insertion (fragment start + 1 and end) is lifted back to hg19. Insertions in each variant's peak are checked
#    against the count matrix, cell by cell.
# 2. Cell-level association of accessibility with the score: for every fine-mapped variant with PIP > 0.3 that overlaps a
#    peak with at least 10 reads in these cells, a negative binomial regression of each cell's reads in the peak(s) on its
#    standardised score, with log library size (the cell's reads in the count matrix) as offset; BH FDR over the variants.
#
# Reads:  <count_matrix.rds>   colon epithelium peak-by-cell count matrix used by SCADS (hg19 peaks, columns sample#barcode)
#         <fragments_dir>      <sample>_atac_fragments.tsv.gz (+ .tbi), one per sample
#         <chain_dir>          hg19ToHg38.over.chain, hg38ToHg19.over.chain
#         <subset_cells>       step 2 output;  <cell_scores>  step 1 output (for the sample#barcode names)
#         <finemap_table>      SuSiE output over all loci (step 4)
# Writes: <out_dir>/fig6c_cells.tsv.gz        cell, CellType, score, bin (1-3), lib (reads in the count matrix)
#         <out_dir>/fig6c_insertions.tsv.gz   cell, pos (hg19) of every Tn5 insertion in the window
#         <out_dir>/fig6c_peaks.tsv           the peak containing each variant
#         <out_dir>/fig6c_celltest.tsv        cell-level test, one row per variant
#
# Usage:  Rscript 05_coverage.R <count_matrix.rds> <fragments_dir> <chain_dir> <fig6b_cells.tsv.gz> \
#                               <fig6_cell_scores.tsv.gz> <finemap_table.txt.gz> <out_dir>
suppressPackageStartupMessages({
  library(Matrix); library(data.table); library(GenomicRanges); library(MASS); library(parallel)
  library(Rsamtools); library(rtracklayer) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) stop("see the usage line in the header")
names(args) <- c("cm", "frag", "chain", "subset", "scores", "fm", "out")
SNPS   <- c(rs1317209 = 20140036, rs7553638 = 20198937)
WINDOW <- c(20130000, 20200000)
NC <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))
ch19to38 <- import.chain(file.path(args[["chain"]], "hg19ToHg38.over.chain"))
ch38to19 <- import.chain(file.path(args[["chain"]], "hg38ToHg19.over.chain"))

## ---- cells: significant subset cells, three equal-sized score bins ----------------------------------------------------
s  <- fread(args[["subset"]])[significant == TRUE]
bc <- fread(args[["scores"]])[, .(Cell_ID, barcode)]
d  <- merge(s, bc, by = "Cell_ID")[, .(cell = barcode, sample = sub("#.*", "", barcode), bc = sub(".*#", "", barcode),
                                      CellType, score = scads_score)]
d[, bin := cut(frank(score, ties.method = "first"), 3, labels = FALSE)]
d[, z := as.vector(scale(score))]

cm <- readRDS(args[["cm"]]); rownames(cm) <- gsub("[:\\-]", "_", rownames(cm))
ci <- match(d$cell, colnames(cm)); stopifnot(!anyNA(ci))
sub <- cm[, ci]; rm(cm); invisible(gc())
d[, lib := Matrix::colSums(sub)]
sp  <- do.call(rbind, strsplit(rownames(sub), "_"))
pgr <- GRanges(sp[, 1], IRanges(as.integer(sp[, 2]), as.integer(sp[, 3])))
tot <- Matrix::rowSums(sub)
yv  <- function(pks) as.vector(if (length(pks) == 1) sub[pks, ] else Matrix::colSums(sub[pks, , drop = FALSE]))
print(d[, .(cells = .N, score_min = min(score), score_max = max(score)), by = bin][order(bin)])

## ---- 1. Tn5 insertions over the window ----------------------------------------------------------------------------------
lift_pos <- function(pos, chain) {              # 1-bp positions on chr1; NA where a position does not map uniquely
  l <- liftOver(GRanges("chr1", IRanges(pos, pos)), chain)
  out <- rep(NA_integer_, length(pos)); ok <- elementNROWS(l) == 1
  out[ok] <- start(unlist(l[ok])); out }
w38 <- lift_pos(WINDOW, ch19to38); stopifnot(!anyNA(w38))
reg <- GRanges("chr1", IRanges(min(w38) - 2000, max(w38) + 2000))
ins <- rbindlist(mclapply(unique(d$sample), function(g) {
  f <- file.path(args[["frag"]], paste0(g, "_atac_fragments.tsv.gz"))
  v <- scanTabix(TabixFile(f), param = reg)[[1]]
  if (!length(v)) return(NULL)
  z <- tstrsplit(v, "\t"); fr <- data.table(start = as.integer(z[[2]]), end = as.integer(z[[3]]), bc = z[[4]])
  fr <- fr[bc %in% d[sample == g, bc]]
  if (!nrow(fr)) return(NULL)
  fr[, cell := paste0(g, "#", bc)]
  rbind(fr[, .(cell, pos38 = start + 1L)], fr[, .(cell, pos38 = end)])
}, mc.cores = NC))
ins[, pos := lift_pos(pos38, ch38to19)]
ins <- ins[!is.na(pos) & pos >= WINDOW[1] & pos <= WINDOW[2], .(cell, pos)]
cat(sprintf("insertions in the window: %d\n", nrow(ins)))

peaks <- rbindlist(lapply(names(SNPS), function(sn) {
  pk <- subjectHits(findOverlaps(GRanges("chr1", IRanges(SNPS[[sn]], SNPS[[sn]])), pgr)); stopifnot(length(pk) == 1)
  y  <- yv(pk); n <- ins[pos >= start(pgr)[pk] & pos <= end(pgr)[pk], .N, by = cell]
  n_ins <- n$N[match(d$cell, n$cell)]; n_ins[is.na(n_ins)] <- 0L
  cat(sprintf("%s: insertions in the peak %d, count-matrix reads %d, cells with equal counts %.1f%%\n",
              sn, sum(n_ins), sum(y), 100 * mean(n_ins == y)))
  data.table(snp = sn, bp = SNPS[[sn]], peak = rownames(sub)[pk], start = start(pgr)[pk], end = end(pgr)[pk]) }))

## ---- 2. cell-level test ---------------------------------------------------------------------------------------------------
fm <- fread(args[["fm"]])[, .(SNP = snp, CHR = chr, BP = pos, PIP = as.numeric(susie_pip))][order(-PIP)][!duplicated(SNP)]
loci <- fm[PIP > 0.3]
h  <- findOverlaps(GRanges(paste0("chr", loci$CHR), IRanges(loci$BP, loci$BP)), pgr)
vp <- data.table(SNP = loci$SNP[queryHits(h)], pk = subjectHits(h))
vd <- vp[, .(pks = list(pk), reads = sum(tot[pk])), by = SNP][reads >= 10]
off <- log(d$lib)
tests <- rbindlist(mclapply(seq_len(nrow(vd)), function(i) {
  y <- yv(vd$pks[[i]])
  f <- tryCatch(suppressWarnings(glm.nb(y ~ d$z + offset(off))), error = function(e) NULL)
  model <- "NB"
  if (is.null(f)) { f <- glm(y ~ d$z + offset(off), family = quasipoisson()); model <- "quasi-Poisson" }
  cf <- summary(f)$coefficients[2, ]
  data.table(SNP = vd$SNP[i], peak = paste(rownames(sub)[vd$pks[[i]]], collapse = ","), reads = vd$reads[i],
             beta = cf[[1]], se = cf[[2]], z = cf[[3]], p = 2 * pnorm(-abs(cf[[3]])), model = model)
}, mc.cores = NC))
tests[, fdr := p.adjust(p, "BH")]
tests <- merge(fm, tests, by = "SNP")[order(p)]
cat(sprintf("variants tested %d; FDR < 0.05: %d (%d positive, %d negative)\n", nrow(tests), sum(tests$fdr < 0.05),
            sum(tests$fdr < 0.05 & tests$z > 0), sum(tests$fdr < 0.05 & tests$z < 0)))
print(tests[SNP %in% names(SNPS)])

fwrite(d[, .(cell, CellType, score, bin, lib)], file.path(args[["out"]], "fig6c_cells.tsv.gz"), sep = "\t")
fwrite(ins, file.path(args[["out"]], "fig6c_insertions.tsv.gz"), sep = "\t")
fwrite(peaks, file.path(args[["out"]], "fig6c_peaks.tsv"), sep = "\t")
fwrite(tests, file.path(args[["out"]], "fig6c_celltest.tsv"), sep = "\t")
