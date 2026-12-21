#!/usr/bin/env Rscript
# 04_variant_bins.R -- Figure 5c,d: accessibility of fine-mapped IBD variants across SCADS score bins of CD8+ CM T cells.
# Cells: the 1,685 24_CD8.CM cells in the UMAP window of panel a (UMAP1 7 to 15, UMAP2 -2 to 4), split by SCADS score into
# five equal-sized bins (dplyr::ntile). Variants: fine-mapped variants (03_finemapping/, largest PIP per SNP) with PIP > 0.3
# that lie in a peak with at least 10 reads in these cells. For each variant and bin, CPM = reads of the variant's peak per
# million reads in peaks of the bin; r = Pearson correlation of the five CPMs with the bin order 1-5. Variants with
# CPM >= 5 in at least two bins (cpm_filter) and |r| > 0.8 are selected for panel c.
# Writes to <out dir>:
#   fig5c_variant_bins.tsv   one row per tested variant: peak, reads, CPM per bin, cpm_filter, r, selected
#   fig5d_cd8cm_cells.tsv    the 1,685 cells: sample, barcode, score, lib (reads in peaks)
# Usage: Rscript 04_variant_bins.R <fig5ab_cells.rds> <SCADS run count matrix .rds> <SuSiE output .txt.gz> <out dir>
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(GenomicRanges); library(dplyr) })
a <- commandArgs(TRUE); CELLS <- a[1]; CM <- a[2]; FM <- a[3]; OUT <- a[4]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## cells and score bins
ab <- readRDS(CELLS)$cells
w <- ab[BioClassification == "24_CD8.CM" & UMAP1 >= 7 & UMAP1 <= 15 & UMAP2 >= -2 & UMAP2 <= 4]
score <- w$cs; bins <- ntile(score, 5)

## peak reads of these cells; lib = reads in peaks per cell
cm <- readRDS(CM); rownames(cm) <- gsub("[:\\-]", "_", rownames(cm))
ci <- match(w$Cell_ID, colnames(cm)); stopifnot(!anyNA(ci))
lib <- colSums(cm)[ci]; sub <- cm[, ci]; rm(cm); invisible(gc()); tot <- Matrix::rowSums(sub)
sp <- do.call(rbind, strsplit(rownames(sub), "_"))
pgr <- GRanges(sp[, 1], IRanges(as.integer(sp[, 2]), as.integer(sp[, 3])))

## fine-mapped variants with PIP > 0.3 in a peak with >= 10 reads
fm <- fread(FM)[, .(SNP = snp, CHR = chr, BP = pos, PIP = as.numeric(susie_pip))][order(-PIP)][!duplicated(SNP)]
loci <- fm[PIP > 0.3]
h <- findOverlaps(GRanges(paste0("chr", loci$CHR), IRanges(loci$BP, loci$BP)), pgr)
vp <- data.table(SNP = loci$SNP[queryHits(h)], pk = subjectHits(h))
vd <- vp[, .(pks = list(pk), reads = sum(tot[pk])), by = SNP][reads >= 10]
cat("cells", length(score), "; fine-mapped variants with PIP > 0.3:", nrow(loci), "; in a peak with >= 10 reads:", nrow(vd), "\n")

## CPM per bin and correlation with the bin order
binlib <- tapply(lib, bins, sum)
res <- rbindlist(lapply(seq_len(nrow(vd)), function(i) {
  pk <- vd$pks[[i]]
  y <- as.vector(if (length(pk) == 1) sub[pk, ] else Matrix::colSums(sub[pk, , drop = FALSE]))
  cpm <- as.numeric(tapply(y, bins, sum) / binlib * 1e6)
  data.table(SNP = vd$SNP[i], peak = paste(rownames(sub)[pk], collapse = ";"), reads = vd$reads[i],
             cpm_bin1 = cpm[1], cpm_bin2 = cpm[2], cpm_bin3 = cpm[3], cpm_bin4 = cpm[4], cpm_bin5 = cpm[5],
             cpm_filter = sum(cpm >= 5) >= 2, r = cor(1:5, cpm))
}))
res <- merge(fm, res, by = "SNP")[, selected := cpm_filter & abs(r) > 0.8]
setorder(res, -r)
cat("CPM filter passed:", sum(res$cpm_filter), "; selected (|r| > 0.8):", sum(res$selected),
    "(", sum(res$selected & res$r > 0), "positive,", sum(res$selected & res$r < 0), "negative )\n")
print(res[selected == TRUE, .(SNP, CHR, BP, PIP = round(PIP, 3), r = round(r, 3))])
fwrite(res, file.path(OUT, "fig5c_variant_bins.tsv"), sep = "\t")
fwrite(data.table(cell = w$Cell_ID, sample = w$sample, barcode = w$barcode, score = score, lib = as.numeric(lib)),
       file.path(OUT, "fig5d_cd8cm_cells.tsv"), sep = "\t")
