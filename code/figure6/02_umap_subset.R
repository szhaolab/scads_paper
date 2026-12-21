#!/usr/bin/env Rscript
# Figure 6, step 2: the colon epithelial cells of panels a and b. The cell scores of step 1 are joined by cell to the
# UMAP and cell-type labels published by Hickey et al. 2023 (Supplementary Data, sheet "4D - Colon Epi UMAP"), and the
# epithelial subset is kept: the 8 cell types of the enterocyte differentiation (Stem, TA1, TA2, CyclingTA 1 and 2,
# Immature Enterocytes, Enterocytes, Best4+ Enterocytes) inside the main UMAP body (UMAP1 in [-5, 8], UMAP2 in [-8, 11]).
#
# Reads:  <umap.xlsx>         Hickey et al. 2023 UMAP table (Cell_ID, UMAP_1, UMAP_2, CellType)
#         <cell_scores>       step 1 output
# Writes: <out_file> (tab-separated, gzipped), one row per subset cell:
#         Cell_ID, UMAP_1, UMAP_2, CellType, scads_score, fdr, significant (BH FDR < 0.05)
#
# Usage:  Rscript 02_umap_subset.R <umap.xlsx> <cell_scores.tsv.gz> <out_file>
suppressPackageStartupMessages({ library(data.table); library(readxl) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 02_umap_subset.R <umap.xlsx> <cell_scores.tsv.gz> <out_file>")
CT8 <- c("Best4+ Enterocytes", "CyclingTA 1", "CyclingTA 2", "Enterocytes", "Immature Enterocytes", "Stem", "TA1", "TA2")

um <- as.data.table(read_excel(args[1], sheet = "4D - Colon Epi UMAP"))
setnames(um, c("Cell_ID", "UMAP_1", "UMAP_2", "CellType"))
cs <- fread(args[2])
d  <- merge(um, cs[, .(Cell_ID, scads_score, fdr)], by = "Cell_ID")      # by cell
stopifnot(nrow(d) == nrow(cs))
d  <- d[CellType %in% CT8 & UMAP_1 >= -5 & UMAP_1 <= 8 & UMAP_2 >= -8 & UMAP_2 <= 11]
d[, significant := !is.na(fdr) & fdr < 0.05]
cat(sprintf("subset cells %d; significant %d (%.1f%%)\n", nrow(d), sum(d$significant), 100 * mean(d$significant)))
print(d[, .(cells = .N, significant = sum(significant), mean_score_significant = round(mean(scads_score[significant]), 2)),
        by = CellType][order(mean_score_significant)])
fwrite(d, args[3], sep = "\t")
