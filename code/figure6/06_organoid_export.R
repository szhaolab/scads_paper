#!/usr/bin/env Rscript
# Figure 6, step 6: small tables for panels d-f from the colon organoid CRISPRi Perturb-seq (pilot screen, untreated
# organoids, two 10x lanes). The Seurat object and the sceptre analysis are described in README.md
# (organoid_seurat.R, organoid_sceptre.R); this script only reads their results.
#
# Reads:  <seurat_rds>    Seurat object of the organoid cells (SCT assay, UMAP, 15 clusters)
#         <sceptre_rds>   sceptre object after run_discovery_analysis()
# Writes: <out_dir>/fig6d_cells.tsv.gz   group (Treatment: cells with a guide targeting the rs7553638 element;
#                                        Control: sceptre's control cells), RNF186 normalised expression
#                                        log(1 + 10^4 x UMI count / total UMIs), as in sceptre's plot
#         <out_dir>/fig6d_result.tsv     the sceptre discovery result for RNF186 and the element
#         <out_dir>/fig6ef_cells.tsv.gz  UMAP_1, UMAP_2, cluster, cell type, RNF186 (SCT log-normalised expression)
#
# Usage:  Rscript 06_organoid_export.R <seurat_rds> <sceptre_rds> <out_dir>
# Requires Seurat 4 and sceptre 0.10.
suppressPackageStartupMessages({ library(Seurat); library(sceptre); library(data.table) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 06_organoid_export.R <seurat_rds> <sceptre_rds> <out_dir>")
out_dir <- args[3]
GENE <- "RNF186"; TARGET <- "candidate_5"     # candidate_5: the two guides targeting the element containing rs7553638

## ---- panels e and f -----------------------------------------------------------------------------------------------------
comb <- readRDS(args[1])
cluster_type <- c("0" = "Transit Amplifying", "1" = "Cycling 1", "2" = "Stem 2", "3" = "Colonocytes 1",
                  "4" = "Colonocytes 2", "5" = "Colonocytes 3", "6" = "Transit Amplifying", "7" = "Cycling 2",
                  "8" = "Transit Amplifying", "9" = "Cycling 3", "10" = "Transit Amplifying", "11" = "Goblet",
                  "12" = "Stem 1", "13" = "Enteroendocrine", "14" = "Tuft")
um <- Embeddings(comb, "umap")
ef <- data.table(cell = rownames(um), UMAP_1 = um[, 1], UMAP_2 = um[, 2],
                 cluster = as.character(comb$seurat_clusters),
                 RNF186 = as.numeric(GetAssayData(comb, assay = "SCT", slot = "data")[GENE, rownames(um)]))
ef[, cell_type := cluster_type[cluster]]
cat(sprintf("organoid cells %d; %s > 0 in %.1f%%\n", nrow(ef), GENE, 100 * mean(ef$RNF186 > 0)))
print(ef[, .N, by = .(cluster, cell_type)][order(as.integer(cluster))])
fwrite(ef[, .(cell, UMAP_1 = round(UMAP_1, 4), UMAP_2 = round(UMAP_2, 4), cluster, cell_type, RNF186 = round(RNF186, 5))],
       file.path(out_dir, "fig6ef_cells.tsv.gz"), sep = "\t")
rm(comb); invisible(gc())

## ---- panel d (the quantities plotted by sceptre::plot_response_grna_target_pair()) ----------------------------------
so  <- readRDS(args[2])
use <- so@cells_in_use
y   <- as.numeric(sceptre:::get_response_matrix(so)[GENE, ])[use]
n   <- so@covariate_data_frame$response_n_umis[use]
expr <- log(1e4 * y / n + 1)
trt <- so@grna_assignments$grna_group_idxs[[TARGET]]
ctl <- if (so@control_group_complement) setdiff(seq_along(use), trt) else so@grna_assignments$all_nt_idxs
cat(sprintf("cells in use %d; treatment %d; control %d (control = %s)\n", length(use), length(trt), length(ctl),
            if (so@control_group_complement) "cells without a guide to the element" else "non-targeting guides"))
d <- data.table(group = rep(c("Treatment", "Control"), c(length(trt), length(ctl))), expr = round(c(expr[trt], expr[ctl]), 5))
fwrite(d, file.path(out_dir, "fig6d_cells.tsv.gz"), sep = "\t")
res <- as.data.table(so@discovery_result)[response_id == GENE & grna_target == TARGET]
res[, control_group := if (so@control_group_complement) "complement" else "non-targeting"]
print(res)
fwrite(res, file.path(out_dir, "fig6d_result.tsv"), sep = "\t")
