#!/usr/bin/env Rscript
# 05_umap.R -- UMAP of the simulated scATAC-seq cells, used for all panels of Figure 2 (the three settings share one
# simulated dataset and one UMAP).
# Seurat/Signac: the 13,000 most variable peaks, TF-IDF, LSI (SVD), UMAP on LSI dimensions 1-30 (30 neighbours,
# seed 24).
# Reads:  <run>/count_matrix_7KCx260KP_5T.rds (simulated counts; cells x peaks as written by code/simulate_scATAC.R,
#         or peaks x cells)
# Writes: <out> (data.frame with UMAP1, UMAP2; one row per cell, in simulator order)
# The figure uses the coordinates of the original run (umap_df.rds of each simulation run, read by 06_collect.R). A rerun
# of this script with Seurat 4.3.0.1, Signac 1.9.0 and uwot 0.1.16 gives the same groups of cells in a different
# arrangement.
# Usage:  Rscript 05_umap.R <count_matrix.rds> <out.rds>
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(Matrix) })
a <- commandArgs(TRUE)
cm <- readRDS(a[1]); if (nrow(cm) == 7500) cm <- Matrix::t(cm)              # peaks x cells
colnames(cm) <- paste0("cell_", seq_len(ncol(cm)))
set.seed(24)
so <- CreateSeuratObject(counts = cm, assay = "ATAC")
so <- FindVariableFeatures(so, nfeatures = 13000)
so <- RunTFIDF(so)
so <- RunSVD(so, reduction.name = "lsi", reduction.key = "LSI_")
so <- RunUMAP(so, reduction = "lsi", dims = 1:30, n.neighbors = 30, reduction.name = "umap", reduction.key = "UMAP_")
e  <- Embeddings(so, "umap")
saveRDS(data.frame(UMAP1 = e[, 1], UMAP2 = e[, 2]), a[2])
