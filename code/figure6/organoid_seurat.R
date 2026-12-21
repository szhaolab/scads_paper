#!/usr/bin/env Rscript
# Organoid CRISPRi Perturb-seq (panels d-f), part 1: the Seurat object. Two 10x lanes of untreated colon organoid cells
# (gene expression + CRISPR guide capture, Cell Ranger per-sample filtered matrices) are merged; cells pass QC with
# 200-8,000 detected genes, more than 500 UMIs and less than 15% mitochondrial reads, and at least one guide UMI.
# SCTransform (regressing the mitochondrial fraction), PCA, a 30-PC neighbour graph, Louvain clustering at resolution
# 0.47 (15 clusters) and UMAP on 30 PCs. Clusters were labelled from marker-gene dot plots (see 06_organoid_export.R).
#
# Usage:  Rscript organoid_seurat.R <lane_A_matrix_dir> <lane_B_matrix_dir> <out.rds>
# Run with R 4.3.2 and Seurat 4.3.0.1.
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript organoid_seurat.R <lane_A_matrix_dir> <lane_B_matrix_dir> <out.rds>")
a <- Read10X(args[1]); b <- Read10X(args[2])

ra <- CreateSeuratObject(counts = a[["Gene Expression"]], project = "NT_A"); ra$batch <- "NT_A"
rb <- CreateSeuratObject(counts = b[["Gene Expression"]], project = "NT_B"); rb$batch <- "NT_B"
rna <- merge(ra, y = rb, add.cell.ids = c("NT_A", "NT_B"))
rna[["percent.mt"]] <- PercentageFeatureSet(rna, pattern = "^MT-")
rna <- subset(rna, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & nCount_RNA > 500 & percent.mt < 15)

guides <- cbind(`colnames<-`(a[["CRISPR Guide Capture"]], paste0("NT_A_", colnames(a[["CRISPR Guide Capture"]]))),
                `colnames<-`(b[["CRISPR Guide Capture"]], paste0("NT_B_", colnames(b[["CRISPR Guide Capture"]]))))
rna[["gRNA"]] <- CreateAssayObject(counts = guides[, colnames(rna)])
rna <- rna[, Matrix::colSums(GetAssayData(rna, assay = "gRNA")) >= 1]       # cells with at least one guide UMI

rna <- SCTransform(rna, vars.to.regress = "percent.mt")
rna <- RunPCA(rna)
rna <- FindNeighbors(rna, dims = 1:30)
rna <- FindClusters(rna, resolution = 0.47)                                   # 15 clusters
rna <- RunUMAP(rna, dims = 1:30)
saveRDS(rna, args[3])
