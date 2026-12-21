#!/usr/bin/env Rscript
# Figure 3, step 2 (panels d-h): the haematopoiesis scATAC-seq data of Granja et al. 2019 (Nat Biotechnol; GEO
# GSE139369), without the three unknown clusters (13_Unk, 14_Unk, 26_Unk): 33,819 cells in 23 cell types, 452,004
# peaks (hg19). The UMAP coordinates and cell-type labels (BioClassification) are those of the published object.
#
# Reads:  scATAC-Healthy-Hematopoiesis-191120.rds, cell x peak SummarizedExperiment (35,038 cells). Download:
#         https://jeffgranja.s3.amazonaws.com/MPAL-10x/Supplementary_Data/Healthy-Data/scATAC-Healthy-Hematopoiesis-191120.rds
# Writes: hema_counts.rds      peak x cell count matrix (452,004 x 33,819; peaks "chr_start_end"), input of steps 3, 4
#         hema_cells.tsv       cell, BioClassification, UMAP1, UMAP2
#
# Usage:  Rscript 02_prepare_hematopoiesis.R <scATAC-Healthy-Hematopoiesis-191120.rds> <out_dir>
suppressPackageStartupMessages({ library(SummarizedExperiment); library(data.table) })

args <- commandArgs(trailingOnly = TRUE)
se_file <- args[1]; out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

se <- readRDS(se_file)                                                  # 452,004 peaks x 35,038 cells
se <- se[, !se$BioClassification %in% c("13_Unk", "14_Unk", "26_Unk")]  # 33,819 cells
saveRDS(assay(se, "counts"), file.path(out_dir, "hema_counts.rds"))

fwrite(data.frame(cell = colnames(se), BioClassification = se$BioClassification, UMAP1 = se$UMAP1, UMAP2 = se$UMAP2),
       file.path(out_dir, "hema_cells.tsv"), sep = "\t")
