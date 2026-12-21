#!/usr/bin/env Rscript
# 00_cell_labels.R <se.rds> <out.tsv.gz>
#
# Cell labels of the hematopoiesis scATAC-seq data (Granja et al. 2019): one row per cell with the cell-type label
# (BioClassification, 23 cell types), the sample and the UMAP coordinates provided with the data. The input is the
# SummarizedExperiment scATAC-Healthy-Hematopoiesis-191120.rds from https://github.com/GreenleafLab/MPAL-Single-Cell-2019.
# The cell names are those of the count matrix given to scads() (01_run_scads_ibd.R), so 03_score_cells.R can match
# them to the rows of the topic model.
suppressPackageStartupMessages(library(SummarizedExperiment))
args <- commandArgs(TRUE)
if (length(args) < 2) stop("usage: 00_cell_labels.R <se.rds> <out.tsv.gz>")

se <- readRDS(args[1])
cd <- as.data.frame(colData(se))
out <- data.frame(cell = colnames(se), cell_type = cd$BioClassification, sample = cd$Group,
                  UMAP1 = cd$UMAP1, UMAP2 = cd$UMAP2, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(out$cell), !anyNA(out$cell_type))
data.table::fwrite(out, args[2], sep = "\t")
cat(nrow(out), "cells,", length(unique(out$cell_type)), "cell types ->", args[2], "\n")
