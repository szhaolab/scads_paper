#!/usr/bin/env Rscript
# 02_cell_scores.R -- Figure 5a,b: SCADS cell scores for IBD in the hematopoiesis scATAC-seq data.
# Takes the topic model (K = 25) and the per-topic S-LDSC results of the SCADS run (01_scads_workflow/) and scores every
# cell with scads::get_cs(): the raw S-LDSC topic enrichments, the block-jackknife covariance of the 25 enrichment estimates
# (from the S-LDSC delete values) and the one-sided test (alternative = "greater"); BH FDR over all cells. The baseline and
# allele-frequency prefixes are read from the run's S-LDSC log. Cell annotations (UMAP coordinates, cell type, sample and
# barcode) come from the colData of the hematopoiesis SummarizedExperiment that the run started from.
# Writes <out dir>/fig5ab_cells.rds: list(cells = one row per cell, L_cd8cm = topic loadings of the 24_CD8.CM cells).
# Usage: Rscript 02_cell_scores.R <SCADS run dir> <hematopoiesis SummarizedExperiment .rds> <out dir>
suppressPackageStartupMessages({ library(scads); library(data.table); library(SummarizedExperiment) })
a <- commandArgs(TRUE); RUN <- a[1]; SE <- a[2]; OUT <- a[3]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
trait <- "IBD"; K <- 25

## baseline and frequency prefixes from the S-LDSC log (second --ref-ld-chr entry = baseline; --frqfile-chr)
lg <- readLines(file.path(RUN, "k1_output", "results", paste0(trait, ".log")))
arg <- function(flag) sub(" *\\\\$", "", sub(paste0("^", flag, " +"), "", grep(paste0("^", flag, " "), lg, value = TRUE)[1]))
BASELINE_PREFIX <- strsplit(arg("--ref-ld-chr"), ",")[[1]][2]
FRQ_PREFIX <- arg("--frqfile-chr")

res <- readRDS(file.path(RUN, sprintf("scads_%dTopics_results.rds", K)))
out1 <- res$out1; rm(res); invisible(gc())                  # topic model: Pmat (peaks x topics), Lmat (cells x topics)

jk <- ldsc_jackknife_cov(ldsc_res_dir = RUN, trait = trait, nTopics = K, baseline_prefix = BASELINE_PREFIX,
                         frq_prefix = FRQ_PREFIX)
cs_res <- get_cs(topic_res = out1, ldsc_res_dir = RUN, trait = trait, nTopics = K, Sigma = jk$Sigma, alternative = "greater",
                 baseline_prefix = BASELINE_PREFIX, frq_prefix = FRQ_PREFIX, fdr_draws = 0)
fdr <- p.adjust(cs_res$p_cell, "BH")
cat("cells", length(cs_res$cs), "; significant (FDR < 0.05)", sum(fdr < 0.05), "; topics floored",
    sum(cs_res$topic_qc$floored, na.rm = TRUE), "\n")

## cell annotations, in the order of the topic-model cells
cd <- as.data.frame(colData(readRDS(SE)))
id <- rownames(out1$Lmat); stopifnot(all(id %in% rownames(cd)))
cd <- cd[id, ]
cells <- data.table(Cell_ID = id, sample = cd$Group, barcode = cd$Barcode, UMAP1 = cd$UMAP1, UMAP2 = cd$UMAP2,
                    BioClassification = as.character(cd$BioClassification), cs = cs_res$cs, fdr = fdr)
cd8 <- cells$BioClassification == "24_CD8.CM"
L <- as.matrix(out1$Lmat)[cd8, , drop = FALSE]; colnames(L) <- paste0("k", seq_len(ncol(L)))
saveRDS(list(cells = cells, L_cd8cm = L), file.path(OUT, "fig5ab_cells.rds"))
cat("24_CD8.CM cells:", sum(cd8), "; in the inset window:",
    sum(cd8 & cells$UMAP1 >= 7 & cells$UMAP1 <= 15 & cells$UMAP2 >= -2 & cells$UMAP2 <= 4), "\n")
