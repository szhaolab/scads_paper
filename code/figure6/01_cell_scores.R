#!/usr/bin/env Rscript
# Figure 6, step 1: SCADS cell scores for IBD in the colon epithelium (Hickey et al. 2023 scATAC-seq, 44,580 cells,
# K = 15 topics), from the run's fitted topic model and per-topic S-LDSC output (the scads() run, see README.md).
#
# The score of cell i is the weighted average of the topic enrichments, s_i = sum_k w_ik e_k with
# w_ik = l_ik a_k / sum_k l_ik a_k (l = topic loadings, a = number of peaks in the topic annotation). Its variance uses
# Sigma, the block-jackknife covariance of the S-LDSC enrichment estimates (ldsc_jackknife_cov(), from the delete values
# S-LDSC writes with --print-delete-vals). The cell-level test is one-sided (is the cell enriched?), and significance is
# BH FDR < 0.05 over all cells.
#
# Reads:  <run_dir>/scads_15Topics_results.rds        scads() result; $out1 is the fitted topic model (Lmat, Pmat)
#         <run_dir>/k<k>_output/results/IBD.*         S-LDSC output per topic (.results, .part_delete, .log)
#         The baseline-LD and frequency-file prefixes are read from the S-LDSC log, so they match the run.
# Writes: <out_file> (tab-separated, gzipped), one row per cell:
#         Cell_ID (sample_barcode, as in the Hickey et al. UMAP table), barcode (sample#barcode, as in the count matrix),
#         scads_score, z_cell, p_cell, fdr (BH over all cells)
#
# Usage:  Rscript 01_cell_scores.R <run_dir> <out_file>
#         e.g. Rscript 01_cell_scores.R runs/colon_IBD_K15 output/figure6/fig6_cell_scores.tsv.gz
# Requires scads >= 0.9.1 (remotes::install_github("szhaolab/scads")).
suppressPackageStartupMessages({ library(scads); library(data.table) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 01_cell_scores.R <run_dir> <out_file>")
run_dir <- args[1]; out_file <- args[2]
trait <- "IBD"

out1 <- readRDS(file.path(run_dir, "scads_15Topics_results.rds"))$out1
K <- ncol(out1$Lmat)

# reference prefixes used by the S-LDSC runs (second field of --ref-ld-chr is the baseline-LD model)
lg  <- readLines(file.path(run_dir, "k1_output", "results", paste0(trait, ".log")))
arg <- function(flag) sub(".* ", "", regmatches(lg, regexpr(paste0("--", flag, " \\S+"), lg))[1])
baseline_prefix <- strsplit(arg("ref-ld-chr"), ",")[[1]][2]
frq_prefix      <- arg("frqfile-chr")

jk <- ldsc_jackknife_cov(ldsc_res_dir = run_dir, trait = trait, nTopics = K,
                         baseline_prefix = baseline_prefix, frq_prefix = frq_prefix)
stopifnot(jk$pass)                                   # the jackknife reproduces S-LDSC's enrichment and SE

cs <- get_cs(topic_res = out1, ldsc_res_dir = run_dir, trait = trait, nTopics = K, Sigma = jk$Sigma,
             alternative = "greater",                # one-sided test (the default)
             baseline_prefix = baseline_prefix, frq_prefix = frq_prefix,   # topic size by 0.01 cM block coverage
             fdr_draws = 0)                          # significance below is BH FDR over cells, not the rank FDR
print(cs$topic_qc)

bc <- rownames(out1$Lmat)
cells <- data.table(Cell_ID = sub("#", "_", bc), barcode = bc, scads_score = cs$cs,
                    z_cell = as.numeric(cs$z_cell), p_cell = cs$p_cell)
cells[, fdr := p.adjust(p_cell, "BH")]
cat(sprintf("cells %d; score %.2f-%.2f; significant (BH FDR < 0.05) %d\n", nrow(cells),
            min(cells$scads_score), max(cells$scads_score), sum(cells$fdr < 0.05, na.rm = TRUE)))
fwrite(cells, out_file, sep = "\t")
