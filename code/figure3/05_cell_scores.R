#!/usr/bin/env Rscript
# Figure 3, step 5: SCADS cell scores and their standard errors for one run (simulated monocytes + B cells, K = 2;
# haematopoiesis, K = 25), from the run's fitted topic model and per-topic S-LDSC output (step 3).
#
# The score of cell i is the weighted average of the topic enrichments, s_i = sum_k w_ik e_k with
# w_ik = l_ik a_k / sum_k l_ik a_k (l = topic loadings, a = number of peaks in the topic annotation). Its variance is
# w_i' Sigma w_i, with Sigma the block-jackknife covariance of the S-LDSC enrichment estimates (ldsc_jackknife_cov(),
# from the delete values S-LDSC writes with --print-delete-vals).
#
# Reads:  <run_dir>/scads_<K>Topics_results.rds       scads() result; $out1 is the fitted topic model (Lmat, Pmat)
#         <run_dir>/k<k>_output/results/<trait>.*     S-LDSC output per topic (.results, .part_delete, .log)
#         The baseline-LD and frequency-file prefixes are read from the S-LDSC log, so they match the run.
# Writes: <out_prefix>_cell_scores.tsv   cell, scads_score, scads_se (SE of the score), z_cell and p_cell of get_cs()
#         <out_prefix>_topics.tsv        per topic: S-LDSC enrichment and SE, 0.01 cM block coverage, floored or not
#
# Usage:  Rscript 05_cell_scores.R <run_dir> <trait> <out_prefix>
#         e.g. Rscript 05_cell_scores.R runs/hema_K25 Mono_count fig3/hema
# Requires scads >= 0.9.1 (remotes::install_github("szhaolab/scads")).
suppressPackageStartupMessages(library(scads))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 05_cell_scores.R <run_dir> <trait> <out_prefix>")
run_dir <- args[1]; trait <- args[2]; out_prefix <- args[3]

res_file <- list.files(run_dir, pattern = "^scads_[0-9]+Topics_results\\.rds$", full.names = TRUE)[1]
out1 <- readRDS(res_file)$out1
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
             baseline_prefix = baseline_prefix, frq_prefix = frq_prefix,   # topic size by 0.01 cM block coverage
             fdr_draws = 0)                          # Figure 3 uses the score only, not the rank FDR

# variance of the score itself: w_i' Sigma w_i, with the normalised weights W (rows sum to 1)
W <- cs$cs_dat$W
var_score <- rowSums((W %*% cs$Sigma_used) * W)

cells <- data.frame(cell = rownames(out1$Lmat), scads_score = cs$cs, scads_se = sqrt(var_score),
                    z_cell = cs$z_cell, p_cell = cs$p_cell)
write.table(cells, paste0(out_prefix, "_cell_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

topics <- cs$topic_qc
topics$Enrichment_SE <- cs$ldsc_res_table$Enrichment_std_error
topics$n_peaks <- as.numeric(colSums(out1$Pmat))
write.table(topics, paste0(out_prefix, "_topics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("%s: %d cells, %d topics, %d floored; score %.1f-%.1f\n", basename(run_dir), nrow(cells), K,
            sum(topics$floored), min(cells$scads_score), max(cells$scads_score)))
