#!/usr/bin/env Rscript
# 03_score_cells.R <label>
#
# Cell-score step of SCADS for one Figure 4 trait (a row of traits.tsv), scads 0.9.1:
#   1. ldsc_jackknife_cov()       covariance of the 25 topic enrichments, rebuilt from the S-LDSC block-jackknife delete
#                                 values (accepted only if it reproduces the enrichments and SEs S-LDSC reports)
#   2. get_cs()                   cell scores and the one-sided cell-level test (alternative = "greater"); a topic with a
#                                 negative enrichment, or covering < 1.7% of the 0.01 cM blocks, is floored at 1;
#                                 BH FDR over all cells
#   3. cell_type_heterogeneity()  heterogeneity test in each cell type with at least 20 cells, BH FDR over cell types;
#                                 CompQuadForm gives the exact (Imhof) p-values
#   4. rank_fdr()                 rank FDR of the significant cells (FDR < 0.05; 5,000 draws, seed 1)
#
# Environment (as in 02_sldsc_task.sh):
#   IBD_RUN    output of 01_run_scads_ibd.R: the topic model (run_fastTopics_res.rds) and IBD's S-LDSC results
#   SLDSC_DIR  S-LDSC results of the other traits (02_sldsc_task.sh)
#   LDSC_REF   1000 Genomes reference folder (baseline-LD v2.2 and allele frequencies, for the jackknife)
#   CELLS      cell labels (00_cell_labels.R)
#   OUT_DIR    output folder
#   TRAITS     traits.tsv (default: next to this script)
#   SCADS_PATH optional: a scads source folder, loaded with devtools::load_all() instead of the installed package
# Writes to OUT_DIR: <label>_cells.rds (per cell: cell type, score, z, p, FDR), <label>_cs_res.rds (get_cs() output),
# <label>_jk.rds, <label>_hetero.csv, <label>_rank_fdr.tsv. About 3 minutes per trait.
stopifnot(requireNamespace("CompQuadForm", quietly = TRUE))
if (nzchar(Sys.getenv("SCADS_PATH"))) {
  devtools::load_all(Sys.getenv("SCADS_PATH"), quiet = TRUE)
} else suppressPackageStartupMessages(library(scads))
env <- function(x) { v <- Sys.getenv(x); if (!nzchar(v)) stop("set ", x); v }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
TRAITS  <- Sys.getenv("TRAITS", file.path(here, "traits.tsv"))
IBD_RUN <- env("IBD_RUN"); OUT_DIR <- env("OUT_DIR"); ref <- env("LDSC_REF")
BASELINE_PREFIX <- file.path(ref, "1000G_Phase3_baselineLD_v2.2_ldscores", "baselineLD.")
FRQ_PREFIX      <- file.path(ref, "1000G_Phase3_frq", "1000G.EUR.QC.")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

label <- commandArgs(TRUE)[1]
mf <- read.delim(TRAITS, stringsAsFactors = FALSE)
trait <- mf$trait[match(label, mf$label)]
if (is.na(trait)) stop("label not in traits.tsv: ", label)
run_dir <- if (label == "IBD") IBD_RUN else file.path(env("SLDSC_DIR"), label)
cat("scads", as.character(utils::packageVersion("scads")), " label", label, " trait", trait, " S-LDSC", run_dir, "\n")

## topic model shared by all traits, and the cell labels in its row order
tm <- readRDS(file.path(IBD_RUN, "run_fastTopics_res.rds"))
topic_res <- if (!is.null(tm$Pmat)) tm else tm$out1
rm(tm); invisible(gc())
K <- ncol(topic_res$Pmat); stopifnot(K == 25)
cells <- read.delim(env("CELLS"), stringsAsFactors = FALSE)
cells <- cells[match(rownames(topic_res$Lmat), cells$cell), ]
stopifnot(!anyNA(cells$cell))

## 1. covariance of the topic enrichments
jk <- ldsc_jackknife_cov(ldsc_res_dir = run_dir, trait = trait, nTopics = K,
                         baseline_prefix = BASELINE_PREFIX, frq_prefix = FRQ_PREFIX)
stopifnot(isTRUE(jk$pass))
saveRDS(jk, file.path(OUT_DIR, paste0(label, "_jk.rds")))

## 2. cell scores and the one-sided cell-level test
cs_res <- get_cs(topic_res = topic_res, ldsc_res_dir = run_dir, trait = trait, nTopics = K, Sigma = jk$Sigma,
                 alternative = "greater", baseline_prefix = BASELINE_PREFIX, frq_prefix = FRQ_PREFIX,
                 fdr_draws = 0)
stopifnot(length(cs_res$p_cell) == nrow(cells))
saveRDS(cs_res, file.path(OUT_DIR, paste0(label, "_cs_res.rds")))
out <- data.frame(cell = cells$cell, cell_type = cells$cell_type, cs = cs_res$cs, z = as.numeric(cs_res$z_cell),
                  p = cs_res$p_cell, fdr = p.adjust(cs_res$p_cell, method = "BH"), stringsAsFactors = FALSE)
saveRDS(out, file.path(OUT_DIR, paste0(label, "_cells.rds")))
cat("significant cells (FDR < 0.05):", sum(out$fdr < 0.05, na.rm = TRUE), "of", nrow(out), "\n")

## 3. heterogeneity within cell types
het <- cell_type_heterogeneity(topic_res = topic_res, enrichment = as.numeric(jk$enrichment), Sigma = jk$Sigma,
                               groups = cells$cell_type)
write.csv(het, file.path(OUT_DIR, paste0(label, "_hetero.csv")), row.names = FALSE)
cat("heterogeneous cell types (FDR < 0.05):", sum(het$fdr < 0.05), "of", nrow(het), "\n")

## 4. rank FDR of the significant cells
small <- cs_res$topic_qc$small & cs_res$topic_qc$floored
rf <- rank_fdr(cs_res$cs_dat$W, cs_res$ldsc_res_table$Enrichment, jk$Sigma, small = small, n_draws = 5000, seed = 1)
write.table(data.frame(label = label, n_sig = rf$n_sig, fdr_top10 = rf$fdr_top10, mean_fdr = rf$mean_fdr,
                       n_floored = sum(cs_res$topic_qc$floored)),
            file.path(OUT_DIR, paste0(label, "_rank_fdr.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("rank FDR, top 10% of significant cells:", round(rf$fdr_top10, 4), "\n")
