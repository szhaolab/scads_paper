#!/usr/bin/env Rscript
# 03_scads_scores.R -- SCADS cell scores (scads 0.9.1) of the runs of one Figure 2 setting: the original GWAS (the run
# shown in the figure) or its 20 GWAS replicates.
#
# SCADS scores cells with the S-LDSC topic enrichments, or with the topic enrichments estimated from fine-mapped variants
# when those rank the top cells more reliably: select_enrichment() uses the fine-mapped version only if the S-LDSC rank
# FDR of the top 10% of cells exceeds 0.1 and the fine-mapped one is lower (5,000 draws, seed 1; S-LDSC is kept when
# fewer than 20 cells are significant). finemap_enrichment() estimates the fine-mapped version from the SuSiE PIPs
# (PIP >= 0.001; locus- and frequency-matched chance share; block jackknife) of the run's fine-mapping (04_scavenge_one.sh:
# L = 5 where it was run, otherwise L = 1; L = 1 for the original GWAS).
#
# Reads: <run>/scads_5Topics_results.rds (fitted topic model; topic size from the S-LDSC table), <run>/k<k>_annotations.bed
#        (topic annotations), 1000 Genomes reference files (LDSCORE), 02_generator_truth.R output (E, Sigma, truth) and
#        the fine-mapped variants (SCAVENGE_finemapped_input_ge0.001.txt: snp in column 4, PIP in column 5).
# Writes: OUT/<setting>.tsv or <setting>_original.tsv (one row per run: version used, rank FDR and number of significant
#         cells of each version, Spearman r and AUC of the score used against the generator truth, and the same for the
#         S-LDSC score) and OUT/<setting>_scores.rds or _original_scores.rds (per run: version, cs, cell FDR fdr).
# AUC: the score as a classifier of the top 5% of cells by the generator truth.
# Usage:  Rscript 03_scads_scores.R <setting: fig2a_c | fig2d_f | fig2g_i> <original | replicates> [OUT]
#         scads 0.9.1 is loaded from the source directory in SCADS_SRC if set, otherwise library(scads).
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); s <- a[1]; which_runs <- a[2]
Y    <- "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2"
REPS <- "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps"
OUT  <- if (length(a) > 2) a[3] else "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/split_annot/nobase/rule"
LDSC <- "/dartfs/rc/lab/S/Szhao/liyang/enrichment/LDSCORE/zenodo"
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))   # this script's folder
SEEDS <- file.path(HERE, "replicate_seeds.tsv")                                               # the 20 replicates per setting
if (nzchar(Sys.getenv("SCADS_SRC"))) devtools::load_all(Sys.getenv("SCADS_SRC"), quiet = TRUE) else library(scads)
stopifnot(utils::packageVersion("scads") >= "0.9.1")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

B <- c(fig2a_c = "simu5_20250330_k3_final4", fig2d_f = "simu5_20250420_k3_final2", fig2g_i = "simu5_20250508_final8")[[s]]
seeds <- if (which_runs == "original") "original" else
  as.character(fread(SEEDS, colClasses = c(seed = "character"))[setting_key == s]$seed)

rr <- readRDS(file.path(Y, B, "scads_5Topics_results.rds")); tr <- rr$out1; small <- rr$cs_res$ldsc_res_table$Prop._SNPs < .005; rm(rr)
W  <- sweep(as.matrix(tr$Lmat), 2, Matrix::colSums(tr$Pmat), "*"); W <- W / rowSums(W); rm(tr); invisible(gc())
beds <- read_topic_beds(file.path(Y, B), nTopics = 5)
ref  <- read_finemap_reference(ldscore_dir = LDSC)
auc5 <- function(score, tv, frac = 0.05) { n <- length(score); k <- ceiling(frac * n)
  pos <- rank(-tv, ties.method = "first") <= k; r <- rank(score); (sum(r[pos]) - k * (k + 1) / 2) / (k * (n - k)) }

rows <- list(); scores <- list()
for (sd in seeds) {
  ev <- readRDS(file.path(REPS, "eval2", sprintf("%s_%s.rds", s, sd))); truth <- ev$truth
  if (sd == "original") { Lv <- 1L; ff <- file.path(Y, B, "finemapping", "SCAVENGE_finemapped_input_ge0.001.txt") } else {
    rd <- file.path(REPS, s, paste0("rep", sd))
    Lv <- if (file.exists(file.path(rd, "finemapping_L5", "SCAVENGE_finemapped_input_ge0.001.txt"))) 5L else 1L
    ff <- file.path(rd, paste0("finemapping_L", Lv), "SCAVENGE_finemapped_input_ge0.001.txt") }
  fm  <- finemap_enrichment(fread(ff, header = FALSE, select = c(4, 5), col.names = c("snp", "pip")), beds, ref, verbose = FALSE)
  sel <- select_enrichment(list(enrichment = ev$E, Sigma = ev$Sigma, small = small), list(enrichment = fm$enrichment, Sigma = fm$Sigma),
                           W = W, small = small, gate = 0.1, n_draws = 5000, seed = 1, verbose = FALSE)
  v  <- sel$cells$cs; vs <- as.vector(W %*% ifelse(small | ev$E < 0, 1, ev$E))
  rows[[length(rows) + 1]] <- data.table(set = s, seed = sd, L = Lv, version = sel$version,
    rfdr_sldsc = sel$fdr_top10[["sldsc"]], rfdr_fm = sel$fdr_top10[["finemap"]], nsig_sldsc = sel$n_sig[["sldsc"]],
    nsig_fm = sel$n_sig[["finemap"]], n_sig = sum(sel$cells$fdr_cell < .05, na.rm = TRUE),
    r = cor(v, truth, method = "spearman"), auc = auc5(v, truth), r_sldsc = cor(vs, truth, method = "spearman"), auc_sldsc = auc5(vs, truth),
    e_fm = paste(signif(fm$enrichment, 4), collapse = ","))
  scores[[sd]] <- list(version = sel$version, cs = v, fdr = sel$cells$fdr_cell)
  cat(s, sd, "L", Lv, sel$version, sprintf("rank FDR S-LDSC %.3f / fine-mapped %.3f", sel$fdr_top10[["sldsc"]], sel$fdr_top10[["finemap"]]), "\n")
}
tag <- if (which_runs == "original") paste0(s, "_original") else s
fwrite(rbindlist(rows), file.path(OUT, paste0(tag, ".tsv")), sep = "\t"); saveRDS(scores, file.path(OUT, paste0(tag, "_scores.rds")))
