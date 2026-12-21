#!/usr/bin/env Rscript
# 06_collect.R -- the small processed files behind the Figure 2 page (output/figure2/).
#
# For each of the three simulation settings of Figure 2 it gathers
#   * the run shown in the figure (the setting's original simulated GWAS): per cell the UMAP coordinates, the generator
#     truth, the SCADS score and cell FDR, and the SCAVENGE TRS;
#   * the 20 further GWAS replicates of the setting (new phenotype seed, same scATAC-seq data and topic model): the
#     Spearman r and the AUC of the SCADS score and of the SCAVENGE TRS against the generator truth.
# AUC: the score as a classifier of the top 5% of cells by the generator truth (Mann-Whitney, average ranks for ties).
#
# Reads (cluster paths below):
#   <run>/umap_df.rds                                    UMAP of the simulated cells (simulator cell order)
#   <run>/finemapping/SCAVENGE_trs.txt                   SCAVENGE TRS of the original GWAS (Cell1..Cell7500)
#   <run>/ukb-s80.45/<tag>/phenores.RDS                  simulated causal variants (counted for the settings table)
#   <reps>/eval2/<setting>_<seed>.rds                    $truth: generator truth per cell (02_generator_truth.R)
#   <rule>/<setting>_original_scores.rds, <setting>_scores.rds
#                                                        SCADS score ($cs) and cell FDR ($fdr) of the version used
#                                                        (S-LDSC or fine-mapped topic enrichment; 03_scads_scores.R)
#   <rule>/<setting>_original.tsv, <setting>.tsv         per-run summaries written by 03_scads_scores.R (checks only)
#   <reps>/<setting>/rep<seed>/finemapping_L1/SCAVENGE_results.txt
#                                                        SCAVENGE TRS of each replicate (04_scavenge_one.sh)
# Writes (OUT):
#   fig2_cells.rds     data.frame, one row per cell and setting: setting, cell, UMAP1, UMAP2, truth, scads_score,
#                      scads_fdr, trs
#   fig2_runs.tsv      one row per run: setting, run ("original" or the replicate seed), shown (the run in the figure),
#                      scads_version, scads_n_sig, scads_r, scads_auc, scavenge_r, scavenge_auc
#   fig2_settings.tsv  simulation parameters of the three settings
# Usage: Rscript 06_collect.R [OUT]
suppressPackageStartupMessages(library(data.table))
OUT  <- c(commandArgs(TRUE), "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/scads_paper_build/figure2/output")[1]
Y    <- "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2"                 # simulation runs (read only)
REPS <- "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps"                # GWAS replicates, generator truth
RULE <- "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/split_annot/nobase/rule"  # SCADS scores (scads 0.9.1)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SET <- data.table(setting = 1:3, key_ = c("fig2a_c", "fig2d_f", "fig2g_i"), panels = c("a-c", "d-f", "g-i"),
                  run = c("simu5_20250330_k3_final4", "simu5_20250420_k3_final2", "simu5_20250508_final8"),
                  tag = c("1annot_qx", "1annot_qx", "2annot_qx"), causal_topics = c("k3", "k3", "k1, k3"),
                  pi_b = c(1e-3, 2.5e-4, 2.5e-4), pi_k = c(0.02, 5e-3, 2.5e-3), h2 = 0.5, phenotype_seed = c(12L, 48L, 48L))

sp   <- function(a, b) cor(a, b, method = "spearman")
auc5 <- function(score, truth, frac = 0.05) {               # top 5% of cells by the truth are the positives
  n <- length(score); k <- ceiling(frac * n); pos <- rank(-truth, ties.method = "first") <= k
  if (sd(score) == 0) return(0.5)
  r <- rank(score); (sum(r[pos]) - k * (k + 1) / 2) / (k * (n - k)) }
trs_vec <- function(f, n) {                                  # SCAVENGE names cells Cell1..CellN in simulator order
  d <- fread(f); pos <- as.integer(sub("^Cell", "", d$cell))
  stopifnot(!anyNA(pos), !anyDuplicated(pos), max(pos) <= n); v <- numeric(n); v[pos] <- d$TRS; v }
close_to <- function(a, b, tol = 1e-8) isTRUE(all(abs(a - b) < tol))

cells <- list(); runs <- list()
for (i in seq_len(nrow(SET))) {
  s <- SET$key_[i]; d <- file.path(Y, SET$run[i])
  ## run shown: the original GWAS of the setting
  ev  <- readRDS(file.path(REPS, "eval2", paste0(s, "_original.rds"))); truth <- ev$truth; n <- length(truth)
  sc  <- readRDS(file.path(RULE, paste0(s, "_original_scores.rds")))[["original"]]
  u   <- readRDS(file.path(d, "umap_df.rds")); stopifnot(nrow(u) == n, length(sc$cs) == n)
  trs <- trs_vec(file.path(d, "finemapping", "SCAVENGE_trs.txt"), n)
  if (sc$version == "sldsc") stopifnot(close_to(sc$cs, ev$peaks$score))   # S-LDSC version = the eval2 raw score
  o <- fread(file.path(RULE, paste0(s, "_original.tsv")))
  stopifnot(close_to(sp(sc$cs, truth), o$r), close_to(auc5(sc$cs, truth), o$auc), sum(sc$fdr < 0.05, na.rm = TRUE) == o$n_sig)
  cells[[s]] <- data.frame(setting = SET$setting[i], cell = seq_len(n), UMAP1 = u$UMAP1, UMAP2 = u$UMAP2, truth = truth,
                           scads_score = sc$cs, scads_fdr = sc$fdr, trs = trs)
  runs[[length(runs) + 1]] <- data.table(setting = SET$setting[i], run = "original", shown = TRUE, scads_version = sc$version,
    scads_n_sig = sum(sc$fdr < 0.05, na.rm = TRUE), scads_r = sp(sc$cs, truth), scads_auc = auc5(sc$cs, truth),
    scavenge_r = sp(trs, truth), scavenge_auc = auc5(trs, truth))
  ## 20 GWAS replicates
  rt <- fread(file.path(RULE, paste0(s, ".tsv")), colClasses = c(seed = "character")); stopifnot(nrow(rt) == 20)
  rs <- readRDS(file.path(RULE, paste0(s, "_scores.rds")))
  for (sd_ in rt$seed) {
    tr <- readRDS(file.path(REPS, "eval2", paste0(s, "_", sd_, ".rds")))$truth; x <- rs[[sd_]]
    tv <- trs_vec(file.path(REPS, s, paste0("rep", sd_), "finemapping_L1", "SCAVENGE_results.txt"), n)
    r1 <- rt[seed == sd_]; nsig <- sum(x$fdr < 0.05, na.rm = TRUE)
    stopifnot(x$version == r1$version, close_to(sp(x$cs, tr), r1$r), close_to(auc5(x$cs, tr), r1$auc), nsig == r1$n_sig)
    runs[[length(runs) + 1]] <- data.table(setting = SET$setting[i], run = sd_, shown = FALSE, scads_version = x$version,
      scads_n_sig = nsig, scads_r = sp(x$cs, tr), scads_auc = auc5(x$cs, tr),
      scavenge_r = if (sd(tv) > 0) sp(tv, tr) else 0, scavenge_auc = auc5(tv, tr))
  }
  ## number of simulated causal variants of the original GWAS
  ph <- readRDS(file.path(d, "ukb-s80.45", SET$tag[i], "phenores.RDS"))
  SET[i, causal_variants := length(unlist(lapply(ph$batch, function(b) unlist(b$id.cSNP.list))))]
}
cells <- do.call(rbind, cells); rownames(cells) <- NULL
runs  <- rbindlist(runs); runs[, scads_version := c(sldsc = "S-LDSC", finemap = "fine-mapped")[scads_version]]
SET[, fold := pi_k / pi_b]
## check, where it exists, against the per-run table of the simulation results of the paper (all settings)
RR <- "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/split_annot/nobase/rule_runs.tsv"
if (file.exists(RR)) {
  rr  <- fread(RR, colClasses = c(seed = "character"))
  chk <- merge(runs[shown == FALSE, .(set = SET$key_[setting], seed = run, scavenge_r, scavenge_auc)], rr[, .(set, seed, r_scav, auc_scav)],
               by = c("set", "seed"))
  stopifnot(nrow(chk) == 60, close_to(chk$scavenge_r, chk$r_scav), close_to(chk$scavenge_auc, chk$auc_scav)) }

saveRDS(cells, file.path(OUT, "fig2_cells.rds"))
fwrite(runs, file.path(OUT, "fig2_runs.tsv"), sep = "\t")
fwrite(SET[, .(setting, panels, causal_topics, pi_b, pi_k, fold, h2, causal_variants, phenotype_seed)],
       file.path(OUT, "fig2_settings.tsv"), sep = "\t")
options(width = 160); print(SET)
print(runs[, .(n = .N, shown_r = scads_r[shown], med_r = median(scads_r[!shown]), shown_auc = scads_auc[shown],
               med_auc = median(scads_auc[!shown]), switched = sum(scads_version[!shown] == "fine-mapped"),
               scav_shown_r = scavenge_r[shown], scav_med_r = median(scavenge_r[!shown]),
               scav_shown_auc = scavenge_auc[shown], scav_med_auc = median(scavenge_auc[!shown])), by = setting], digits = 3)
cat("written:", list.files(OUT), "\n")
