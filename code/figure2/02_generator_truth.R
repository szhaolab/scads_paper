#!/usr/bin/env Rscript
# 02_generator_truth.R -- the true per-cell score of one simulated GWAS (the original GWAS of a setting or one of its
# replicates), and the S-LDSC topic enrichments with their block-jackknife covariance that SCADS scores cells with.
#
# Generator truth of cell i:  t_i = sum_k L_ik a_k e_k / sum_k L_ik a_k   (the same form as the SCADS score)
#   L_ik  simulated topic proportion of cell i (simulator)
#   a_k   expected number of SNPs in the open chromatin of topic k: sum_j F_jk m_j, F = simulated topic-peak
#         accessibility, m_j = UK Biobank SNPs in peak j (peaks lifted hg38 -> hg19)
#   e_k   realised per-SNP heritability enrichment of the simulated causal effects in topic k:
#         (sum_j F_jk h_j / a_k) / (sum of beta^2 / number of SNPs), h_j = sum of beta^2 of the causal SNPs in peak j
# S-LDSC: topic enrichments E (one S-LDSC run per topic, baselineLD v2.2) and their covariance Sigma, rebuilt from the
#   block-jackknife delete values of the topic and baseline coefficients (as scads::ldsc_jackknife_cov()).
# SCADS score with the S-LDSC enrichments: cs_i = sum_k W_ik e_k, W = topic loadings x peaks per topic, row-normalised;
#   topics with < 0.5% of SNPs or a negative estimate are set to 1; one-sided z test, BH FDR < 0.05.
#
# Reads: <run>/sim_scATAC_7KCx260KP_5T.RData (L, accessibility_probs), <run>/SE_7KCx260KP_5T.rds (peaks),
#        <run>/scads_5Topics_results.rds (fitted topic model), <gwas>/ukb-s80.45/*/phenores.RDS (causal effects),
#        <gwas>/k<k>_output/results/<trait>.{results,log,part_delete} (S-LDSC per topic), the baseline LD annotations
#        and frequency files named in the S-LDSC log, UK Biobank .pvar files, hg38 -> hg19 liftOver chain.
#        <run> is the setting's simulation run; <gwas> is <run> for the original GWAS, or the replicate directory.
# Writes: OUT/<setting>_<seed>.rds = list(setting, seed, n, E, Sigma, small, e_true, truth,
#                                         peaks = list(score, sig, n_sig))
# Usage:  Rscript 02_generator_truth.R <setting: fig2a_c | fig2d_f | fig2g_i> <seed | original> [OUT]
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer); library(SummarizedExperiment) })
a <- commandArgs(TRUE); setting <- a[1]; seed <- a[2]
Y     <- "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2"                    # simulation runs
REPS  <- "/dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps"                   # GWAS replicates (01_gwas_replicate.sh)
OUT   <- if (length(a) > 2) a[3] else file.path(REPS, "eval2")
CHAIN <- "/dartfs/rc/lab/S/Szhao/liyang/liftover/hg38ToHg19.over.chain"
PVAR  <- "/dartfs/rc/lab/S/Szhao/UKBiobank/genotype/ukb_pgen_s80.45/ukb_chr%d_s80.45.pvar"
RUN   <- list(fig2a_c = c("simu5_20250330_k3_final4", "SIM_causal_k3"),             # Setting 1
              fig2d_f = c("simu5_20250420_k3_final2", "SIM_causal_k3"),             # Setting 2
              fig2g_i = c("simu5_20250508_final8", "SIM_causal_k1k3"))              # Setting 3
d <- file.path(Y, RUN[[setting]][1]); trait <- RUN[[setting]][2]
R <- if (seed == "original") d else file.path(REPS, setting, paste0("rep", seed))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## generator truth
e0 <- new.env(); load(file.path(d, "sim_scATAC_7KCx260KP_5T.RData"), envir = e0); Lt <- e0$L; Fm <- e0$accessibility_probs; rm(e0)
pk <- rowRanges(readRDS(file.path(d, "SE_7KCx260KP_5T.rds"))); lo <- liftOver(pk, import.chain(CHAIN))
ul <- unlist(lo); grp <- rep(seq_along(lo), lengths(lo)); first <- !duplicated(grp); pk19 <- ul[first]; idx <- grp[first]
pv <- rbindlist(lapply(1:22, function(ch) fread(sprintf(PVAR, ch), select = 1:3, col.names = c("chr", "pos", "id"))))
snp <- GRanges(paste0("chr", pv$chr), IRanges(pv$pos, width = 1)); M <- nrow(pv)
ph <- readRDS(Sys.glob(file.path(R, "ukb-s80.45", "*", "phenores.RDS"))[1])
cs <- rbindlist(lapply(ph$batch, function(b) data.table(id = unlist(b$id.cSNP.list), beta = b$beta.all)))
b2 <- setNames(numeric(M), pv$id); b2[cs$id] <- cs$beta^2; H <- sum(b2); ov <- findOverlaps(snp, pk19)
m <- h <- numeric(nrow(Fm)); m[idx] <- tabulate(subjectHits(ov), nbins = length(pk19))
hj <- as.vector(tapply(b2[queryHits(ov)], factor(subjectHits(ov), levels = seq_along(pk19)), sum)); hj[is.na(hj)] <- 0; h[idx] <- hj
ak <- colSums(Fm * m); ek <- (colSums(Fm * h) / ak) / (H / M); truth <- as.vector((Lt %*% (ak * ek)) / (Lt %*% ak))

## S-LDSC topic enrichments and block-jackknife covariance (topic annotations of the setting's run)
lg <- readLines(file.path(R, "k1_output", "results", paste0(trait, ".log")))
getarg <- function(f) { m <- regmatches(lg, regexpr(paste0("--", f, " \\S+"), lg)); if (length(m)) sub(".* ", "", m[1]) else NA }
base <- strsplit(getarg("ref-ld-chr"), ",")[[1]][2]; frq <- getarg("frqfile-chr"); K <- 5
res <- lapply(1:K, function(k) read.table(file.path(R, paste0("k", k, "_output"), "results", paste0(trait, ".results")), header = TRUE, sep = "\t", check.names = FALSE))
nA <- nrow(res[[1]]); OVb <- matrix(0, K, nA); Mbase <- numeric(nA - 1); Mfoc <- numeric(K)
for (chr in 1:22) { b <- fread(paste0(base, chr, ".annot.gz"), showProgress = FALSE)
  q <- fread(paste0(frq, chr, ".frq"), showProgress = FALSE); maf <- q$MAF[match(b$SNP, q$SNP)]; keep <- !is.na(maf) & maf >= .05 & maf <= .5
  bm <- as.matrix(b[, -(1:4)])[keep, , drop = FALSE]; rm(b); Mbase <- Mbase + colSums(bm)
  A <- sapply(1:K, function(k) as.numeric(fread(file.path(d, paste0("k", k, "_output"), "annotations", trait, paste0(trait, ".", chr, ".annot.gz")), showProgress = FALSE)[[1]])[keep])
  Mfoc <- Mfoc + colSums(A); for (k in 1:K) OVb[k, ] <- OVb[k, ] + c(sum(A[, k]), as.vector(crossprod(A[, k], bm))); rm(bm, A); gc(verbose = FALSE) }
Mtot <- Mbase[1]; Eb <- NULL
for (k in 1:K) { p1 <- res[[k]]$`Prop._SNPs`[1]; dv <- as.matrix(read.table(file.path(R, paste0("k", k, "_output"), "results", paste0(trait, ".part_delete"))))
  Eb <- cbind(Eb, as.vector(dv %*% (OVb[k, ] / Mtot)) / as.vector(dv %*% (c(Mfoc[k], Mbase) / Mtot)) / p1) }
nb <- nrow(Eb); S <- (nb - 1) / nb * crossprod(sweep(Eb, 2, colMeans(Eb)))
em <- sapply(res, function(r) r$Enrichment[1]); small <- sapply(res, function(r) r$`Prop._SNPs`[1]) < .005

## SCADS score with the S-LDSC enrichments, one-sided test, BH FDR
fl <- function(e) ifelse(small | e < 0, 1, e)
tr <- readRDS(file.path(d, "scads_5Topics_results.rds"))$out1; Sf <- S; Sf[small | em < 0, ] <- 0; Sf[, small | em < 0] <- 0
W  <- sweep(tr$Lmat, 2, colSums(tr$Pmat), "*"); W <- W / rowSums(W)
c0 <- as.vector(W %*% fl(em)); z0 <- (c0 - 1) / sqrt(pmax(rowSums((W %*% Sf) * W), 1e-12)); sig <- p.adjust(pnorm(-z0), "BH") < .05

out <- list(setting = setting, seed = seed, n = nrow(tr$Lmat), E = em, Sigma = S, small = small, e_true = ek, truth = truth,
            peaks = list(score = c0, sig = sig, n_sig = sum(sig)))
saveRDS(out, file.path(OUT, paste0(setting, "_", seed, ".rds")))
cat(sprintf("%s %s: true topic enrichment %s | S-LDSC %s | %d of %d cells significant | Spearman r with the truth %.3f\n", setting, seed,
            paste(round(ek, 2), collapse = ", "), paste(round(em, 2), collapse = ", "), sum(sig), length(sig), cor(c0, truth, method = "spearman")))
