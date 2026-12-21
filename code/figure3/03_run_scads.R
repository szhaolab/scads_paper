#!/usr/bin/env Rscript
# Figure 3, step 3: run SCADS (topic model, topic annotations, S-LDSC per topic) on one dataset with the monocyte
# count GWAS. Run once for the simulated data (K = 2 topics) and once for the haematopoiesis data (K = 25 topics).
#
# GWAS: monocyte count, UK Biobank (Vuckovic et al. 2020, Cell), N = 408,112, GWAS Catalog GCST90002393,
#       harmonised summary statistics:
#       https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002393/harmonised/
#       Cleaned here as for every trait in the paper: biallelic SNPs on chromosomes 1-22, one row per position,
#       z = beta / se, written as <out_dir>/Mono_count_sumstats.txt.gz.
# S-LDSC reference (hg19): 1000 Genomes Phase 3 EUR PLINK files, baseline-LD v2.2, allele frequencies, HapMap3 SNP
#       list and regression weights from https://zenodo.org/records/10515792 (see the scads README for the layout).
#
# Reads:  <count_matrix.rds>  peak x cell counts (step 1: sim_counts.rds; step 2: hema_counts.rds)
#         <gwas.tsv.gz>       GCST90002393 harmonised summary statistics
# Writes: <out_dir>/scads_<K>Topics_results.rds  list(out1 = fitted topic model, cs_res = cell scores)
#         <out_dir>/k<k>_output/results/Mono_count.{results,part_delete,log}   S-LDSC output per topic (step 5 input)
#
# Usage:  Rscript 03_run_scads.R <count_matrix.rds> <K> <gwas.tsv.gz> <out_dir> <ldscore_dir> <polyfun_dir> <ldsc_dir>
#         e.g. Rscript 03_run_scads.R hema_counts.rds 25 GCST90002393.h.tsv.gz runs/hema_K25 ~/LDSCORE ~/polyfun ~/ldsc
# The polyfun conda environment must be active (see the scads README). Topic fitting is stochastic, so a new run gives
# a similar but not identical topic model. The haematopoiesis run (452,004 peaks x 33,819 cells, K = 25) needs a
# compute node with ~200 GB of memory for the topic model; S-LDSC takes 1-2 h per topic.
suppressPackageStartupMessages({ library(scads); library(data.table); library(Matrix) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) stop("usage: Rscript 03_run_scads.R <counts.rds> <K> <gwas.tsv.gz> <out_dir> <ldscore_dir> <polyfun_dir> <ldsc_dir>")
counts_file <- args[1]; K <- as.integer(args[2]); gwas_file <- args[3]; out_dir <- args[4]
ldscore_dir <- args[5]; polyfun_dir <- args[6]; ldsc_dir <- args[7]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---- GWAS summary statistics -------------------------------------------------------------------------------
ss <- fread(gwas_file, select = c("chromosome", "base_pair_location", "beta", "standard_error",
                                  "effect_allele", "other_allele", "rsid", "p_value"))
setnames(ss, c("chr", "pos", "beta", "se", "a0", "a1", "snp", "pval"))
ss <- ss[!chr %in% c("X", "Y")][, chr := as.integer(chr)]
ss[, zscore := beta / se]
ss <- ss[!is.na(zscore)]
ss[, `:=`(a0 = toupper(substr(a0, 1, 1)), a1 = toupper(substr(a1, 1, 1)))]
ss <- ss[a0 %in% c("A", "C", "G", "T") & a1 %in% c("A", "C", "G", "T")]
setorder(ss, chr, pos)
ss <- ss[!duplicated(paste(chr, pos, sep = "_"))]
fwrite(ss, file.path(out_dir, "Mono_count_sumstats.txt.gz"), sep = "\t")

## ---- SCADS ------------------------------------------------------------------------------------------------
counts <- readRDS(counts_file)
counts <- counts[Matrix::rowSums(counts) > 0, ]                         # drop peaks with no reads

res <- scads(counts,
             nTopics          = K,
             n_s              = 1000,                                     # MCMC draws for the topic DE test
             n_c              = 8,
             baseline_method  = "average",                                # genome-wide average accessibility as baseline
             sumstats_dir     = out_dir,
             gwas_nsamps      = 408112,
             gwas_trait       = "Mono_count",
             outdir           = out_dir,
             polyfun_code_dir = polyfun_dir,
             ldsc_code_dir    = ldsc_dir,
             onekg_path       = file.path(ldscore_dir, "1000G_EUR_Phase3_plink", "1000G.EUR.QC."),
             baseline_dir     = file.path(ldscore_dir, "1000G_Phase3_baselineLD_v2.2_ldscores", "baselineLD."),
             frqfile_pref     = file.path(ldscore_dir, "1000G_Phase3_frq", "1000G.EUR.QC."),
             hm3_snps         = file.path(ldscore_dir, "hm3_no_MHC.list.txt"),
             weights_pref     = file.path(ldscore_dir, "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC."),
             genome           = "hg19")
saveRDS(res, file.path(out_dir, sprintf("scads_%dTopics_results.rds", K)))
