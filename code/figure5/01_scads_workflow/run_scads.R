#!/usr/bin/env Rscript
############################################################
# run_scads.R -- SCADS workflow step 3: scads::scads() end to end (topic model, topic peaks, S-LDSC per topic, cell scores);
# called by the Snakefile in this folder. Figure 5 uses its topic model and S-LDSC results; the cell scores are
# recomputed by ../02_cell_scores.R.
#
# Usage:
#   run_scads.R \
#     <count_matrix.rds> \
#     <n_topics> \
#     <n_mcmc_sims> \
#     <n_cores> \
#     <baseline_method> \
#     <baseline_ct> \
#     <baseline_peaks.bed> \
#     <sumstats_dir> \
#     <gwas_n_samples> \
#     <trait> \
#     <output_dir> \
#     <polyfun_code_dir> \
#     <ldsc_code_dir> \
#     <1kg_plink_prefix> \
#     <baselineLD_prefix> \
#     <frqfile_prefix> \
#     <hm3_snp_list> \
#     [<continuous_topic_annot>]
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(RhpcBLASctl)
  library(RcppParallel)
  library(Matrix)
  library(devtools)
  library(fastTopics)          # scads depends on fastTopics
  library(SummarizedExperiment)
})

args <- commandArgs(trailingOnly = TRUE)

# we expect 17 required + 1 optional = 18 args
if (length(args) < 17) {
  cat("
Usage: run_scads.R 
  count_matrix.rds 
  n_topics 
  n_mcmc_sims 
  n_cores 
  baseline_method 
  baseline_ct
  baseline_peaks.bed 
  sumstats_dir 
  gwas_n_samples 
  trait 
  output_dir 
  polyfun_code_dir 
  ldsc_code_dir 
  1kg_plink_prefix 
  baselineLD_prefix 
  frqfile_prefix 
  hm3_snp_list 
  weights_pref
  [continuous_topic_annot]\n\n")
  stop("Insufficient arguments.")
}

# assign them in order
cm_file     <- args[1]
n_topics    <- as.integer(args[2])
n_sims      <- as.integer(args[3])
n_cores     <- as.integer(args[4])
bl_method   <- args[5]
bl_ct <- args[6]
bl_peaks    <- args[7]
sumstats_d  <- args[8]
gwas_n      <- as.integer(args[9])
trait       <- args[10]
outdir      <- args[11]
polyfun_d   <- args[12]
ldsc_d      <- args[13]
onekg_pref  <- args[14]
baseline_pref <- args[15]
frq_pref    <- args[16]
hm3_file    <- args[17]
weights_pref <- args[18]
cont_topics <- if (length(args)>=18) as.logical(args[19]) else FALSE

# echo back
cat(sprintf(
  "count_matrix:   %s\nn_topics:       %d\nn_sims:         %d\nn_cores:        %d\nbaseline:       %s (celltypee=%s, bed=%s)\nsumstats_dir:   %s\ngwas_n:         %d\ntrait:          %s\noutput_dir:     %s\npolyfun_dir:    %s\nldsc_dir:       %s\n1kg_prefix:     %s\nbaseline_pref:  %s\nfrq_prefix:     %s\nhm3_file:   %s\nweights_pref:    %s\ncont_topics:    %s\n\n",
  cm_file, n_topics, n_sims, n_cores, bl_method, bl_ct, bl_peaks,
  sumstats_d, gwas_n, trait, outdir, polyfun_d, ldsc_d,
  onekg_pref, baseline_pref, frq_pref, hm3_file, weights_pref, cont_topics
))

if (tolower(bl_method) != "estimate") {
  bl_ct <- NULL
  bl_peaks    <- NULL
}

# 1) load the scads package
library(scads)                 # https://github.com/szhaolab/scads

# 2) adjust BLAS/threading
RcppParallel::setThreadOptions(numThreads = n_cores)
RhpcBLASctl::blas_set_num_threads(n_cores)

# 3) load count matrix
cat("Loading count matrix ... ")
count_matrix <- readRDS(cm_file)
cat("Count matrix accepted\n")

# 4) ensure output dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 5) run SCADS
scads_res <- scads(
  count_matrix,
  nTopics                 = n_topics,
  n_s                     = n_sims,
  n_c                     = n_cores,
  baseline_method         = bl_method,
  bl_celltype             = bl_ct,
  bl_celltype_peak_file   = bl_peaks,
  sumstats_dir            = sumstats_d,
  gwas_nsamps             = gwas_n,
  gwas_trait              = trait,
  outdir                  = outdir,
  polyfun_code_dir        = polyfun_d,
  ldsc_code_dir           = ldsc_d,
  onekg_path              = onekg_pref,
  baseline_dir            = baseline_pref,
  frqfile_pref            = frq_pref,
  hm3_snps                = hm3_file,
  weights_pref            = weights_pref,
  continuous_topic_annot  = cont_topics
)

# 6) save
saveRDS(
  scads_res,
  file = file.path(outdir, sprintf("scads_%dTopics_results.rds", n_topics))
)
cat("Done!\n")
