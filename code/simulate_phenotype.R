#!/usr/bin/env Rscript
############################################################
# Simulate GWAS phenotype from genotype data.
#
# Generates a quantitative trait Y with specified heritability
# and causal architecture, using UK Biobank genotype data.
#
# Usage:
#   Rscript simulate_Y.R <sig2_e> <h2> <seed> <X_root_dir> <X_dir>
#       <annot_file> <outputdir> <dataoutputdir> <pik_num> <pi_k...>
############################################################

library(doParallel)
library(foreach)
library(Matrix)
library(future)
library(logging)
library(matrixStats)
library(Rcpp)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)

sig2_e        <- as.numeric(args[1])
h2            <- as.numeric(args[2])
seed          <- as.numeric(args[3])
X_root_dir    <- args[4]
X_dir         <- args[5]
annt_liver_dir <- args[6]
if (annt_liver_dir == "None") annt_liver_dir <- NULL
outputdir     <- args[7]
dataoutputdir <- args[8]
pik_num       <- as.numeric(args[9])
pi_k <- vapply(seq_len(pik_num), function(k) as.numeric(args[9 + k]), numeric(1))

cat("Seed:", seed, "\n")
cat("pi_k:", pi_k, "\n")

# Load helper functions (cauconR package and local helpers)
# Users must install cauconR and set the path appropriately
# devtools::load_all(path = "/path/to/cauconR/")
source(file.path(dirname(sys.frame(1)$ofile %||% "."), "simulate_phenotype_helper.R"))

if (!dir.exists(outputdir))     dir.create(outputdir, recursive = TRUE)
if (!dir.exists(dataoutputdir)) dir.create(dataoutputdir, recursive = TRUE)

# Read genotype data
prep_data_res <- prep_data(X_root_dir, X_dir, dataoutputdir)
M.b    <- prep_data_res$M.b
M.total <- prep_data_res$M.total
pvarfs <- prep_data_res$pvarfs
pgenfs <- prep_data_res$pgenfs
snps   <- prep_data_res$snps

snps_id_annt <- NULL
if (!is.null(annt_liver_dir)) {
  prep_para_res <- prep_para(annt_liver_dir, pi_k, h2, sig2_e, M.total, outputdir, snps)
  h2_k          <- prep_para_res$h2_k
  sig2b         <- prep_para_res$sig2b
  annot_num     <- prep_para_res$annot_num
  snps_id_annt  <- prep_para_res$snps_id_annt
} else {
  h2_k      <- h2
  sig2b     <- as.numeric(h2_k * sig2_e / ((1 - h2) * M.total * pi_k[1]))
  annot_num <- 0
}

# Simulate phenotype
phenores <- get_Y(
  snps = snps, pgenfs = pgenfs, pvarfs = pvarfs,
  annot_num = annot_num, snps_id_annt = snps_id_annt,
  pi_k = pi_k, sig2b = sig2b, M.b = M.b,
  outputdir = outputdir, seed = seed
)
