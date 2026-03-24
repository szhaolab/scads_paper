
myHomeDir <- "/dartfs/rc/lab/S/Szhao/"
if (!dir.exists(myHomeDir)) {
  myHomeDir <- "/dartfs/rc/lab/S/Szhao/"
} else {
  .libPaths(c("/dartfs-hpc/rc/home/4/f006ys4/R/x86_64-pc-linux-gnu-library/4.3",
              "/optnfs/el8/Rlibs/4.3","/dartfs-hpc/admin/opt/el8/R/4.3.1/lib64/R/library"))
}
# X_root_dir <- paste0(myHomeDir, "UKBiobank/genotype/")
# X_dir <- paste0(myHomeDir, "UKBiobank/genotype/ukb_pgen_s80.45/ukb-s80.45_pgenfs.txt")
# pgenfs_dir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/genotype/ukb-s80.45_pgenfs.txt")
# # outputdir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/simulations/liversim2/")
# outputdir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/simulations/null_only/")
# # annt_liver_dir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/context/annt_liver_clean.bed")
# annt_liver_dir <- NULL
# outname_summary_dir <-  paste0(outputdir, "/z_stat_snpgwas.txt")


# sig2_e <- 1
# pi_k <- c(10^-4, 5*10^-4) # prior for all SNPs, for SNPs with annotation 1
# h2 <- 0.5
# seed = 3
# pik_num = 1
# X_root_dir <- paste0(myHomeDir, "UKBiobank/genotype/")
# X_dir <- paste0(myHomeDir, "UKBiobank/genotype/ukb_pgen_s80.45/ukb-s80.45_pgenfs.txt")
# annt_liver_dir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/context/annt_liver_clean.bed")
# annt_liver_dir <- NULL
# outputdir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/simulations/ukb-s80.45/null_only/")
# dataoutputdir <- paste0(myHomeDir, "qiaoxue/caucon/source_data/simulations/ukb-s80.45/")

args <- commandArgs(trailingOnly = TRUE)

# Convert arguments to numeric
sig2_e <- as.numeric(args[1])
h2 <- as.numeric(args[2])
seed <- as.numeric(args[3])
print(paste0("Seed: ", seed))

# Convert arguments to character
X_root_dir <- args[4]
X_dir <- args[5]
annt_liver_dir <- args[6]
if (annt_liver_dir == 'None') {
  annt_liver_dir <- NULL
}
outputdir <- args[7]
dataoutputdir <- args[8]
pik_num <- as.numeric(args[9])
pi_k <- numeric(pik_num)
for (k in 1:pik_num) {
  pi_k[k] <- as.numeric(args[9+k])
}
print(pi_k)

library(doParallel)
library(devtools)
library(foreach)
# library(Rfast)
library(Matrix)
library(future)
library(logging)
library(matrixStats)
library(Rcpp)
library(data.table)
devtools::load_all(path = paste0(myHomeDir, "qiaoxue/cauconR/"))
source(paste0(myHomeDir, "liyang/SCSviaTM/code/workflow3/R/simulate_Y_helper.R"))
source(paste0(myHomeDir, "liyang/SCSviaTM/code/workflow3/R/stats_func.R"))
sourceCpp(paste0(myHomeDir, "liyang/SCSviaTM/code/workflow3/R/scale.cpp"))

# ensure the directories exist
if (!dir.exists(outputdir))     dir.create(outputdir,     recursive = TRUE)
if (!dir.exists(dataoutputdir)) dir.create(dataoutputdir, recursive = TRUE)

# Read input data and get number of SNPs in total ####
# prep_data_res <- prep_data(pgenfs_dir, X_root_dir, X_dir, dataoutputdir)
prep_data_res <- prep_data(X_root_dir, X_dir, dataoutputdir)
M.b = prep_data_res$M.b
M.total = prep_data_res$M.total
pvarfs = prep_data_res$pvarfs
pgenfs = prep_data_res$pgenfs
snps = prep_data_res$snps
# saveRDS(snps, paste0(outputdir, "snps.RDS"))

# snps_idx_annt = NULL
snps_id_annt = NULL # change to id
# Get input parameters ####
if (!is.null(annt_liver_dir)) {
  prep_para_res <- prep_para(annt_liver_dir, pi_k, h2, sig2_e, M.total, outputdir, snps)
  h2_k = prep_para_res$h2_k
  sig2b = prep_para_res$sig2b
  annot_num = prep_para_res$annot_num
  snps_id_annt = prep_para_res$snps_id_annt # change to id
  # snps_idx_annt = prep_para_res$snps_idx_annt
} else {
  h2_k <- h2
  sig2b <- as.numeric(h2_k*sig2_e/((1-h2)*M.total*pi_k[1])) # The same sigma as calculated using annotation file
  annot_num <- 0
}

# Simulate Y ####
phenores <- get_Y(snps = snps, pgenfs = pgenfs, pvarfs = pvarfs, annot_num = annot_num,
                  # snps_idx_annt=snps_idx_annt,
                  snps_id_annt = snps_id_annt, # change to id
                  pi_k = pi_k, sig2b = sig2b, M.b = M.b,
                  outputdir = outputdir, seed = seed)



