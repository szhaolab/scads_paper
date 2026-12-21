
myHomeDir <- "/path/to/lab/"
if (!dir.exists(myHomeDir)) {
  myHomeDir <- "/path/to/lab/"
} else {
    # set .libPaths() to your R library here
}

library(data.table)

args <- commandArgs(trailingOnly = TRUE)

data_tag <- args[1]
sim_tag <- args[2]
out_dir <- args[3]

# data_tag <- "ukb-s80.45/"
# sim_tag <- "null_only/"
# data_tag <- "liversim2/"
# sim_tag <- ""

# Please use the generated phenotype file from 'simulate_Y.R' before running this code
phenores <- readRDS(paste0(out_dir, data_tag, sim_tag, "phenores.RDS"))

# Generate the output Y file for PLINK
pheno_output_df <- data.frame(FID = rep(0, length(phenores$Y)),
                              IID = 1:length(phenores$Y),
                              SIM_PHENOTYPE = phenores$Y)
data.table::fwrite(pheno_output_df, sep = " ", paste0(out_dir, data_tag, sim_tag, "phenores_Y.txt"))

# Generate the input X's .psam file for PLINK
psam_output_df <- data.frame(FID = rep(0, length(phenores$Y)),
                             IID = 1:length(phenores$Y))
colnames(psam_output_df)[1] <- "#FID"
data.table::fwrite(psam_output_df, sep = " ", paste0(out_dir, data_tag, "ukb-s80.45_psam.psam"))


# pgenfs_dir <- paste0(dataoutputdir, "ukb-s80.45_pgenfs.txt")
# pgenfs <- read.table(pgenfs_dir) # genotype files: store the genotype information for each variant
# pgenfs <- pgenfs$V1
#
# ld_pgen <- list()
# for (k in 1:22) {
#   # ld_pgen <- append(list(), ld_pgen)
# }
#
#
# # get the id of Y from .pvar files
# for (k in 1:length(phenores$batch)) {
#   ld_pgen <- prep_pgen(pgenf = pgenfs[k], pvarfs[k])
#   snp_mat <- read_pgen(ld_pgen)
#   batch <- phenores$batch[[k]]
#   Y <- batch$Y.s
#   cur_snp <- read_pgen(pgenfs[k])
# }
