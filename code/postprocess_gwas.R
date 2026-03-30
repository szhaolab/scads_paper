#!/usr/bin/env Rscript
############################################################
# Postprocess per-chromosome GWAS results into a single
# summary statistics file.
#
# Usage:
#   Rscript preprocess_z_snp.R <data_tag> <sim_tag> <out_dir>
############################################################

library(data.table)
library(logging)
library(future)

args <- commandArgs(trailingOnly = TRUE)
data_tag <- args[1]
sim_tag  <- args[2]
out_dir  <- args[3]

pvarfs_dir <- paste0(out_dir, data_tag, "ukb-s80.45_pvarfs.txt")
pvarfs <- fread(pvarfs_dir, header = FALSE)$V1

z_snp_chr_all <- NULL
for (chr in seq_along(pvarfs)) {
  z_snp_chr <- fread(paste0(out_dir, data_tag, sim_tag,
                            "gwas_chr", chr, ".SIM_PHENOTYPE.glm.linear"))
  colnames(z_snp_chr)[c(1:5, 8, 12, 14:15)] <- c("chrom", "pos", "id", "ref", "alt",
                                                    "A2", "b", "z", "p")

  ld_snp_info <- read_pvar(pvarfs[chr])
  z_snp_chr_new <- process_z_each_chr(z_snp_chr, ld_snp_info, drop_strand_ambig = FALSE)
  z_snp_chr_all <- rbind(z_snp_chr_all, z_snp_chr_new)
}

fwrite(z_snp_chr_all, paste0(out_dir, data_tag, sim_tag, "z_stat_all.snpgwas.txt"))
cat("[INFO] Summary statistics written.\n")
