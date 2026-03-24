
myHomeDir <- "/dartfs/rc/lab/S/Szhao/"
if (!dir.exists(myHomeDir)) {
  myHomeDir <- "/Volumes/Szhao/"
} else {
    .libPaths(c("/dartfs-hpc/rc/home/b/f005d5b/R/x86_64-conda-linux-gnu-library/4.3",
                "/dartfs/rc/lab/S/Szhao/liyang/conda/base_clone/lib/R/library"))
  #.libPaths(c("/dartfs-hpc/rc/home/4/f006ys4/R/x86_64-pc-linux-gnu-library/4.3",
  #            "/optnfs/el8/Rlibs/4.3","/dartfs-hpc/admin/opt/el8/R/4.3.1/lib64/R/library"))
}

library(data.table)
library(logging)
library(future)
# devtools::load_all(path = paste0(myHomeDir, "qiaoxue/cauconR/"))
devtools::load_all(path = paste0(myHomeDir, "liyang/cauconr/"))

# data_tag <- "ukb-s80.45/"
# sim_tag <- "null_only/"
args <- commandArgs(trailingOnly = TRUE)
data_tag <- args[1]
sim_tag <- args[2]
out_dir <- args[3]

print(availableCores())

pvarfs_dir <- paste0(out_dir, data_tag, "ukb-s80.45_pvarfs.txt")
pvarfs <- fread(pvarfs_dir, header = FALSE) # genotype files: store the genotype information for each variant
pvarfs <- pvarfs$V1

z_snp_chr_all <- NULL
for (chr in 1:length(pvarfs)) {
  z_snp_chr <- fread(paste0(out_dir, data_tag, sim_tag, "gwas_chr", chr, ".SIM_PHENOTYPE.glm.linear"))
  colnames(z_snp_chr)[c(1:5, 8, 12, 14:15)] <- c("chrom", "pos", "id", "ref", "alt", "A2", "b", "z", "p")

  ld_snp_info <- read_pvar(pvarfs[chr])

  # In z_snp_chr_new (now as z_snp_chr), beta represent mean change in Y if switching from ref to alt (A1 to A2)
  z_snp_chr_new <- process_z_each_chr(z_snp_chr, ld_snp_info, drop_strand_ambig = FALSE)
  z_snp_chr_all <- rbind(z_snp_chr_all, z_snp_chr_new)
}

fwrite(z_snp_chr_all, paste0(out_dir, data_tag, sim_tag, "z_stat_all.snpgwas.txt"))
