#!/usr/bin/env Rscript
# Figure 3, step 1 (panels a-c): simulate scATAC-seq data of 500 monocytes and 500 B cells from bulk ATAC-seq
# profiles, with the simulation scheme of SCAVENGE (Yu et al. 2022, Nat Biotechnol), and embed the cells with UMAP.
#
# For each cell type, the probability that a peak is open on one allele is its share of the bulk reads scaled to
# n_frags_per_cell * 0.5 * (1 - rate_noise), plus a uniform background rate_noise * n_frags_per_cell / n_peaks * 0.5
# (capped at 0.9); the two alleles are drawn independently, so each peak has 0, 1 or 2 reads.
#
# Reads:  GSE74912_ATACseq_All_Counts.txt.gz (Corces et al. 2016, Nat Genet; GEO GSE74912), bulk ATAC-seq read counts
#         of 590,650 peaks (hg19). Download:
#         https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74912/suppl/GSE74912%5FATACseq%5FAll%5FCounts.txt.gz
#         Samples used, from the same donor: monocyte X4983.7B, B cell Donor4983.Bcell.13A.150120.
# Writes: sim_counts.rds   peak x cell count matrix (590,650 x 1,000; peaks "chr:start-end"; cells Mono_1..Mono_500,
#                          Bcell_1..Bcell_500), the input of steps 3 and 4
#         sim_umap.tsv     cell, UMAP1, UMAP2 (Signac TF-IDF + LSI, UMAP on LSI components 2-30)
#
# Usage:  Rscript 01_simulate_mono_B.R <GSE74912_ATACseq_All_Counts.txt.gz> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(Seurat); library(Signac) })

args <- commandArgs(trailingOnly = TRUE)
counts_file <- args[1]; out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

counts <- data.frame(fread(counts_file))                               # 590,650 peaks x (Chr, Start, End, 132 samples)
peaks  <- counts[, 1:3]
bulk   <- counts[, c("X4983.7B", "Donor4983.Bcell.13A.150120")]
colnames(bulk) <- c("Mono", "Bcell")

# SCAVENGE's simulate_scatac(), keeping its random-number stream (cell types simulated in the order given)
simulate_scatac <- function(n_cells, which_celltypes, n_frags_per_cell = 1000, rate_noise = 0, seed = 100, bulk) {
  set.seed(seed)
  stopifnot(rate_noise < 1, n_frags_per_cell > 100)
  n_peaks <- nrow(bulk)
  mats <- lapply(which_celltypes, function(celltype) {
    x <- bulk[, celltype]
    prob <- x / sum(x) * (n_frags_per_cell * 0.5 * (1 - rate_noise)) + (rate_noise * n_frags_per_cell) / n_peaks * 0.5
    prob <- pmin(prob, 0.9)
    m1 <- matrix(rbinom(n_peaks * n_cells, size = 1, prob = prob), ncol = n_cells, byrow = FALSE)
    m2 <- matrix(rbinom(n_peaks * n_cells, size = 1, prob = prob), ncol = n_cells, byrow = FALSE)
    Matrix(m1 + m2, sparse = TRUE)
  })
  do.call(cbind, mats)
}

sim <- simulate_scatac(n_cells = 500, which_celltypes = c("Mono", "Bcell"), n_frags_per_cell = 30000,
                       rate_noise = 0.3, seed = 1234, bulk = bulk)
colnames(sim) <- paste(rep(c("Mono", "Bcell"), each = 500), rep(1:500, times = 2), sep = "_")
rownames(sim) <- paste0(peaks$Chr, ":", peaks$Start, "-", peaks$End)
saveRDS(sim, file.path(out_dir, "sim_counts.rds"))

# UMAP (Signac): TF-IDF, all peaks as features, LSI, UMAP on LSI 2-30 (LSI 1 tracks sequencing depth)
set.seed(24)
so <- CreateSeuratObject(counts = sim, assay = "ATAC")
so <- RunTFIDF(so)
so <- FindTopFeatures(so, min.cutoff = "q0")
so <- RunSVD(so, reduction.name = "lsi", reduction.key = "LSI_")
so <- RunUMAP(so, reduction = "lsi", dims = 2:30, reduction.name = "umap", reduction.key = "UMAP_",
              n.neighbors = 30, min.dist = 0.3)
emb <- Embeddings(so, "umap")
fwrite(data.frame(cell = rownames(emb), UMAP1 = emb[, 1], UMAP2 = emb[, 2]), file.path(out_dir, "sim_umap.tsv"),
       sep = "\t")
