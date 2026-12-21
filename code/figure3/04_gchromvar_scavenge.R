#!/usr/bin/env Rscript
# Figure 3, step 4: g-chromVAR z-scores and SCAVENGE trait relevance scores (TRS) for one dataset, following the
# SCAVENGE tutorial (https://sankaranlab.github.io/SCAVENGE/). Run once for the simulated and once for the
# haematopoiesis data.
#
# Fine-mapped variants: monocyte count, UK Biobank fine-mapping with posterior probability > 0.001 (Ulirsch et al. 2019,
# Nat Genet), as shipped with SCAVENGE: system.file("extdata", "mono.PP001.bed", package = "SCAVENGE")
# (https://github.com/sankaranlab/SCAVENGE/tree/main/inst/extdata). Column 5 is the posterior probability.
#
# Steps: GC bias and 200 background peak sets (chromVAR), weighted deviations (g-chromVAR) -> per-cell z-score;
# SCAVENGE seeds = top 5% of cells by z, scale factor from the top 1%; mutual kNN graph (k = 15) on 30 LSI components of
# the binarised TF-IDF matrix, made connected; random walk with restart (gamma = 0.05) from the seeds; network
# propagation scores capped at their 95th percentile, min-max scaled and multiplied by the scale factor = TRS.
# Cells that the walk does not reach (score 0) get no TRS (NA).
#
# Reads:  <count_matrix.rds>  peak x cell counts, hg19 (step 1: sim_counts.rds, peaks "chr:start-end";
#                             step 2: hema_counts.rds, peaks "chr_start_end")
# Writes: <out_file>          cell, gchromvar_z, seed (SCAVENGE seed cell), np_score, TRS
#
# Usage:  Rscript 04_gchromvar_scavenge.R <count_matrix.rds> <out_file.tsv>
suppressPackageStartupMessages({
  library(SCAVENGE); library(chromVAR); library(gchromVAR); library(SummarizedExperiment); library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg19); library(Matrix); library(igraph); library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
counts_file <- args[1]; out_file <- args[2]
set.seed(9527)

count_matrix <- readRDS(counts_file)
pk <- do.call(rbind, strsplit(rownames(count_matrix), "[:_-]"))          # chr, start, end
se <- SummarizedExperiment(assays = list(counts = count_matrix),
                           rowRanges = GRanges(pk[, 1], IRanges(as.integer(pk[, 2]), as.integer(pk[, 3]))),
                           colData = DataFrame(cell_id = colnames(count_matrix)))

## ---- g-chromVAR --------------------------------------------------------------------------------------------
trait_file <- system.file("extdata", "mono.PP001.bed", package = "SCAVENGE")
trait_import <- importBedScore(rowRanges(se), trait_file, colidx = 5)
se <- addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg19)
se_bg <- getBackgroundPeaks(se, niterations = 200)
se_dev <- computeWeightedDeviations(se, weights = trait_import, background_peaks = se_bg)
z_score <- as.numeric(t(assays(se_dev)[["z"]]))

## ---- SCAVENGE ----------------------------------------------------------------------------------------------
seed_idx     <- seedindex(z_score = z_score, percent_cut = 0.05)
scale_factor <- cal_scalefactor(z_score = z_score, percent_cut = 0.01)
tfidf_mat <- tfidf(bmat = assay(se), mat_binary = TRUE, TF = TRUE, log_TF = TRUE)
lsi_mat   <- do_lsi(mat = tfidf_mat, dims = 30)
mutualknn <- getmutualknn(lsimat = lsi_mat, num_k = 15)

# join the components of the mutual kNN graph into one, so that the walk can reach every cell
strong_connect <- function(mknn) {
  clu <- components(graph_from_adjacency_matrix(mknn, mode = "undirected", diag = FALSE))
  set.seed(9527)
  if (clu$no != 1) {
    link <- tapply(seq_len(nrow(mknn)), clu$membership, function(x) sample(x, 1))
    for (i in seq_len(length(link) - 1)) {
      mknn[link[i], link[i + 1]] <- 1
      mknn[link[i + 1], link[i]] <- 1
    }
  }
  mknn
}
mutualknn <- strong_connect(mutualknn)

np_score <- randomWalk_sparse(intM = mutualknn, queryCells = rownames(mutualknn)[seed_idx], gamma = 0.05)
reached  <- np_score != 0
TRS <- rep(NA_real_, length(np_score))
TRS[reached] <- (capOutlierQuantile(x = np_score[reached], q_ceiling = 0.95) |> max_min_scale()) * scale_factor

fwrite(data.frame(cell = colnames(count_matrix), gchromvar_z = z_score, seed = seed_idx, np_score = np_score,
                  TRS = TRS), out_file, sep = "\t")
