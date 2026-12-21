#!/usr/bin/env Rscript
# run_scavenge.R -- step 4 of 04_scavenge_one.sh: SCAVENGE trait relevance scores (TRS) of the simulated cells from the
# fine-mapped variants. Reads the SummarizedExperiment of the simulated scATAC-seq counts (hg38 peaks) and the
# fine-mapped variants (PIP in column 5). Writes <outdir>/SCAVENGE_results.txt (cell, z_score, seed, np_score, TRS).
############################################################
# R script for running SCAVENGE provided a count matrix and bed file of finemapped variants
#
# Usage:
#   run_scavenge.R \
#     <count_matrix_input_file> \
#     <fmsnps_file> \
#     <outdir> \
#     [--seed_percent=0.05] \
#     [--scale_percent=0.01] \
#     [--lsi_dims=30] \
#     [--knn_k=30] \
#     [--gamma=0.05] \
#     [--q_ceiling=0.95] \
#     [--niterations=200]
#
############################################################

# Enhanced error handling and logging
tryCatch({
  
# Load required packages with better error handling
required_packages <- c("dplyr", "Matrix", "SummarizedExperiment", "data.table", 
                      "ggplot2", "chromVAR", "gchromVAR","BSgenome.Hsapiens.UCSC.hg38", 
                      "SCAVENGE", "igraph")

missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(dplyr)
  library(Matrix)
  library(SummarizedExperiment)
  library(data.table)
  library(ggplot2)
  library(chromVAR)
  library(gchromVAR)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(SCAVENGE)
  library(igraph)
})

`%nin%` <- Negate(`%in%`)

# Enhanced argument parsing with defaults
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  # Check minimum required arguments
  if (length(args) < 3) {
    cat("Usage:\n")
    cat("  run_scavenge.R <count_matrix_input_file> <fmsnps_file> <outdir> [options]\n")
    cat("\nOptions:\n")
    cat("  --seed_percent=0.05     Percentage for seed selection (default: 0.05)\n")
    cat("  --scale_percent=0.01    Percentage for scale factor calculation (default: 0.01)\n")
    cat("  --lsi_dims=30          Number of LSI dimensions (default: 30)\n")
    cat("  --knn_k=30             Number of k-nearest neighbors (default: 30)\n")
    cat("  --gamma=0.05           Random walk gamma parameter (default: 0.05)\n")
    cat("  --q_ceiling=0.95       Quantile ceiling for outlier capping (default: 0.95)\n")
    cat("  --niterations=200      Background peak iterations (default: 200)\n")
    quit(status = 1)
  }
  
  # Parse required arguments
  params <- list(
    count_matrix_input_file = args[1],
    fmsnps_file = args[2],
    outdir = args[3],
    seed_percent = 0.05,
    scale_percent = 0.01,
    lsi_dims = 30,
    knn_k = 30,
    gamma = 0.05,
    q_ceiling = 0.95,
    niterations = 200
  )
  
  # Parse optional arguments
  if (length(args) > 3) {
    optional_args <- args[4:length(args)]
    for (arg in optional_args) {
      if (grepl("^--", arg)) {
        key_value <- strsplit(gsub("^--", "", arg), "=")[[1]]
        if (length(key_value) == 2) {
          key <- key_value[1]
          value <- as.numeric(key_value[2])
          if (key %in% names(params) && !is.na(value)) {
            params[[key]] <- value
          }
        }
      }
    }
  }
  
  return(params)
}

params <- parse_args()

# Validate input files exist
if (!file.exists(params$count_matrix_input_file)) {
  stop("Count matrix input file not found: ", params$count_matrix_input_file)
}
if (!file.exists(params$fmsnps_file)) {
  stop("Finemapped variants file not found: ", params$fmsnps_file)
}

# Log parameters
cat("\n=== SCAVENGE Analysis Parameters ===\n")
cat("Count matrix input file:", params$count_matrix_input_file, "\n")
cat("Finemapped variants file:", params$fmsnps_file, "\n")
cat("Output directory:", params$outdir, "\n")
cat("Seed percentage:", params$seed_percent, "\n")
cat("Scale percentage:", params$scale_percent, "\n")
cat("LSI dimensions:", params$lsi_dims, "\n")
cat("k-NN k:", params$knn_k, "\n")
cat("Random walk gamma:", params$gamma, "\n")
cat("Quantile ceiling:", params$q_ceiling, "\n")
cat("Background iterations:", params$niterations, "\n")
cat("=====================================\n\n")

set.seed(9527)
dir.create(params$outdir, recursive = TRUE, showWarnings = FALSE)

## ---- Load and validate input SummarizedExperiment ----
cat("Loading SummarizedExperiment object...\n")
se <- readRDS(params$count_matrix_input_file)

if (!inherits(se, "SummarizedExperiment")) {
  stop("Input file must contain a SummarizedExperiment object")
}

cat("Loaded SE with", nrow(se), "peaks and", ncol(se), "cells\n")

# Validate dimensions
if (nrow(se) == 0 || ncol(se) == 0) {
  stop("SummarizedExperiment has zero peaks or cells")
}

# Ensure counts are sparse
if (!inherits(assay(se), "dgCMatrix")) {
  cat("Converting assay to sparse dgCMatrix...\n")
  assay(se) <- as(assay(se), "dgCMatrix")
}

## ---- Import and validate trait weights ----
cat("Importing trait weights from BED file...\n")
tryCatch({
  trait_import <- importBedScore(rowRanges(se), params$fmsnps_file, colidx = 5)
}, error = function(e) {
  stop("Error importing BED scores: ", e$message)
})

if (length(trait_import) != nrow(se)) {
  stop("Number of trait weights (", length(trait_import), 
       ") doesn't match number of peaks (", nrow(se), ")")
}

cat("Imported", length(trait_import), "trait weights\n")

## ---- Add GC bias correction ----
cat("Adding GC bias correction...\n")
tryCatch({
  se <- addGCBias(object = se, genome = BSgenome.Hsapiens.UCSC.hg38)
}, error = function(e) {
  stop("Error adding GC bias: ", e$message)
})

## ---- Get background peaks ----
cat("Computing background peaks (", params$niterations, " iterations)...\n")
tryCatch({
  bg <- getBackgroundPeaks(object = se, niterations = params$niterations)
}, error = function(e) {
  stop("Error computing background peaks: ", e$message)
})

## ---- Compute weighted deviations ----
cat("Computing weighted deviations...\n")
tryCatch({
  dev <- computeWeightedDeviations(object = se,
                                   weights = trait_import,
                                   background_peaks = bg)
}, error = function(e) {
  stop("Error computing weighted deviations: ", e$message)
})

# Extract and validate z-scores
z_mat <- assays(dev)[["z"]]
if (nrow(z_mat) != 1) {
  stop("Expected 1 row in z-score matrix, got ", nrow(z_mat))
}

z_vec <- as.numeric(z_mat)
if (any(is.na(z_vec))) {
  warning("Found ", sum(is.na(z_vec)), " NA values in z-scores")
  z_vec[is.na(z_vec)] <- 0  # Replace NAs with 0
}

z_df <- as.data.frame(colData(se))
z_df$z_score <- z_vec

cat("Computed z-scores: mean =", round(mean(z_vec), 3), 
    ", sd =", round(sd(z_vec), 3), "\n")

## ---- SCAVENGE pipeline ----
cat("Running SCAVENGE pipeline...\n")

# Seed selection
cat("Selecting seed cells (top", params$seed_percent * 100, "%)...\n")
is_seed <- seedindex(z_score = z_vec, percent_cut = params$seed_percent)
n_seeds <- sum(is_seed)
cat("Selected", n_seeds, "seed cells\n")

if (n_seeds == 0) {
  stop("No seed cells selected. Consider adjusting seed_percent parameter.")
}

# Scale factor calculation
cat("Calculating scale factor...\n")
scale_factor <- cal_scalefactor(z_score = z_vec, percent_cut = params$scale_percent)
cat("Scale factor:", round(scale_factor, 3), "\n")

# TF-IDF transformation
cat("Performing TF-IDF transformation...\n")
counts <- assay(se)
tfidf_mat <- tfidf(bmat = counts,
                   mat_binary = TRUE,
                   TF = TRUE,
                   log_TF = TRUE)

# LSI dimensionality reduction
cat("Performing LSI (", params$lsi_dims, " dimensions)...\n")
lsi_mat <- do_lsi(mat = tfidf_mat, dims = params$lsi_dims)

# Mutual k-NN graph construction
cat("Building mutual k-NN graph (k =", params$knn_k, ")...\n")
mknn <- getmutualknn(lsimat = lsi_mat, num_k = params$knn_k)
rownames(mknn) <- colnames(mknn) <- colnames(se)

# Random walk propagation
cat("Performing random walk from seed cells (gamma =", params$gamma, ")...\n")
rownames(mknn) <- as.character(seq_len(nrow(mknn)))
seed_cells <- rownames(mknn)[is_seed]
np_score <- randomWalk_sparse(intM = mknn,
                              queryCells = seed_cells,
                              gamma = params$gamma)

# Quality control: check for negative scores
n_negative <- sum(np_score < 0)
if (n_negative > 0) {
  cat("Warning:", n_negative, "cells have negative propagation scores\n")
}

# Optional filtering (currently disabled - keeping all cells)
omit_idx <- rep(FALSE, length(np_score))  # Keep all cells

# Apply filtering if any
if (any(omit_idx)) {
  cat("Filtering", sum(omit_idx), "cells with negative scores...\n")
  mknn <- mknn[!omit_idx, !omit_idx, drop = FALSE]
  np_score <- np_score[!omit_idx]
  z_df <- z_df[!omit_idx, , drop = FALSE]
  is_seed <- is_seed[!omit_idx]
}

# TRS calculation: cap outliers and rescale
cat("Computing TRS scores...\n")
TRS <- capOutlierQuantile(x = np_score, q_ceiling = params$q_ceiling)
TRS <- max_min_scale(TRS) * scale_factor

# Compile final results
scavenge_df <- cbind(z_df, 
                     seed = is_seed, 
                     np_score = np_score, 
                     TRS = TRS)

# Add summary statistics
cat("\n=== Results Summary ===\n")
cat("Final number of cells:", nrow(scavenge_df), "\n")
cat("Number of seed cells:", sum(scavenge_df$seed), "\n")
cat("Z-score range: [", round(min(scavenge_df$z_score), 3), 
    ", ", round(max(scavenge_df$z_score), 3), "]\n", sep = "")
cat("NP score range: [", round(min(scavenge_df$np_score), 3), 
    ", ", round(max(scavenge_df$np_score), 3), "]\n", sep = "")
cat("TRS range: [", round(min(scavenge_df$TRS), 3), 
    ", ", round(max(scavenge_df$TRS), 3), "]\n", sep = "")
cat("=======================\n\n")

# Write output with better error handling
outfile <- file.path(params$outdir, "SCAVENGE_results.txt")
tryCatch({
  fwrite(scavenge_df, outfile, sep = "\t", quote = FALSE)
  cat("Successfully wrote results to:", outfile, "\n")
}, error = function(e) {
  stop("Error writing output file: ", e$message)
})

cat("\nSCAVENGE analysis completed successfully!\n")

}, error = function(e) {
  cat("FATAL ERROR:", e$message, "\n")
  quit(status = 1)
})