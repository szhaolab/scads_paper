#!/usr/bin/env Rscript
# preprocess_scATAC.R -- SCADS workflow step 1: the peak-by-cell count matrix (sparse, all-zero peaks removed; optional
# liftover). Called by the Snakefile in this folder.
############################################################
# R script for preprocessing scATAC data for SCADS 
# Updated to handle both HDF5 (.h5) and RDS (.rds) input files
# Conditionally performs liftover based on user input
# Converts count matrix to sparse matrix if it's not already
# Removes peaks with all zero counts across all cells
#
# Usage:
#   preprocess_scATAC.R <count_matrix_input_file> <scATAC_type> <output_dir> \
#                      [liftover_flag] [chain_file]
#
#   - count_matrix_input_file: Path to the count matrix (RDS or HDF5)
#   - scATAC_type:             A label for your dataset (e.g. Monocyte_BCell)
#   - output_dir:              Where to write the processed RDS
#   - liftover_flag:           TRUE/FALSE (default FALSE)
#   - chain_file:              If liftover_flag=TRUE, path to .over.chain
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(rtracklayer)
  library(GenomicRanges)
  library(stringr)
  library(tools)
  library(Matrix)
  library(SummarizedExperiment)
})

`%nin%` <- Negate(`%in%`)

# parse command-line args
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop(paste(
    "Usage: preprocess_scATAC.R <count_matrix_input_file>",
    "<scATAC_type> <output_dir> [liftover_flag] [chain_file]"
  ))
}

count_matrix_input_file <- args[1]
scATAC_type             <- args[2]
output_dir              <- args[3]

# optional liftover flag
liftover_flag <- FALSE
chain_file    <- NULL
if (length(args) >= 4) {
  liftover_flag <- tolower(args[4]) %in% c("true","t","yes","y","1")
}
if (liftover_flag) {
  if (length(args) < 5) {
    stop("liftover_flag=TRUE requires a chain_file as the 5th argument")
  }
  chain_file <- args[5]
}

cat("\nParameters:\n")
cat("  count_matrix_input_file:", count_matrix_input_file, "\n")
cat("  scATAC_type:            ", scATAC_type, "\n")
cat("  output_dir:             ", output_dir, "\n")
cat("  liftover_flag:          ", liftover_flag, "\n")
if (liftover_flag) cat("  chain_file:             ", chain_file, "\n")

# ensure output dir exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
} else {
  cat("Output directory exists.\n")
}

# helper to read counts
read_count_matrix <- function(path) {
  p <- tolower(path)
  if (grepl("\\.rds$", p)) {
    message("Reading RDS count matrix…")
    mat <- readRDS(path)
  } else if (grepl("\\.h5$", p)) {
    message("Reading HDF5 count matrix…")
    mat <- Read10X_h5(path)
    mat <- as.matrix(mat)
  } else {
    stop("Unsupported file extension: ", path)
  }
  mat
}

# 1) load
counts <- read_count_matrix(count_matrix_input_file)
cat("Original dimensions:", dim(counts), "\n")

# Suppose `counts` might be a SummarizedExperiment or a matrix
if (inherits(counts, "RangedSummarizedExperiment")) {
  cat("Detected a SummarizedExperiment – extracting the first assay.\n")
  # you can also pick a named assay, e.g. assay(counts, "counts")
  counts <- assay(counts)
  cat("Now working on a plain matrix of dim:", dim(counts), "\n")
}

# 2) ensure sparse
if (!inherits(counts, "dgCMatrix")) {
  cat("Converting to sparse matrix...\n")
  counts <- Matrix(counts, sparse = TRUE)
} else {
  cat("Already sparse.\n")
}
cat("Class after conversion:", class(counts), "  dim:", dim(counts), "\n")

# 3) liftover (if necessary)
if (liftover_flag) {
  if (!file.exists(chain_file)) stop("Chain file not found: ", chain_file)
  
  chain <- import.chain(chain_file)
  peaks <- rownames(counts)
  
  seqs   <- character(length(peaks))
  starts <- integer(length(peaks))
  ends   <- integer(length(peaks))

  # Updated Patterns:
  # Pattern 1: chr1:100-200 (Colon-Dash)
  colon_idx <- grepl("^[^_:]+:[0-9]+-[0-9]+$", peaks)
  # Pattern 2: chr1_100_200 (Underscore)
  under_idx <- grepl("^[^:]+_[0-9]+_[0-9]+$", peaks)
  # Pattern 3: chr1-100-200 (All-Dash) - YOUR CURRENT FORMAT
  dash_idx  <- grepl("^chr[0-9XYM]+-[0-9]+-[0-9]+$", peaks)

  # 1) colon/dash
  if (any(colon_idx)) {
    parts1 <- strsplit(peaks[colon_idx], "[:\\-]", perl=TRUE)
    seqs[colon_idx]   <- vapply(parts1, `[`, 1, FUN.VALUE="")
    starts[colon_idx] <- as.integer(vapply(parts1, `[`, 2, FUN.VALUE=""))
    ends[colon_idx]   <- as.integer(vapply(parts1, `[`, 3, FUN.VALUE=""))
  }

  # 2) underscore
  if (any(under_idx)) {
    parts2 <- strsplit(peaks[under_idx], "_", fixed=TRUE)
    seqs[under_idx]   <- vapply(parts2, `[`, 1, FUN.VALUE="")
    starts[under_idx] <- as.integer(vapply(parts2, `[`, 2, FUN.VALUE=""))
    ends[under_idx]   <- as.integer(vapply(parts2, `[`, 3, FUN.VALUE=""))
  }
  
  # 3) All-Dash (Fix for your current data)
  if (any(dash_idx)) {
    # We split on the dash, but be careful with "chr1-22" vs "GL000205.1-100-200"
    # This regex splits by the LAST two dashes
    parts3 <- strsplit(peaks[dash_idx], "-(?=[0-9]+-[0-9]+$)|-(?=[0-9]+$)", perl=TRUE)
    seqs[dash_idx]   <- vapply(parts3, `[`, 1, FUN.VALUE="")
    starts[dash_idx] <- as.integer(vapply(parts3, `[`, 2, FUN.VALUE=""))
    ends[dash_idx]   <- as.integer(vapply(parts3, `[`, 3, FUN.VALUE=""))
  }

  bad <- !(colon_idx | under_idx | dash_idx)
  if (any(bad)) {
    warning(sum(bad), " rownames did not match expected formats and will be dropped.")
  }

  # build GRanges
  gr <- GRanges(seqnames = seqs[!bad],
                ranges   = IRanges(start = starts[!bad], end = ends[!bad]))

  lifted <- liftOver(gr, chain)

  # keep only one-to-one and chr1–22
  idx1 <- which(elementNROWS(lifted) == 1)
  gr1  <- unlist(lifted[idx1])
  ok   <- as.character(seqnames(gr1)) %in% paste0("chr", 1:22)
  final_idx <- which(!bad)[idx1[ok]]
  final_gr  <- gr1[ok]

  new_names <- paste0(seqnames(final_gr), ":", start(final_gr), "-", end(final_gr))
  counts2 <- counts[final_idx, , drop=FALSE]
  rownames(counts2) <- new_names

  cat("After liftover & filter:", dim(counts2), "\n")
  
  # --- NEW: collapse overlapping regions post-liftover ---
  cat("Collapsing overlapping peaks post-liftover...\n")
  gr2 <- final_gr
  ov <- findOverlaps(gr2, gr2, ignore.strand=TRUE)
  ov <- ov[queryHits(ov) < subjectHits(ov)]
  cat("Overlapping peaks: ")
  print(ov)
  merged_gr <- GenomicRanges::reduce(gr2, min.gapwidth = 0)
  ol <- findOverlaps(gr2, merged_gr)
  mapping <- split(queryHits(ol), subjectHits(ol))

  # 1) For each original peak, which merged interval does it map to?
  rep_i <- findOverlaps(gr2, merged_gr, select = "first")
  
  # 2) Build a sparse “assignment” matrix A (rows=merged_gr2, cols=original peaks)
  #    A[j, i] = 1 if original peak i maps to merged interval j
  A <- sparseMatrix(
    i = rep_i, 
    j = seq_along(rep_i), 
    x = 1, 
    dims = c(length(merged_gr), length(rep_i))
  )
  # 3) Multiply to collapse:
  #     out_mat[j, ] = sum over i where A[j,i]==1 of counts2[i, ]
  out_mat <- A %*% counts2
  # out_mat is a sparseMatrix nrow=length(merged_gr2), ncol=ncol(counts2)
  
  # 4) Fix rownames and colnames
  rownames(out_mat) <- paste0(seqnames(merged_gr), ":", start(merged_gr), "-", end(merged_gr))
  colnames(out_mat) <- colnames(counts2)
  
  # 5) Replace counts2 with the collapsed matrix
  counts <- out_mat
  cat("\nAfter collapsing overlaps:", nrow(counts), "peaks remain.\n")

} else {
  cat("Skipping liftover.\n")
}

# 4) drop all-zero peaks
cat("Removing all-zero peaks...\n")
sums <- rowSums(counts)
keep <- sums > 0
cat("  before:", nrow(counts), "after:", sum(keep), "\n")
counts <- counts[keep, , drop=FALSE]

# 5) save
outf <- file.path(output_dir, sprintf("scATAC_%s_counts_matrix.rds", scATAC_type))
saveRDS(counts, outf)
cat("Saved processed counts to:", outf, "\n")
