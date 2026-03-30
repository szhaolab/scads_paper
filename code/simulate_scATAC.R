#!/usr/bin/env Rscript
############################################################
# Simulate scATAC-seq data via fastTopics/Poisson NMF.
#
# Supports two modes:
#   1. "Distinct topics" - each peak assigned to one topic
#   2. "Bulk-based" - peak accessibility derived from bulk data
#
# Output (hg38 coordinates):
#   - sim_scATAC_*.RData     (count matrix, L, F, assignments)
#   - count_matrix_*.rds     (sparse count matrix)
#   - SE_*.rds               (SummarizedExperiment)
#   - k*_annotations.bed     (per-topic peak BED files)
############################################################

suppressPackageStartupMessages({
  library(gtools)
  library(dplyr)
  library(progress)
  library(RhpcBLASctl)
  library(RcppParallel)
  library(Matrix)
  library(fastTopics)
  library(SummarizedExperiment)
  library(rtracklayer)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 7) {
  cat("Usage:\n",
      "  sim_scATAC2_hg38_PNMF2.R <num_cells> <num_peaks> <num_topics> <ref_file>\n",
      "      <output_dir> <alpha_csv> <open_threshold> <liftover_chain>\n",
      "      [num_threads=1] [bulk_mode=FALSE] [bulk_counts_rds] [map_topic_csv]\n")
  stop("Not enough arguments")
}

## Parse arguments
num_cells       <- as.integer(args[1])
num_peaks       <- as.integer(args[2])
num_topics      <- as.integer(args[3])
ref_file        <- args[4]
output_dir      <- args[5]
alpha_csv       <- args[6]
threshold_in    <- strsplit(args[7], ",")[[1]]
liftover_chain  <- args[8]
num_threads     <- if (length(args) >= 9)  as.integer(args[9]) else 1
bulk_mode       <- if (length(args) >= 10) as.logical(args[10]) else FALSE
bulk_counts_rds <- if (length(args) >= 11) args[11] else NA
map_topic_csv   <- if (length(args) >= 12) args[12] else NA

# Parse open_threshold (scalar or per-topic vector)
if (length(threshold_in) == 1) {
  open_threshold_vec <- rep(as.integer(threshold_in), num_topics)
} else {
  if (length(threshold_in) != num_topics) {
    stop("Length of open_threshold list must match num_topics (", num_topics, ").")
  }
  open_threshold_vec <- as.integer(threshold_in)
}

cat("\nParameters:\n")
cat("num_cells:      ", num_cells,          "\n")
cat("num_peaks:      ", num_peaks,          "\n")
cat("num_topics:     ", num_topics,         "\n")
cat("ref_file:       ", ref_file,           "\n")
cat("output_dir:     ", output_dir,         "\n")
cat("alpha_csv:      ", alpha_csv,          "\n")
cat("open_threshold: ", open_threshold_vec, "\n")
cat("liftover_chain: ", liftover_chain,     "\n")
cat("num_threads:    ", num_threads,        "\n")
cat("bulk_mode:      ", bulk_mode,          "\n")

set.seed(24)

############################################################
## 0) Set number of threads
############################################################
RcppParallel::setThreadOptions(numThreads = num_threads)
blas_set_num_threads(num_threads)

############################################################
## Parse alpha (scalar or per-topic vector)
############################################################
alpha_vec_in <- as.numeric(strsplit(alpha_csv, ",")[[1]])
if (length(alpha_vec_in) == 1) {
  alpha_vec <- rep(alpha_vec_in, num_topics)
} else {
  if (length(alpha_vec_in) != num_topics) stop("Length of alpha_vec != num_topics.")
  alpha_vec <- alpha_vec_in
}
cat("Alpha vector: ", alpha_vec, "\n")

############################################################
## 1) Liftover reference peaks from hg19 -> hg38
############################################################
cat("\n[INFO] Loading reference peak ranges (hg19) from:", ref_file, "...\n")
Hema_MPAL <- readRDS(ref_file)
peak_ranges_df_hg19 <- data.frame(rowRanges(Hema_MPAL)) %>%
  dplyr::filter(seqnames %in% paste0("chr", 1:22))

if (nrow(peak_ranges_df_hg19) < num_peaks) {
  stop("Reference has fewer total peaks than num_peaks requested.")
}

chain <- import.chain(liftover_chain)
gr_hg19 <- GRanges(
  seqnames = peak_ranges_df_hg19$seqnames,
  ranges   = IRanges(start = peak_ranges_df_hg19$start, end = peak_ranges_df_hg19$end)
)

cat("[INFO] Performing liftOver from hg19 to hg38...\n")
lifted <- liftOver(gr_hg19, chain)
lifted_unlisted <- unlist(lifted)

df_lift <- data.frame(
  old_index = rep(seq_along(lifted), elementNROWS(lifted)),
  seqnames  = as.character(seqnames(lifted_unlisted)),
  start     = as.integer(start(lifted_unlisted)),
  end       = as.integer(end(lifted_unlisted))
)

# Keep first mapping per original peak
peak_ranges_df_hg38 <- df_lift %>%
  group_by(old_index) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(seqnames = as.character(seqnames))

cat("Original hg19 intervals:", nrow(peak_ranges_df_hg19),
    "=> Mapped hg38 intervals:", nrow(peak_ranges_df_hg38), "\n")

if (nrow(peak_ranges_df_hg38) < num_peaks) {
  stop("After liftover, fewer than num_peaks intervals remain.")
}

sampled_peaks_idx <- sample(seq_len(nrow(peak_ranges_df_hg38)), num_peaks)
sampled_peaks_hg38 <- peak_ranges_df_hg38[sampled_peaks_idx, ]

############################################################
## 2) Simulation functions
############################################################

simulate_scATAC_from_bulk <- function(
  bulk_counts, map_topic_to_ct,
  ratio = 7.25, s_mean = 40000,
  num_cells = 10000, alpha_vec = rep(0.2, 5),
  open_threshold = rep(5, 5), cv = 0
) {
  simulate_lognormal_f <- function(n, mean_f, cv) {
    if (n == 0) return(numeric(0))
    sigma_sq <- log(1 + cv^2)
    mu <- log(mean_f) - (sigma_sq / 2)
    rlnorm(n = n, meanlog = mu, sdlog = sqrt(sigma_sq))
  }

  num_peaks  <- nrow(bulk_counts)
  num_topics <- length(map_topic_to_ct)

  # Build binary peak-topic assignment matrix
  peak_assignments <- matrix(0L, nrow = num_peaks, ncol = num_topics)
  for (topic in seq_len(num_topics)) {
    ct <- map_topic_to_ct[topic]
    is_open <- bulk_counts[, ct] > open_threshold[topic]
    peak_assignments[is_open, topic] <- 1L
  }

  # Compute accessibility rates
  prop_peak <- mean(colSums(peak_assignments) / num_peaks)
  f_nonpeak_mean <- (1 / num_peaks) / (prop_peak * ratio + (1 - prop_peak))
  f_peak_mean <- ratio * f_nonpeak_mean

  f_bg_vec   <- simulate_lognormal_f(num_peaks, f_nonpeak_mean, cv)
  f_open_vec <- simulate_lognormal_f(num_peaks, f_peak_mean, cv)

  accessibility_probs <- (peak_assignments * f_open_vec) +
                         ((1 - peak_assignments) * f_bg_vec)

  # Library size and topic proportions
  mu_s <- log10(s_mean)
  s <- ceiling(10^rnorm(num_cells, mu_s, 0.173))
  L <- gtools::rdirichlet(num_cells, alpha_vec)
  L_s <- L * s

  count_matrix <- fastTopics:::generate_poisson_nmf_counts(accessibility_probs, L_s)

  list(
    count_matrix        = count_matrix,
    accessibility_probs = accessibility_probs,
    L                   = L,
    peak_assignments    = peak_assignments
  )
}

simulate_distinct_fastTopics_scATAC <- function(
  num_cells, num_peaks, num_topics,
  ratio = 7.25, alpha_vec = rep(0.2, 5), s_mean = 40000
) {
  L <- gtools::rdirichlet(num_cells, alpha_vec)
  peak_assignments <- sample.int(num_topics, num_peaks, replace = TRUE)

  f_j0 <- 5.218526e-07
  f_jk <- ratio * f_j0
  accessibility_probs <- matrix(0, nrow = num_peaks, ncol = num_topics)

  for (topic in seq_len(num_topics)) {
    assigned <- which(peak_assignments == topic)
    accessibility_probs[assigned, topic] <- f_jk
    accessibility_probs[-assigned, topic] <- f_j0
  }

  mu <- log10(s_mean)
  s <- ceiling(10^rnorm(num_cells, mu, 0.173))
  count_matrix <- fastTopics:::generate_multinom_topic_model_counts(accessibility_probs, L, s)

  list(
    count_matrix        = count_matrix,
    accessibility_probs = accessibility_probs,
    L                   = L,
    peak_assignments    = peak_assignments
  )
}

############################################################
## 3) Run simulation
############################################################
if (!bulk_mode) {
  cat("\n[INFO] Running distinct-topics simulation...\n")
  result <- simulate_distinct_fastTopics_scATAC(
    num_cells = num_cells, num_peaks = num_peaks, num_topics = num_topics,
    ratio = 7.25, alpha_vec = alpha_vec
  )
} else {
  cat("\n[INFO] Running bulk-based simulation...\n")
  if (is.na(bulk_counts_rds) || is.na(map_topic_csv)) {
    stop("bulk_mode=TRUE requires bulk_counts_rds and map_topic_csv.")
  }

  bulk_counts_full <- as.matrix(readRDS(bulk_counts_rds))
  if (num_peaks > nrow(bulk_counts_full)) {
    stop("Requested num_peaks exceeds available bulk peaks.")
  }

  sampled_idx <- sample(seq_len(nrow(bulk_counts_full)), num_peaks)
  bulk_counts <- bulk_counts_full[sampled_idx, ]
  map_topic_vec <- as.integer(strsplit(map_topic_csv, ",")[[1]])

  result <- simulate_scATAC_from_bulk(
    bulk_counts     = bulk_counts,
    map_topic_to_ct = map_topic_vec,
    ratio           = 7.25,
    s_mean          = 20000,
    num_cells       = num_cells,
    alpha_vec       = alpha_vec,
    open_threshold  = open_threshold_vec,
    cv              = 0.2
  )
}

############################################################
## 4) Save outputs
############################################################
count_matrix        <- result$count_matrix
accessibility_probs <- result$accessibility_probs
peak_assignments    <- result$peak_assignments
L                   <- result$L

if (ncol(count_matrix) != nrow(sampled_peaks_hg38)) {
  stop("Mismatch between count_matrix columns and liftover intervals.")
}

peak_ids <- paste0(sampled_peaks_hg38$seqnames, ":",
                   sampled_peaks_hg38$start, "-",
                   sampled_peaks_hg38$end)
colnames(count_matrix) <- peak_ids

# Build SummarizedExperiment
peak_granges_hg38 <- GRanges(
  seqnames = sampled_peaks_hg38$seqnames,
  ranges   = IRanges(start = sampled_peaks_hg38$start, end = sampled_peaks_hg38$end)
)
se <- SummarizedExperiment(
  assays    = list(counts = t(count_matrix)),
  rowRanges = peak_granges_hg38,
  colData   = DataFrame(cell = paste0("Cell", seq_len(num_cells)))
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

nc_k <- as.integer(num_cells %/% 1000)
np_k <- as.integer(num_peaks %/% 1000)

save(count_matrix, L, accessibility_probs, peak_assignments,
     file = file.path(output_dir, sprintf("sim_scATAC_%dKCx%dKP_%sT.RData", nc_k, np_k, num_topics)))
saveRDS(Matrix(count_matrix, sparse = TRUE),
        file.path(output_dir, sprintf("count_matrix_%dKCx%dKP_%sT.rds", nc_k, np_k, num_topics)))
saveRDS(se,
        file.path(output_dir, sprintf("SE_%dKCx%dKP_%sT.rds", nc_k, np_k, num_topics)))

cat("[INFO] Simulation outputs saved.\n")

############################################################
## 5) Generate per-topic annotation BED files (hg38)
############################################################
num_peaks_observed <- ncol(count_matrix)
topics <- paste0("k", seq_len(num_topics))

if (is.matrix(peak_assignments)) {
  topics_annot <- peak_assignments
} else {
  topics_annot <- matrix(0L, nrow = num_peaks_observed, ncol = num_topics)
  topics_annot[cbind(seq_len(num_peaks_observed), peak_assignments)] <- 1L
}
colnames(topics_annot) <- topics

topics_annot_df <- cbind(
  as.data.frame(topics_annot),
  data.frame(
    seqnames = sampled_peaks_hg38$seqnames,
    start    = sampled_peaks_hg38$start,
    end      = sampled_peaks_hg38$end
  )
)

for (topic in topics) {
  df_subset <- topics_annot_df[topics_annot_df[[topic]] == 1, c("seqnames", "start", "end")]
  if (nrow(df_subset) > 0) {
    write.table(df_subset,
      file = file.path(output_dir, paste0(topic, "_annotations.bed")),
      quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE
    )
  }
}

cat("[INFO] BED annotation files (hg38) created for each topic.\n")
