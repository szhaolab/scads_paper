#!/usr/bin/env Rscript
############################################################
# R script for simulating scATAC data via fastTopics, supporting
# either a "distinct topics" mode or "bulk-based" mode.
#
# Updates requested:
#   (1) Allow user to set open_threshold for bulk mode
#   (2) Allow user to set alpha for both modes (scalar or vector)
#   (3) Perform liftover from hg19 -> hg38 before generating scATAC data,
#       so all downstream references, accessibility_probs, etc. use hg38 coords.
#   (4) Using Poisson NMF approach (unnormalized F and keep alpha same for L)
############################################################

suppressPackageStartupMessages({
  library(gtools)
  library(dplyr)
  library(progress)
  library(RhpcBLASctl)
  library(RcppParallel)
  library(Matrix)
  library(devtools)
  library(ashr)
  library(Rtsne)
  library(ggplot2)
  library(cowplot)
  library(fastTopics)
  library(SummarizedExperiment)
  library(rtracklayer)  # for liftOver
})

`%nin%` = Negate(`%in%`)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 7) {
  cat("Usage:\n",
      "  sim_scATAC.R <num_cells> <num_peaks> <num_topics> <ref_file> <output_dir> \\\n",
      "               <alpha_csv> <open_threshold> [num_threads=1] [bulk_mode=FALSE] \\\n",
      "               [bulk_counts_rds=NA] [map_topic_csv=NA]\n\n",
      "Examples:\n",
      "  Rscript sim_scATAC.R 10000 130000 5 path/to/Hema_MPAL.rds path/to/outdir \\\n",
      "                        \"0.2\" 5 1 FALSE\n",
      "  Rscript sim_scATAC.R 10000 130000 5 path/to/Hema.rds path/to/outdir \\\n",
      "                        \"0.1,0.3,0.7\" 3 1 TRUE path/to/bulk_counts.rds \"1,2,3\"\n")
  stop("Not enough arguments")
}

## Gather required inputs
num_cells       <- as.integer(args[1])
num_peaks       <- as.integer(args[2])
num_topics      <- as.integer(args[3])
ref_file        <- args[4]
output_dir      <- args[5]
alpha_csv       <- args[6]  # e.g. "0.2" or "0.1,0.3,0.7"
# open_threshold  <- as.integer(args[7])  # user-specified threshold
threshold_in <- strsplit(args[7], ",")[[1]]
if (length(threshold_in) == 1) {
  # If one value is provided, use it for all topics
  open_threshold_vec <- rep(as.integer(threshold_in), num_topics)
} else {
  # If a list is provided, ensure it matches num_topics
  if (length(threshold_in) != num_topics) {
    stop("Length of open_threshold list must match num_topics (", num_topics, ").")
  }
  open_threshold_vec <- as.integer(threshold_in)
}
liftover_chain  <- args[8]
# optional extras
num_threads     <- if (length(args) >= 9)  as.integer(args[9]) else 1
bulk_mode       <- if (length(args) >= 10)  as.logical(args[10]) else FALSE
bulk_counts_rds <- if (length(args) >= 11) args[11] else NA
map_topic_csv   <- if (length(args) >= 12) args[12] else NA

cat("\nParameters:\n")
cat("num_cells:     ", num_cells,        "\n")
cat("num_peaks:     ", num_peaks,        "\n")
cat("num_topics:    ", num_topics,       "\n")
cat("ref_file:      ", ref_file,         "\n")
cat("output_dir:    ", output_dir,       "\n")
cat("alpha_csv:     ", alpha_csv,        "\n")
cat("open_threshold:", open_threshold_vec,    "\n")
cat("liftover_chain:", liftover_chain,    "\n")
cat("num_threads:   ", num_threads,      "\n")
cat("bulk_mode:     ", bulk_mode,        "\n")
cat("bulk_counts_rds:", bulk_counts_rds, "\n")
cat("map_topic_csv: ", map_topic_csv,    "\n")

set.seed(24)

############################################################
## 0) Set number of threads
############################################################
RcppParallel::setThreadOptions(numThreads = num_threads)
blas_set_num_threads(num_threads)

# Utility function to source local fastTopics scripts
source_all_scripts <- function(dir) {
  files <- list.files(dir, pattern = "\\.[Rr]$", full.names = TRUE)
  for (script in files) {
    source(script)
  }
}
# Adjust path to your local fastTopics code as needed:
source_all_scripts("/dartfs-hpc/rc/home/b/f005d5b/Zhao-labshare/liyang/exploratory2/analysis/fastTopics/github/fastTopics/R")

############################################################
## Parse alpha input (can be scalar or vector)
############################################################
alpha_vec_in <- as.numeric(strsplit(alpha_csv, ",")[[1]])
if (length(alpha_vec_in) == 1) {
  # replicate for all topics
  alpha_vec <- rep(alpha_vec_in, num_topics)
} else {
  # user provided a vector
  if (length(alpha_vec_in) != num_topics) {
    stop("Length of alpha_vec != num_topics.")
  }
  alpha_vec <- alpha_vec_in
}
cat("\nAlpha vector used for Dirichlet:\n")
print(alpha_vec)

############################################################
## 1) Liftover from hg19 -> hg38 at the beginning
############################################################
cat("\n[INFO] Loading reference peak ranges (hg19) from:", ref_file, "...\n")
Hema_MPAL <- readRDS(ref_file)
peak_ranges_df_hg19 <- data.frame(rowRanges(Hema_MPAL)) %>%
  dplyr::filter(seqnames %in% paste0("chr", 1:22))

if (nrow(peak_ranges_df_hg19) < num_peaks) {
  stop("Reference has fewer total peaks than num_peaks requested.")
}

# Liftover to hg38
# chainPath <- "/dartfs/rc/lab/S/Szhao/liyang/liftover/hg19ToHg38.over.chain"
# if (!file.exists(chainPath)) {
#   stop("Chain file not found at: ", chainPath)
# }
chain <- import.chain(liftover_chain)

gr_hg19 <- GRanges(
  seqnames = peak_ranges_df_hg19$seqnames,
  ranges   = IRanges(start=peak_ranges_df_hg19$start, end=peak_ranges_df_hg19$end)
)

cat("\n[INFO] Performing liftOver from hg19 to hg38...\n")
lifted <- liftOver(gr_hg19, chain)

lifted_unlisted <- unlist(lifted)

df_lift <- data.frame(
  old_index = rep(seq_along(lifted), elementNROWS(lifted)),
  seqnames  = as.character(seqnames(lifted_unlisted)),   # coerce from Rle -> character
  start     = as.integer(start(lifted_unlisted)),        # coerce from Rle -> integer
  end       = as.integer(end(lifted_unlisted))           # coerce from Rle -> integer
)
str(df_lift)

df_lift_first <- df_lift %>%
  dplyr::group_by(old_index) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()


peak_ranges_df_hg38 <- df_lift_first %>%
  mutate(seqnames = as.character(seqnames))


cat("Original hg19 intervals:", nrow(peak_ranges_df_hg19),
    "=> Unique mapped hg38 intervals:", nrow(peak_ranges_df_hg38), "\n")

if (nrow(peak_ranges_df_hg38) < num_peaks) {
  stop("After liftover, fewer than num_peaks intervals remain. Cannot sample.")
}

# Now sample 'num_peaks' from the liftover result in hg38
sampled_peaks_idx <- sample(seq_len(nrow(peak_ranges_df_hg38)), num_peaks)
sampled_peaks_hg38 <- peak_ranges_df_hg38[sampled_peaks_idx, ]

cat("\n[INFO] Using these sampled intervals in hg38 for simulation...\n")

############################################################
## 2) Build scATAC data in two modes
##    For both, we create an (num_peaks x num_topics) accessibility matrix
##    but the peak coordinates are now in hg38 from the start.
############################################################

simulate_scATAC_from_bulk <- function(
  bulk_counts,     
  map_topic_to_ct, 
  ratio         = 7.25, # 15.5,
  s_mean        = 40000, 
  num_cells     = 10000,
  alpha_vec     = rep(0.2, 5),
  open_threshold  = rep(5, 5), # Now expects a vector
  cv            = 0 # 0.2 
) {
  
  cat("\n Ratio = ", ratio)
  cat("\n CV = ", cv)

  # --- 1. Helper ---
  simulate_lognormal_f <- function(n, mean_f, cv) {
    if (n == 0) return(numeric(0))
    sigma_sq <- log(1 + cv^2)
    mu <- log(mean_f) - (sigma_sq / 2)
    rlnorm(n = n, meanlog = mu, sdlog = sqrt(sigma_sq))
  }
  
  # --- 2. Setup ---
  num_peaks  <- nrow(bulk_counts)
  num_topics <- length(map_topic_to_ct)
  
  # Create the 0/1 assignment matrix
  peak_assignments <- matrix(0L, nrow=num_peaks, ncol=num_topics)
  
  for (topic in seq_len(num_topics)) {
    ct <- map_topic_to_ct[topic]
    thresh <- open_threshold[topic] # Use specific threshold for this topic
    
    # Identify which peaks are open for this specific cell type/topic
    is_open <- bulk_counts[, ct] > thresh
    peak_assignments[is_open, topic] <- 1L
  }

  # --- 3. The Simplified Logic (Vector Recycling) ---
  prop_peak <- mean(colSums(peak_assignments)/num_peaks)
  cat("\nproportion of peaks: ", prop_peak)
  f_nonpeak_mean <- (1/num_peaks) / ( prop_peak * ratio + (1-prop_peak) * 1) # 4e-07 
  cat("\nf_nonpeak_mean: ", f_nonpeak_mean)
  f_peak_mean    <- ratio * f_nonpeak_mean
  cat("\nf_peak_mean: ", f_peak_mean)
  
  # Generate ONE vector of rates for all peaks (Rows)
  # This creates peak-specific noise, but assumes a peak has 
  # the same "potential" regardless of which topic uses it.
  f_bg_vec   <- simulate_lognormal_f(n = num_peaks, f_nonpeak_mean, cv)
  f_open_vec <- simulate_lognormal_f(n = num_peaks, f_peak_mean, cv)
  
  # Use R's matrix math to broadcast vectors
  # R fills matrices column-by-column, so a vector of length 'nrow' 
  # lines up perfectly with the columns.
  accessibility_probs <- (peak_assignments * f_open_vec) + 
                         ((1 - peak_assignments) * f_bg_vec)

  # --- 4. Library Size & L ---
  cat("\ns_mean: ", s_mean)
  mu_s <- log10(s_mean)
  sigma_s <- 0.173
  s <- ceiling(10^rnorm(num_cells, mu_s, sigma_s)) 

  L <- gtools::rdirichlet(num_cells, alpha_vec)
  L_s <- L * s

  # --- 5. Generate Counts ---
  # F_scaled <- accessibility_probs * s_mean
  count_matrix <- fastTopics:::generate_poisson_nmf_counts(accessibility_probs, L_s)

  # --- 6. Return ---
  list(
    count_matrix        = count_matrix,
    accessibility_probs = accessibility_probs, 
    L                   = L,
    peak_assignments    = peak_assignments
  )
}

simulate_distinct_fastTopics_scATAC3 <- function(
  num_cells,
  num_peaks,
  num_topics,
  ratio      = 7.25, # 15.5
  alpha_vec  = rep(0.2, 5)
) {
  # Dirichlet
  L <- gtools::rdirichlet(num_cells, alpha_vec)

  # Each peak => 1 topic
  peak_assignments <- sample.int(num_topics, num_peaks, replace=TRUE)

  # accessibility
  accessibility_probs <- matrix(0, nrow = num_peaks, ncol = num_topics)
  f_j0 <- 5.218526e-07 # 1 / (3e9 / 500)
  f_jk <- ratio * f_j0

  for (topic in seq_len(num_topics)) {
    assigned_peaks <- which(peak_assignments == topic)
    accessibility_probs[assigned_peaks, topic] <- f_jk
    non_assigned_peaks <- setdiff(seq_len(num_peaks), assigned_peaks)
    accessibility_probs[non_assigned_peaks, topic] <- f_j0
  }

  mu <- log10(s_mean)
  sigma <- 0.173
  s <- ceiling(10^rnorm(num_cells, mu, sigma)) * 1

  count_matrix <- fastTopics:::generate_multinom_topic_model_counts(accessibility_probs, L, s)
  list(
    count_matrix        = count_matrix,
    accessibility_probs = accessibility_probs,
    L                   = L,
    peak_assignments    = peak_assignments
  )
}

result <- NULL

if (!bulk_mode) {
  cat("\n[INFO] Using 'simulate_distinct_fastTopics_scATAC3' with alpha...\n")

  # Distinct topics simulation:
  result <- simulate_distinct_fastTopics_scATAC3(
    num_cells  = num_cells,
    num_peaks  = num_peaks,
    num_topics = num_topics,
    ratio      = 7.25, # 15.5,
    alpha_vec  = alpha_vec
  )
} else {
  cat("\n[INFO] Using 'simulate_scATAC_from_bulk' with alpha & open_threshold...\n")

  if (is.na(bulk_counts_rds) || is.na(map_topic_csv)) {
    stop("bulk_mode=TRUE requires bulk_counts_rds path AND map_topic_csv (comma-separated).")
  }
  if (!file.exists(bulk_counts_rds)) {
    stop("bulk_counts_rds file not found: ", bulk_counts_rds)
  }

  cat("\nReading bulk_counts from:", bulk_counts_rds, "...\n")
  bulk_counts_full <- readRDS(bulk_counts_rds)
  bulk_counts_full <- as.matrix(bulk_counts_full)
  if (!is.matrix(bulk_counts_full)) {
    stop("bulk_counts_rds did not produce a matrix. Check your file.")
  }
  total_bulk_peaks <- nrow(bulk_counts_full)
  cat("bulk_counts_full has", total_bulk_peaks, "peaks.\n")

  if (num_peaks > total_bulk_peaks) {
    stop("Requested num_peaks=", num_peaks,
         " but bulk coverage only has ", total_bulk_peaks)
  }

  cat("Sampling 'num_peaks' rows from bulk_counts_full...\n")
  sampled_idx <- sample(seq_len(total_bulk_peaks), num_peaks)
  bulk_counts <- bulk_counts_full[sampled_idx, ]

  cat("\nParsing map_topic_to_ct from:", map_topic_csv, "...\n")
  map_topic_vec <- as.integer(strsplit(map_topic_csv, ",")[[1]])
  cat("map_topic_to_ct =>", map_topic_vec, "\n")

  result <- simulate_scATAC_from_bulk(
    bulk_counts      = bulk_counts,
    map_topic_to_ct  = map_topic_vec,
    ratio           = 7.25, # 15.5
    s_mean          = 20000, # 20000; 27706
    num_cells       = num_cells,
    alpha_vec       = alpha_vec,
    open_threshold  = open_threshold_vec,
    cv              = 0.2 # 0
  )
}

############################################################
## 3) Summarize & Save
############################################################
count_matrix        <- result$count_matrix
accessibility_probs <- result$accessibility_probs
peak_assignments    <- result$peak_assignments
L                   <- result$L

cat("\nSample of Simulated scATAC Count Matrix:\n")
print(count_matrix[1:5, 1:5])
cat("\nNumber of topics in final simulation:", ncol(accessibility_probs), "\n")

# We have 'sampled_peaks_hg38' as the liftover-hg38 intervals
if (ncol(count_matrix) != nrow(sampled_peaks_hg38)) {
  
  stop("Mismatch between # columns in count_matrix vs. # liftover intervals.")
  
}
peak_ids <- paste0(sampled_peaks_hg38$seqnames, ":", sampled_peaks_hg38$start, "-", sampled_peaks_hg38$end)
colnames(count_matrix) <- peak_ids

# Build SummarizedExperiment in hg38
peak_granges_hg38 <- GRanges(
  seqnames = sampled_peaks_hg38$seqnames,
  ranges   = IRanges(start=sampled_peaks_hg38$start, end=sampled_peaks_hg38$end)
)
count_matrix_t <- t(count_matrix)
se <- SummarizedExperiment(
  assays    = list(counts = count_matrix_t),
  rowRanges = peak_granges_hg38,
  colData   = DataFrame(cell = paste0("Cell", seq_len(num_cells)))
)

# Create output directory
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# truncating fractions of cells/peaks in name
save(count_matrix, L, accessibility_probs, peak_assignments,
     file = file.path(output_dir, sprintf("sim_scATAC_%dKCx%dKP_%sT.RData",
                                      as.integer(num_cells %/% 1000),
                                      as.integer(num_peaks %/% 1000),
                                      num_topics)))
sparse_matrix <- Matrix(count_matrix, sparse = TRUE)
saveRDS(sparse_matrix,
        file.path(output_dir, sprintf("count_matrix_%sKCx%sKP_%sT.rds",
                                      as.integer(num_cells %/% 1000),
                                      as.integer(num_peaks %/% 1000),
                                      num_topics)))
saveRDS(se,
        file.path(output_dir, sprintf("SE_%sKCx%sKP_%sT.rds",
                                      as.integer(num_cells %/% 1000),
                                      as.integer(num_peaks %/% 1000),
                                      num_topics)))

cat("\n[INFO] Simulation completed with user-specified alpha & open_threshold!\n")

############################################################
## 4) Create annotation for simulating GWAS phenotype
############################################################
num_peaks_observed <- ncol(count_matrix)
topics_annot <- matrix(0L, nrow=num_peaks_observed, ncol=num_topics)
topics <- paste0("k", seq_len(num_topics))
colnames(topics_annot) <- topics

print(class(peak_assignments))
if (is.matrix(peak_assignments)) {
  # Bulk-based => peak_assignments is (peaks x topics)
  if (!all(dim(peak_assignments) == c(num_peaks_observed, num_topics))) {
    stop("peak_assignments has unexpected dims in bulk mode.")
  }
  topics_annot <- peak_assignments
} else {
  # Distinct => peak_assignments is integer vector
  if (length(peak_assignments) != num_peaks_observed) {
    stop("peak_assignments length mismatch in distinct mode.")
  }
  row_idx <- seq_len(num_peaks_observed)
  col_idx <- peak_assignments
  topics_annot[cbind(row_idx, col_idx)] <- 1L
}

# Append the final peak positions (hg38)
topics_annot_df <- cbind(
  as.data.frame(topics_annot),
  data.frame(
    seqnames = sampled_peaks_hg38$seqnames,
    start    = sampled_peaks_hg38$start,
    end      = sampled_peaks_hg38$end
  )
)
colnames(topics_annot_df) <- c(topics, "seqnames", "start", "end")

generate_bed_files <- function(df, topics, outputdir) {
  for (topic in topics) {
    df_subset <- df[df[[topic]] == 1, c("seqnames","start","end")]
    if (nrow(df_subset) > 0) {
      write.table(
        df_subset,
        file = file.path(outputdir, paste0(topic, "_annotations.bed")),
        quote=FALSE, sep="\t", row.names=FALSE, col.names=FALSE
      )
    } else {
      warning("No peaks for ", topic, " => no BED file.")
    }
  }
}

generate_bed_files(topics_annot_df, topics, output_dir)

cat("\n[INFO] BED annotation files (hg38) created for each topic.\n")
