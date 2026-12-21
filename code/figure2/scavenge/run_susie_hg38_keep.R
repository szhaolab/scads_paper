#!/usr/bin/env Rscript
# run_susie_hg38_keep.R -- step 2 of 04_scavenge_one.sh: SuSiE (susie_rss) in each selected LD block of one chromosome,
# with the block's UK Biobank LD matrix.
# Reads the block-annotated summary statistics, the LD-block map (chr, start, end, block ID, LD matrix .RDS, SNP list
# .Rvar) and the selected blocks. Writes <outprefix>_chr<chr>_L<L>_susie.txt.gz (input columns plus pip).
suppressMessages({
  library(dplyr)
  library(vroom)
  library(susieR)
  library(readr)
})

# -----------------------------------------------------------------------------
# getLDMatrix: Loads a correlation matrix from an .RDS file and (if needed)
# loads SNP IDs from a corresponding Rvar file.
#
# The chunkmap data frame must have columns:
#    chr, start, end, chunkID, fullpath, varpath
#
#   - fullpath: the path to the RDS file containing the correlation matrix.
#   - varpath:  the path to the Rvar file that contains SNP IDs.
#
# The .RDS file is assumed to either be a list containing:
#    Robj$R       => correlation matrix
#    Robj$snpNames=> vector of SNP IDs
#
# or simply a correlation matrix.
# -----------------------------------------------------------------------------
getLDMatrix <- function(chunkID, chunkmap) {
  row <- chunkmap[ chunkmap$chunkID == chunkID, ]
  if(nrow(row) == 0) {
    message("No matching row in chunkmap for ", chunkID)
    return(NULL)
  }
  ldfile <- row$fullpath
  if(!file.exists(ldfile)) {
    message("LD file not found at ", ldfile)
    return(NULL)
  }
  cat("Loading correlation from:", ldfile, "\n")
  Robj <- readRDS(ldfile)
  
  # If Robj is a matrix (and not a list), then try to extract rownames or load var file.
  if(is.matrix(Robj)) {
    snpNames <- rownames(Robj)
    if(is.null(snpNames) || length(snpNames) == 0) {
      # If no rownames, try to load SNP IDs from the Rvar file
      if("varpath" %in% colnames(row) && file.exists(row$varpath)) {
        cat("Loading SNP IDs from var file:", row$varpath, "\n")
        var_df <- read_tsv(row$varpath, col_names = TRUE)
        # Assuming the SNP IDs are in a column named "id"
        snpNames <- var_df$id
      } else {
        message("No SNP IDs available from Robj or var file for chunk ", chunkID)
        return(NULL)
      }
    }
    # Wrap the matrix in a list with snpNames.
    Robj <- list(R = Robj, snpNames = snpNames)
  } else {
    # If Robj is a list but doesn't have "snpNames", try to load from var file.
    if(!("snpNames" %in% names(Robj)) || length(Robj$snpNames) == 0) {
      if("varpath" %in% colnames(row) && file.exists(row$varpath)) {
        cat("Loading SNP IDs from var file:", row$varpath, "\n")
        var_df <- read_tsv(row$varpath, col_names = TRUE)
        Robj$snpNames <- var_df$id
      } else {
        message("No snpNames found in Robj and no valid var file provided for chunk ", chunkID)
        return(NULL)
      }
    }
  }
  
  return(Robj)
}

# -----------------------------------------------------------------------------
# run_susie_chunk: Runs SuSiE on a subset of sumstats for a single chunk.
#
# subdf: Data frame of SNPs in that chunk (with columns "snp" and "zscore").
# Robj: A list with Robj$R (correlation matrix) and Robj$snpNames (SNP IDs).
# L:    Number of causal components.
# -----------------------------------------------------------------------------
run_susie_chunk <- function(subdf, Robj, L=1) {
  if(nrow(subdf) < 2) {
    cat("No SNPs or just 1 SNP => skipping\n")
    return(NULL)
  }
  
  if(!("R" %in% names(Robj))) {
    message("No R matrix found in Robj => skipping chunk.")
    return(NULL)
  }
  if(!("snpNames" %in% names(Robj))) {
    message("No snpNames found in Robj => skipping chunk.")
    return(NULL)
  }
  
  commonSNPs <- intersect(subdf$snp, Robj$snpNames)
  if(length(commonSNPs) < 2) {
    cat("Fewer than 2 SNPs in common => skipping\n")
    return(NULL)
  }
  
  sub.df2 <- subdf[subdf$snp %in% commonSNPs, ]
  idx <- match(sub.df2$snp, Robj$snpNames)
  
  Rsubset <- Robj$R[idx, idx, drop=FALSE]
  zhat <- sub.df2$zscore
  
  res <- susie_rss(z = zhat, R = Rsubset, L = L)
  
  # Instead of returning only a subset of columns, we return all columns from sub.df2 plus the pip.
  out <- cbind(sub.df2, pip = res$pip)
  return(out)
}

# -----------------------------------------------------------------------------
# Main Script
#
# Usage: run_susie_hg38.R <annot_sumstats> <chunk_bed> <sig_loci_file> <outprefix> <chrom> <L>
#
# - annot_sumstats: Annotated sumstats file with a column "locus" (renamed to "chunkID").
# - chunk_bed: A BED file with 6 columns: chr, start, end, chunkID, fullpath, varpath.
# - sig_loci_file: A file of significant loci (columns: chr, start, end, chunkID).
# - outprefix: Output prefix for results.
# - chrom: Chromosome (e.g., "1")
# - L: Number of causal components for SuSiE.
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly=TRUE)
if(length(args) < 6) {
  cat("Usage: run_susie_hg38.R <annot_sumstats> <chunk_bed> <sig_loci_file> <outprefix> <chrom> <L>\n")
  quit(save='no', status=1)
}

sumstats_file <- args[1]   # e.g., "SIM_chunk_sumstats.txt.gz"
chunkbed_file <- args[2]   # e.g., "ukb_chunks_hg38_wpath.bed" (with 6 columns)
sig_loci_file <- args[3]   # e.g., "SIM_signif_loci.txt"
outprefix     <- args[4]
chrom         <- args[5]
Lval          <- as.integer(args[6])

cat("Reading sumstats from:", sumstats_file, "\n")
susie.df <- vroom::vroom(sumstats_file, delim="\t")

# Rename 'locus' to 'chunkID' if necessary.
if("locus" %in% colnames(susie.df)) {
  susie.df <- susie.df %>% rename(chunkID = locus)
}

# Filter to the chromosome of interest (assumes sumstats$chr is numeric).
susie.df <- susie.df %>% filter(chr == as.numeric(chrom))
cat("Number of SNPs after filtering to chr", chrom, ":", nrow(susie.df), "\n")

# Read the chunk map (expecting 6 columns: chr, start, end, chunkID, fullpath, varpath).
chunkmap <- read_tsv(chunkbed_file, col_names=c("chr","start","end","chunkID","fullpath","varpath"))
cat("Number of chunk entries in chunkmap:", nrow(chunkmap), "\n")

# Read the significant loci file (assumed columns: chr, start, end, chunkID).
sig_loci_df <- read_tsv(sig_loci_file, col_names=c("chr","start","end","chunkID"))
sigchunks <- unique(sig_loci_df$chunkID)
cat("Number of significant chunks:", length(sigchunks), "\n")

# Restrict sumstats to only significant chunks.
all_chunks <- unique(susie.df$chunkID)
chunks <- intersect(all_chunks, sigchunks)
cat("After restricting to significant loci, number of chunkIDs in sumstats (chr", chrom, "):", length(chunks), "\n")

allres <- list()
for(ch in chunks) {
  cat("\nProcessing chunk:", ch, "\n")
  sub.df <- susie.df %>% filter(chunkID == ch)
  
  Robj <- getLDMatrix(ch, chunkmap)
  if(is.null(Robj)) { 
    cat("No R object for chunk", ch, " => skipping\n")
    next
  }
  
  res_df <- run_susie_chunk(sub.df, Robj, L = Lval)
  if(!is.null(res_df)) {
    res_df$chunkID <- ch
    allres[[ch]] <- res_df
  }
}

finalres <- do.call(rbind, allres)
if(is.null(finalres)) finalres <- data.frame()
outfn <- paste0(outprefix, "_chr", chrom, "_L", Lval, "_susie.txt.gz")
vroom::vroom_write(finalres, outfn, delim="\t")
cat("Wrote final SuSiE results to:", outfn, "\n")
