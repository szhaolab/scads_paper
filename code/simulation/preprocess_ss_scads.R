#!/usr/bin/env Rscript
library(tidyverse)
library(rtracklayer)

############################################################
## 0) Parse Command-Line Arguments
############################################################
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: preprocess_ss_scads.R <sumstats_hg19> <cols_csv> <outName> <chainFile_hg19ToHg38>")
}

sumstats_file <- args[1]  # e.g. "z_stat_all.snpgwas.txt" (hg19)
cols      <- args[2]  # e.g. "chrom,pos,b,SE,alt,ref,id,p"
out_name      <- args[3]  # e.g. "SIM_sumstats.txt.gz"
chain_file    <- args[4]  # e.g. "/dartfs/rc/lab/S/Szhao/liyang/liftover/hg19ToHg38.over.chain"

# parse columns
cols.to.keep <- unlist(strsplit(cols, ","))

cat("[INFO] Reading summary stats from:", sumstats_file, "\n")
sumstats <- vroom::vroom(sumstats_file, col_names = TRUE)

############################################################
## 1) LiftOver Function
############################################################
liftover_hg19_to_hg38 <- function(GWAS, path_to_chain) {
  # Import chain file
  hg19_to_hg38 <- rtracklayer::import.chain(path_to_chain)

  # Ensure 'CHR' has 'chr' prefix so that liftOver recognizes it
  if (!stringr::str_detect(GWAS$CHR[1], "^chr")) {
    GWAS <- GWAS %>%
      dplyr::mutate(CHR = stringr::str_c("chr", CHR))
  }

  # Convert input DF -> GRanges
  GWAS_GR <- GenomicRanges::makeGRangesFromDataFrame(
    GWAS,
    keep.extra.columns = TRUE,
    ignore.strand = TRUE,
    seqinfo = NULL,
    seqnames.field = "CHR",
    start.field    = "BP",
    end.field      = "BP",
    starts.in.df.are.0based = FALSE
  )

  # Perform liftOver
  lifted <- rtracklayer::liftOver(GWAS_GR, hg19_to_hg38)
  # unlist result & convert back to a data.frame
  GWAS_hg38 <- unlist(lifted) %>%
    as.data.frame() %>%
    dplyr::rename(CHR = seqnames, BP = start) %>%
    dplyr::select(-end, -width, -strand) %>%
    # Remove "chr" prefix for final output
    dplyr::mutate(CHR = stringr::str_replace(CHR, "^chr", ""))

  return(GWAS_hg38)
}

############################################################
## 2) Clean/Reformat Function
##    (Same as your original clean_sumstats, slightly adapted)
############################################################
clean_sumstats <- function(sumstats, cols.to.keep) {
  stopifnot(!is.null(sumstats))
  stopifnot(length(cols.to.keep) == 8)

  chr  <- cols.to.keep[1]
  pos  <- cols.to.keep[2]
  beta <- cols.to.keep[3]
  se   <- cols.to.keep[4]
  a0   <- cols.to.keep[5]
  a1   <- cols.to.keep[6]
  rs   <- cols.to.keep[7]
  pval <- cols.to.keep[8]

  # Extract relevant columns
  clean.sumstats <- sumstats[, c(chr, pos, beta, se, a0, a1, rs, pval)]
  head(clean.sumstats)
  colnames(clean.sumstats) <- c("chr", "pos", "beta", "se", "a0", "a1", "snp", "pval")

  # drop XY chromosomes, keep only autosomes 1-22
  clean.sumstats <- clean.sumstats[!(clean.sumstats$chr %in% c("X","Y")), ]
  head(clean.sumstats)

  # convert chr => integer
  clean.sumstats$chr <- as.integer(clean.sumstats$chr)

  # convert -log10 pval => pval
  # clean.sumstats$pval <- as.numeric(clean.sumstats$pval)
  # clean.sumstats$pval <- 10^(-clean.sumstats$pval)

  # Compute Z-scores
  zscore <- clean.sumstats$beta / clean.sumstats$se
  clean.sumstats$zscore <- zscore

  # remove any NA z-scores
  clean.sumstats <- clean.sumstats[!is.na(zscore), ]

  # keep only A/C/T/G (no indels)
  nucs <- c("A","C","T","G")
  bol  <- (toupper(clean.sumstats$a0) %in% nucs) & (toupper(clean.sumstats$a1) %in% nucs)
  clean.sumstats <- clean.sumstats[bol, ]

  # sort by chr/pos
  clean.sumstats <- clean.sumstats[order(clean.sumstats$chr, clean.sumstats$pos), ]

  # drop duplicates
  chrpos <- paste0(clean.sumstats$chr, "_", clean.sumstats$pos)
  clean.sumstats <- clean.sumstats[!duplicated(chrpos), ]

  return(clean.sumstats)
}


############################################################
## 3) LiftOver from hg19 -> hg38
############################################################
cat("[INFO] Liftover from hg19 -> hg38 using chain:", chain_file, "\n")

# We expect sumstats to have columns that map to "CHR" & "BP" for liftover
# => you can rename them or do minimal reformat so your function can find them
tmp_gwas <- sumstats %>%
  dplyr::rename(CHR = !!sym(cols.to.keep[1]),
                BP  = !!sym(cols.to.keep[2]))

lifted_sumstats <- liftover_hg19_to_hg38(tmp_gwas, chain_file)

# Now join back the other columns in "sumstats"
# Because only CHR & BP changed, we can do an inner join on row index or snp ID if present
# For simplicity, let's do a row index if no unique ID is guaranteed
# But better is to do an inner join on your SNP ID if it's present & unique
# For example, if the 7th col is 'id' => we can do a left_join:
#   (BUT only works if all old coords exist in new?)
# We'll do a simpler approach: we keep row order by cbind or something.
# We'll assume the # of lines matched exactly. If not, we have to do a more robust approach.

# If the # of lines doesn't match, you have multi/no mapping. For now let's do a trivial approach:
if (nrow(lifted_sumstats) == nrow(tmp_gwas)) {
  # We can cbind them if they are in the same order. But they won't be in the same order necessarily.
  # We do a simple row index approach:
  lifted_sumstats <- lifted_sumstats %>%
    mutate(row_index = row_number())

  # The "tmp_gwas" also has row_index
  tmp_gwas <- tmp_gwas %>%
    mutate(row_index = row_number())

  # Join them so we keep the new CHR/BP but old columns too
  merged <- tmp_gwas %>%
    select(-CHR, -BP) %>%
    inner_join(lifted_sumstats, by="row_index")

  # merged => CHR, BP, row_index, plus all the old columns
  # rename them to the user-chosen colnames so the next step can pick them
  # We'll rename "CHR" -> the original col in "cols.to.keep[1]" => e.g. "chrom"
  # We'll rename "BP"  -> the original col in "cols.to.keep[2]" => e.g. "pos"
  # Then the next step can find it
  merged <- merged %>%
    rename(
      !!cols.to.keep[1] := CHR,
      !!cols.to.keep[2] := BP
    ) %>%
    select(-row_index)
} else {
  cat("[WARNING] After liftover, row counts differ! Possibly multi-mapping or lost SNPs.\n")
  cat("[WARNING] We'll proceed only with new coords & carry minimal columns.\n")
  # We'll keep "CHR" "BP" plus the old row_number as "row_index"
  merged <- lifted_sumstats
  colnames(merged)[colnames(merged) == "CHR"] <- cols.to.keep[1]
  colnames(merged)[colnames(merged) == "BP"]  <- cols.to.keep[2]
}

cat("[INFO] Now cleaning the sumstats after liftover ...\n")

############################################################
## 4) Clean the sumstats with final function
############################################################
cleaned_sumstats <- clean_sumstats(merged, cols.to.keep)

cat("[INFO] Writing output to:", out_name, "\n")
vroom::vroom_write(cleaned_sumstats, out_name)

cat("[INFO] Done!\n")
