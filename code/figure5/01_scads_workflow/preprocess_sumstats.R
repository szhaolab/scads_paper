#!/usr/bin/env Rscript
# preprocess_sumstats.R -- SCADS workflow step 2: GWAS summary statistics in the SCADS format (chr, pos, beta, se, a0, a1,
# snp, pval, zscore; SNVs only, one SNP per position). Called by the Snakefile in this folder.
library(tidyverse)
library(rtracklayer)

############################################################
## 0) Parse Command-Line Arguments
############################################################
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: preprocess_ss_scads.R <sumstats_hg19> <cols_csv> <outName> <chainFile_hg19ToHg38> [liftover_flag]")
}

sumstats_file <- args[1]    # e.g. "z_stat_all.snpgwas.txt" (hg19)
cols           <- args[2]    # e.g. "chrom,pos,b,SE,alt,ref,id,p"
out_name       <- args[3]    # e.g. "SIM_sumstats.txt.gz"
chain_file     <- args[4]    # e.g. "/path/to/hg19ToHg38.over.chain"
liftover_flag  <- if (length(args) >= 5) as.logical(args[5]) else TRUE

# parse columns
cols.to.keep <- strsplit(cols, ",")[[1]]

cat("[INFO] sumstats:       ", sumstats_file, "\n",
    "[INFO] columns:        ", paste(cols.to.keep, collapse=","), "\n",
    "[INFO] output:         ", out_name, "\n",
    "[INFO] chain file:     ", chain_file, "\n",
    "[INFO] liftover_flag:  ", liftover_flag, "\n\n")

############################################################
## 1) Read & Rename for LiftOver
############################################################
sumstats <- vroom::vroom(sumstats_file, col_names = TRUE)

orig_chr <- cols.to.keep[1]
orig_pos <- cols.to.keep[2]

tmp_gwas <- sumstats
names(tmp_gwas)[ names(tmp_gwas) == orig_chr] <- "CHR"
names(tmp_gwas)[ names(tmp_gwas) == orig_pos] <- "BP"
rm(sumstats)

############################################################
## 2) LiftOver Function (using base R for renaming)
############################################################
liftover_hg19_to_hg38 <- function(GWAS, chain_path) {
  ch <- import.chain(chain_path)
  if (!grepl("^chr", GWAS$CHR[1], ignore.case=TRUE)) {
    GWAS$CHR <- paste0("chr", GWAS$CHR)
  }
  gr <- makeGRangesFromDataFrame(GWAS,
    keep.extra.columns = TRUE,
    ignore.strand       = TRUE,
    seqnames.field      = "CHR",
    start.field         = "BP",
    end.field           = "BP"
  )
  lifted_list <- liftOver(gr, ch)
  df <- as.data.frame(unlist(lifted_list), stringsAsFactors = FALSE)

  # use base R to rename seqnames → CHR, start → BP
  if (!("seqnames" %in% colnames(df)) || !("start" %in% colnames(df))) {
    stop("liftOver result missing expected 'seqnames' or 'start' columns")
  }
  df$CHR <- sub("^chr", "", df[["seqnames"]], ignore.case = TRUE)
  df$BP  <- df[["start"]]

  # drop the now-unneeded columns
  drop.cols <- intersect(colnames(df), c("seqnames","start","end","width","strand"))
  df <- df[ , setdiff(colnames(df), drop.cols), drop = FALSE ]

  return(df)
}

############################################################
## 3) Conditionally do liftover
############################################################
if (liftover_flag) {
  cat("[INFO] Performing liftover \n")
  lifted <- liftover_hg19_to_hg38(tmp_gwas, chain_file)

  if (nrow(lifted) == nrow(tmp_gwas)) {
    tmp_gwas$.row <- seq_len(nrow(tmp_gwas))
    lifted$.row  <- seq_len(nrow(lifted))
    merged <- inner_join(
      select(tmp_gwas, -.row, -CHR, -BP),
      lifted,
      by = ".row"
    ) %>% select(-.row)
  } else {
    warning("[WARN] liftover changed row count – proceeding with lifted-only columns")
    merged <- lifted
  }
} else {
  cat("[INFO] Skipping liftover, using original hg19 coords.\n")
  merged <- tmp_gwas
  # rename back if needed
  # names(merged)[ names(merged) == "CHR" ] <- orig_chr
  # names(merged)[ names(merged) == "BP"  ] <- orig_pos
}

############################################################
## 4) Restore original names & fix make.names munging
############################################################
# restore original chr/pos columns if renamed
if (orig_chr != "CHR"){
  merged[[ orig_chr ]] <- merged$CHR
  merged$CHR <- NULL
}
if (orig_pos != "BP"){
  merged[[ orig_pos ]] <- merged$BP
  merged$BP  <- NULL
}

# undo any make.names munging for all cols.to.keep
safe.names <- make.names(cols.to.keep)
for (i in seq_along(cols.to.keep)) {
  from <- safe.names[i]; to <- cols.to.keep[i]
  if (from %in% names(merged) && from != to) {
    names(merged)[ names(merged)==from ] <- to
  }
}

############################################################
## 5) Clean & reformat
############################################################
clean_sumstats <- function(sumstats, cols.to.keep){
  
  stopifnot(!is.null(sumstats))
  stopifnot(length(cols.to.keep) == 8)
  
  chr <- cols.to.keep[1]
  pos <- cols.to.keep[2]
  beta <- cols.to.keep[3]
  se <- cols.to.keep[4]
  a0 <- cols.to.keep[5]
  a1 <- cols.to.keep[6]
  rs <- cols.to.keep[7]
  pval <- cols.to.keep[8]
  
  # keep SNPs in 1kg
  #sumstats <- inner_join(sumstats, snps.to.keep, by=rs)
  # Extract relevant columns
  clean.sumstats <- sumstats[ ,c(chr, pos, beta, se, a0, a1, rs, pval)]
  colnames(clean.sumstats) <- c('chr','pos','beta','se','a0','a1','snp', 'pval')
  
  # drop XY chromosomes
  clean.sumstats <- clean.sumstats[!(clean.sumstats$chr %in% c("X","Y")), ]

  # make chromosomes integers
  clean.sumstats$chr <- as.integer(clean.sumstats$chr)

  # ensure pval is numeric (in case it was read as character)
  clean.sumstats$pval <- as.numeric(clean.sumstats$pval)

  # if the largest “p‐value” is >1, assume it's really –log10(p) and convert
  if (max(clean.sumstats$pval, na.rm = TRUE) > 1.5) {
    clean.sumstats$pval <- 10^(-clean.sumstats$pval)
  }
  
  # Compute Zscores
  zscore <- clean.sumstats$beta/clean.sumstats$se
  clean.sumstats['zscore'] <- zscore
  clean.sumstats <- clean.sumstats[!is.na(zscore),]
  
  # Keep SNPs only, no indels
  clean.sumstats$a0 = toupper(substr(clean.sumstats$a0, 1,1))
  clean.sumstats$a1 = toupper(substr(clean.sumstats$a1, 1,1))
  nucs <- c('A','C','T','G')
  #nucs <- c('a','c','t','g')
  bol <- (clean.sumstats$a0 %in% nucs) & (clean.sumstats$a1 %in% nucs)
  clean.sumstats <- clean.sumstats[bol,]

  # sort by chromosome and position
  clean.sumstats <- clean.sumstats[order(clean.sumstats$chr, clean.sumstats$pos), ]
  
  # drop duplicate SNPs
  chrpos <- paste0(clean.sumstats$chr, '_', clean.sumstats$pos)
  clean.sumstats <- clean.sumstats[!duplicated(chrpos), ]

  # remove rows with na values 
  # clean.sumstats <- na.omit(clean.sumstats)
    
  return(clean.sumstats)
}

cat("[INFO] Cleaning sumstats...\n")
cleaned <- clean_sumstats(merged, cols.to.keep)

cat("[INFO] Writing to ", out_name, "...\n")
vroom::vroom_write(cleaned, out_name)

cat("[INFO] Done.\n")
