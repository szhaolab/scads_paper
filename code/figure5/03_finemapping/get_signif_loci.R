#!/usr/bin/env Rscript
##############################################################################
# get_signif_loci.R
# Identify significant GWAS loci (p <= 5e-8) within LD blocks and write
# a BED-format loci file for downstream SuSiE fine-mapping.
#
# All loci with at least one genome-wide significant SNP are retained.
#
# Usage:
#   Rscript get_signif_loci.R \
#       <sumstats_file>   # PolyFUN-formatted sumstats (.txt.gz); needs chr, pos, snp, pval columns
#       <ldblocks_file>   # LD blocks BED file (no header: chr start end name)
#       <output_file>     # Output BED file with significant loci (no header)
##############################################################################

suppressMessages(library(tidyverse))
suppressMessages(library(GenomicRanges))
suppressMessages(library(plyranges))

make_ranges <- function(seqname, start, end) {
  GRanges(seqnames = seqname, ranges = IRanges(start = start, end = end))
}

assign_locus_snp <- function(cleaned.sumstats, ldBed) {

  cleaned.sumstats <- cleaned.sumstats %>% drop_na()
  cleaned.sumstats <- cleaned.sumstats[cleaned.sumstats$pval > 0, ]

  ldRanges <- make_ranges(ldBed$X1, ldBed$X2, ldBed$X3)
  ldRanges <- dplyr::mutate(ldRanges, locus = ldBed$X4)

  snpRanges <- GRanges(
    seqnames = cleaned.sumstats$chr,
    ranges   = IRanges(
      start = cleaned.sumstats$pos,
      end   = cleaned.sumstats$pos,
      names = cleaned.sumstats$snp
    )
  )
  snpRanges <- dplyr::mutate(snpRanges, snp = names(snpRanges))

  snp.ld.overlap <- plyranges::join_overlap_inner(snpRanges, ldRanges)
  snp.ld.block   <- as_tibble(snp.ld.overlap@elementMetadata)

  # Some SNPs fall on LD block boundaries — keep first assignment
  snp.ld.block <- snp.ld.block[!duplicated(snp.ld.block$snp), ]

  inner_join(cleaned.sumstats, snp.ld.block, by = "snp")
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript get_signif_loci.R <sumstats_file> <ldblocks_file> <output_file>")
}

sumstats_file <- args[1]
ldblocks_file <- args[2]
out_file      <- args[3]

message("Loading sumstats: ", sumstats_file)
sumstats <- vroom::vroom(sumstats_file, col_names = TRUE, show_col_types = FALSE)

message("Loading LD blocks: ", ldblocks_file)
ldblocks <- vroom::vroom(ldblocks_file, col_names = FALSE, show_col_types = FALSE)

message("Assigning SNPs to LD blocks...")
cleaned <- assign_locus_snp(sumstats, ldblocks)

# Identify loci with at least one genome-wide significant SNP
signif_loci <- cleaned %>%
  group_by(locus) %>%
  summarise(n_signif = sum(pval <= 5e-8)) %>%
  filter(n_signif > 0)

message(sprintf("Found %d significant loci (p <= 5e-8)", nrow(signif_loci)))

sig_loci_df <- ldblocks[ldblocks$X4 %in% signif_loci$locus, ]

message(sprintf("Writing %d loci to: %s", nrow(sig_loci_df), out_file))
vroom::vroom_write(sig_loci_df, out_file, col_names = FALSE)
message("Done.")
