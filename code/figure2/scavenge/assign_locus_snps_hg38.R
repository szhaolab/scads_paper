#!/usr/bin/env Rscript
# assign_locus_snps_hg38.R -- step 1 of 04_scavenge_one.sh: assigns GWAS SNPs (hg38) to LD blocks and lists the blocks
# with at least one SNP at p <= 1e-6.
# Reads <sumstats> (chr, pos, snp, pval, ...) and <ldblocks> (chr, start, end, block ID).
# Writes <outprefix>_signif_loci.txt (selected blocks) and <outprefix>_chunk_sumstats.txt.gz (SNPs with their block).
suppressMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(plyranges)
  library(vroom)
})

## Functions
make_ranges <- function(seqname, start, end) {
  GRanges(seqnames = seqname, ranges = IRanges(start = start, end = end))
}

assign_locus_snp <- function(cleaned_sumstats, ldBed) {
  # Remove NAs, skip pval==0 rows if you want
  cleaned_sumstats <- cleaned_sumstats %>% drop_na()
  
  # Build a GRanges from the ldBed (which is presumably in hg38).
  # We assume ldBed has columns: X1=chr, X2=start, X3=end, X4=blockID
  ldBed$X1 <- gsub("^chr", "", ldBed$X1)
  ldRanges <- make_ranges(ldBed$X1, ldBed$X2, ldBed$X3) %>%
    plyranges::mutate(locus = ldBed$X4)
  
  # Summaries: columns "chr","pos","pval","snp", etc. in hg38
  snpRanges <- GRanges(
    seqnames = cleaned_sumstats$chr, 
    ranges   = IRanges(
      start = cleaned_sumstats$pos, 
      end   = cleaned_sumstats$pos,
      names = cleaned_sumstats$snp
    )
  ) %>%
    plyranges::mutate(snp = names(.))
  
  # Overlap
  snp.ld.overlap <- join_overlap_inner(snpRanges, ldRanges)
  
  # If a SNP lands on boundary, it might appear in >1 block => remove duplicates
  overlap_df <- as_tibble(snp.ld.overlap@elementMetadata)
  overlap_df <- overlap_df[!duplicated(overlap_df$snp), ] 
  
  # Merge back
  cleaned.annot.sumstats <- inner_join(cleaned_sumstats, overlap_df, by='snp')
  return(cleaned.annot.sumstats)
}

## Main
args <- commandArgs(trailingOnly = TRUE)
if(length(args) < 3) {
  cat("Usage: assign_locus_snps_hg38.R <sumstats> <ldblocks> <outprefix>\n")
  quit(save='no', status=1)
}
sumstats_file <- args[1]
ldblocks_file <- args[2]
outprefix <- args[3]

sumstats <- vroom::vroom(sumstats_file, delim="\t", col_names=TRUE)
ldblocks <- vroom::vroom(ldblocks_file, delim="\t", col_names=FALSE)

annot_sumstats <- assign_locus_snp(sumstats, ldblocks)
# pval0 <- annot_sumstats$pval
# annot_sumstats$pval <- -log10(pval0)

# e.g. compute zscore if needed
# if you have columns "beta" & "se", do: annot_sumstats$zscore <- annot_sumstats$beta / annot_sumstats$se

# Identify blocks with SNP p <= 5e-8
library(dplyr)
signif_loci <- annot_sumstats %>%
  group_by(locus) %>%
  # summarise(n_signif = sum(pval <= 5e-8)) %>%
  summarise(n_signif = sum(pval <= 1e-6)) %>%
  filter(n_signif > 0)

# Limit to top 150 if needed
if(nrow(signif_loci) > 150){
  signif_loci <- signif_loci[order(signif_loci$n_signif, decreasing=TRUE), ]
  top.loci <- signif_loci$locus
  # top.loci <- signif_loci$locus[1:150]
} else {
  top.loci <- signif_loci$locus
}

# Output the “selected” blocks
sig_loci_df <- ldblocks %>% filter(X4 %in% top.loci)

# Write them out
vroom::vroom_write(sig_loci_df, paste0(outprefix, "_signif_loci.txt"), col_names=FALSE)
# Also write the annotated sumstats
vroom::vroom_write(annot_sumstats, paste0(outprefix, "_chunk_sumstats.txt.gz"), delim="\t")
cat("Done. Wrote:\n", paste0(outprefix, "_signif_loci.txt"), "\n", paste0(outprefix, "_chunk_sumstats.txt.gz"), "\n")
