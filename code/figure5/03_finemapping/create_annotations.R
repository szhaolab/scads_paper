#!/usr/bin/env Rscript
##############################################################################
# create_annotations.R
# Creates per-chromosome annotation files by combining:
#   (1) Custom BED annotations (e.g., 8 ASoC + OCR regions)
#   (2) Baseline-LD v2.2 annotations (97 columns) from Zenodo
#
# Compatible with baseline-LD v2.2 format (no A1/A2 columns in baseline):
#   joins on SNP + CHR + BP only.
#
# Usage (called by Snakemake rule create_annotations):
#   Rscript create_annotations.R \
#       <bim_file>        # 1000G EUR .bim for this chromosome
#       <bed_dir>         # directory containing custom .bed files
#       <baseline_annot>  # baselineLD.{chr}.annot.gz
#       <out_annot_gz>    # output combined .annot.gz
#       <out_M_file>      # output .l2.M file (annotation column sums)
##############################################################################

suppressMessages({
  library(vroom)
  library(dplyr)
  library(rtracklayer)
  library(GenomicRanges)
  library(plyranges)
})

args       <- commandArgs(trailingOnly = TRUE)
bim_file   <- args[1]
bed_dir    <- args[2]
baseline   <- args[3]
outName    <- args[4]
MfileName  <- args[5]

# ---------------------------------------------------------------------------
# annotator(): add one binary indicator column per BED file via overlap
# ---------------------------------------------------------------------------
annotator <- function(bim_df, annotations = NULL) {
  if (is.null(annotations)) {
    bim_df$weights <- 1L
    return(bim_df)
  }

  snpRanges <- GRanges(
    seqnames = bim_df$CHR,
    ranges   = IRanges(start = bim_df$BP, end = bim_df$BP)
  )
  # bare mutate() (dplyr generic -> plyranges S3 method for GRanges). The
  # namespaced plyranges::mutate fails: this plyranges version registers the S3
  # method but does not export `mutate` from its namespace.
  snpRanges <- mutate(snpRanges, SNP = bim_df$SNP)

  for (f in annotations) {
    col_name <- strsplit(basename(f), split = "[.]")[[1]][1]

    # Detect a numeric score column WITHOUT letting rtracklayer round it:
    # import() coerces the standard BED `score` field toward integer (which
    # flattens our |log2FC| ~0-3 scores and destroys the ranking rung 6 exists to
    # carry), and extraCols cannot override a standard field. So peek at the column
    # count, and for scored BEDs read directly with explicit colClasses.
    hdr       <- read.table(f, sep = "\t", nrows = 1, header = FALSE,
                            stringsAsFactors = FALSE)
    is_scored <- ncol(hdr) >= 5 && is.numeric(type.convert(hdr[[5]], as.is = TRUE))

    if (!is_scored) {
      curr    <- import(f, format = "bed")              # BED3/BED4 -> binary (as before)
      snps_in <- unique(subsetByOverlaps(snpRanges, curr)$SNP)
      bim_df  <- mutate(bim_df, !!col_name := as.integer(SNP %in% snps_in))
    } else {
      bed <- read.table(f, sep = "\t", header = FALSE, stringsAsFactors = FALSE,
                        colClasses = c("character", "integer", "integer",
                                       "character", "numeric"))
      colnames(bed) <- c("chrom", "start", "end", "name", "score")
      # 0-based half-open BED -> 1-based inclusive GRanges (import() does this for
      # you; by hand it must be explicit). Score beds are single-base (start=pos-1,
      # end=pos), so a missing +1 would shift everything and null every overlap.
      curr <- GRanges(seqnames = bed$chrom,
                      ranges   = IRanges(start = bed$start + 1L, end = bed$end),
                      score    = bed$score)             # numeric, verbatim

      hits <- findOverlaps(snpRanges, curr)
      vals <- data.frame(SNP   = snpRanges$SNP[queryHits(hits)],
                         score = curr$score[subjectHits(hits)])
      vals <- vals[order(vals$SNP, -abs(vals$score)), ] # a SNP under several intervals: keep strongest
      vals <- vals[!duplicated(vals$SNP), ]

      v <- vals$score[match(bim_df$SNP, vals$SNP)]
      v[is.na(v)] <- 0                                  # not in the annotation -> 0
      # standardise over the non-zero support so tau* is comparable across cell
      # types / models (annotations differ in |log2FC| scale)
      nz <- v != 0
      if (sum(nz) > 1) v[nz] <- (v[nz] - mean(v[nz])) / sd(v[nz])
      bim_df <- mutate(bim_df, !!col_name := v)
    }
  }
  return(bim_df)
}

# ---------------------------------------------------------------------------
# Read BIM (columns: CHR SNP CM BP A1 A2)
# ---------------------------------------------------------------------------
annot <- vroom(bim_file, delim = "\t", col_names = FALSE, show_col_types = FALSE)
annot <- annot[, c(2, 1, 4, 5, 6)]
colnames(annot) <- c("SNP", "CHR", "BP", "A1", "A2")

# ---------------------------------------------------------------------------
# Add custom BED annotations
# ---------------------------------------------------------------------------
bed_files <- if (dir.exists(bed_dir)) {
  list.files(bed_dir, pattern = "\\.bed$", full.names = TRUE)
} else {
  NULL
}

if (!is.null(bed_files) && length(bed_files) > 0) {
  message(sprintf("Found %d custom BED files in %s", length(bed_files), bed_dir))
} else {
  message("No custom BED files found — proceeding with baseline annotations only")
}

annot_custom <- annotator(annot, bed_files)

# ---------------------------------------------------------------------------
# Join baseline-LD annotations
# Join on SNP + CHR + BP only (baseline-LD v2.2 has no A1/A2 columns).
# Use inner_join so only SNPs present in the baseline are retained.
# ---------------------------------------------------------------------------
baseline_annots <- vroom(baseline, show_col_types = FALSE)

# Drop columns already present in annot_custom (A1, A2, CM) from baseline
# to avoid duplicate suffixes on join. baselineLD_v2.2 omits A1/A2, but
# other baselines (e.g. baseline_MAF_LD / Gazel 2017) include them.
baseline_annots <- baseline_annots %>%
  select(-any_of(c("A1", "A2", "CM")))

# Harmonise types
baseline_annots <- baseline_annots %>%
  mutate(CHR = as.integer(CHR), BP = as.integer(BP))
annot_custom <- annot_custom %>%
  mutate(CHR = as.integer(CHR), BP = as.integer(BP))

annot_final <- inner_join(annot_custom, baseline_annots, by = c("SNP", "CHR", "BP"))

# ---------------------------------------------------------------------------
# Write output
# ---------------------------------------------------------------------------
vroom_write(annot_final, outName)

# M file: sum of each annotation column (columns after SNP CHR BP A1 A2)
annot_cols <- annot_final[, 6:ncol(annot_final)]
M_vals     <- unname(colSums(annot_cols))
writeLines(paste0(M_vals, collapse = " "), con = MfileName)

message(sprintf("Annotation created: %s  (%d annotation columns, %d SNPs)",
                outName, ncol(annot_cols), nrow(annot_final)))
