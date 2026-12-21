#!/usr/bin/env Rscript
# get_fmsnps_from_susie.R -- step 3 of 04_scavenge_one.sh: combines the per-chromosome SuSiE results and writes the
# SCAVENGE input: SCAVENGE_finemapped_input_ge0.001.txt (chr, bp, bp2, snp, pip, trait; PIP > 0.001, no header) and
# SCAVENGE_finemapped_input_all.txt (all fine-mapped SNPs).
suppressMessages({
  library(dplyr)
  library(vroom)
})

# Get command-line arguments:
# Usage: Rscript merge_susie_files.R <input_dir> <trait> <L_value> <output_dir>
args <- commandArgs(trailingOnly = TRUE)
if(length(args) < 4) {
  cat("Usage: Rscript get_fmsnps_from_susie.R <input_dir> <trait> <L_value> <output_dir>\n")
  quit(save = "no", status = 1)
}

input_dir <- args[1]
trait <- args[2]
L_value <- as.integer(args[3])
output_dir <- args[4]

cat("Input directory:", input_dir, "\n")
cat("Trait:", trait, "\n")
cat("L value:", L_value, "\n")
cat("Output directory:", output_dir, "\n")

# Build file pattern using sprintf.
# This pattern will match files that start with <trait>_susie, then any characters, 
# then _L<L_value>_susie.txt.gz at the end.
pattern <- sprintf("^%s_susie.*_L%d_susie\\.txt\\.gz$", trait, L_value)
cat("Using file pattern:", pattern, "\n")

# List all files in the input directory matching the pattern.
files <- list.files(path = input_dir, pattern = pattern, full.names = TRUE)
if(length(files) == 0) {
  stop("No files found matching pattern ", pattern, " in ", input_dir)
}
cat("Found files:\n")
print(files)

# Read each matching file into a list of data frames.
dfs <- lapply(files, function(f) {
  cat("Reading file:", f, "\n")
  vroom(f, delim = "\t", col_names = TRUE)
})

# Combine all data frames by row-binding them.
all_df <- bind_rows(dfs)

# Write out the combined data to a file (without headers).
output_file_all <- file.path(output_dir, "SCAVENGE_finemapped_input_all.txt")
vroom_write(all_df, output_file_all, delim = "\t", col_names = FALSE)
cat("Wrote combined file to:", output_file_all, "\n")

# Process final output:
# - Add "chr" prefix to the chr column.
# - Create a duplicate of the position column (bp2).
# - Add the trait column.
# - Then select the columns in order: chr, bp, bp2, snp, pip, trait.
final_df <- all_df %>%
  mutate(chr = paste0("chr", as.character(chr)),
         bp  = pos,      # assuming the SNP position is stored in column named 'pos'
         bp2 = pos,
         trait = trait) %>%
  select(chr, bp, bp2, snp, pip, trait)

# Filter for rows with pip > 0.001.
final_df_subset <- final_df %>% filter(pip > 0.001)

# Write the threshold filtered file (without headers).
output_file_thresh <- file.path(output_dir, "SCAVENGE_finemapped_input_ge0.001.txt")
vroom_write(final_df_subset, output_file_thresh, delim = "\t", col_names = FALSE)
cat("Wrote threshold filtered file to:", output_file_thresh, "\n")
