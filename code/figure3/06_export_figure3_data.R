#!/usr/bin/env Rscript
# Figure 3, step 6: collect the per-cell results of steps 1-5 into the two small tables that analysis/figure3.Rmd
# draws the panels from.
#
# Reads (all in <in_dir>):
#   sim_umap.tsv                   step 1   cell, UMAP1, UMAP2
#   hema_cells.tsv                 step 2   cell, BioClassification, UMAP1, UMAP2
#   sim_cell_scores.tsv            step 5   cell, scads_score, scads_se, ...   (simulated data, K = 2)
#   hema_cell_scores.tsv           step 5   (haematopoiesis, K = 25)
#   sim_gchromvar_scavenge.tsv     step 4   cell, gchromvar_z, seed, np_score, TRS
#   hema_gchromvar_scavenge.tsv    step 4
# Writes (in <out_dir>, i.e. output/figure3/):
#   sim_cells.tsv       1,000 cells: cell, cell_type (Monocyte / B cell), UMAP1, UMAP2, scads_score, scads_se, TRS,
#                       gchromvar_z
#   hema_cells.tsv.gz   33,819 cells, sorted by cell name: the same columns, cell_type = published label
#                       (BioClassification); TRS is NA for the cells SCAVENGE's random walk does not reach
#
# Usage:  Rscript 06_export_figure3_data.R <in_dir> <out_dir>
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]; out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) fread(file.path(in_dir, f))

collect <- function(cells, scores, comp) {
  stopifnot(setequal(cells$cell, scores$cell), setequal(cells$cell, comp$cell))
  s <- scores[match(cells$cell, scores$cell)]
  g <- comp[match(cells$cell, comp$cell)]
  data.table(cells, scads_score = s$scads_score, scads_se = s$scads_se, TRS = g$TRS, gchromvar_z = g$gchromvar_z)
}

sim <- rd("sim_umap.tsv")
sim <- data.table(cell = sim$cell, cell_type = ifelse(grepl("^Mono_", sim$cell), "Monocyte", "B cell"),
                  UMAP1 = sim$UMAP1, UMAP2 = sim$UMAP2)
sim <- collect(sim, rd("sim_cell_scores.tsv"), rd("sim_gchromvar_scavenge.tsv"))
fwrite(sim, file.path(out_dir, "sim_cells.tsv"), sep = "\t")

hema <- rd("hema_cells.tsv")
hema <- data.table(cell = hema$cell, cell_type = hema$BioClassification, UMAP1 = hema$UMAP1, UMAP2 = hema$UMAP2)
hema <- collect(hema, rd("hema_cell_scores.tsv"), rd("hema_gchromvar_scavenge.tsv"))
setorder(hema, cell)                                                  # rows by cell name
fwrite(hema, file.path(out_dir, "hema_cells.tsv.gz"), sep = "\t")

cat("sim:", nrow(sim), "cells; hema:", nrow(hema), "cells,", sum(is.na(hema$TRS)), "without TRS\n")
