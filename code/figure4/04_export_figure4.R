#!/usr/bin/env Rscript
# 04_export_figure4.R <score_dir> <out_dir>
#
# Collects the per-trait results of 03_score_cells.R into the small files the Figure 4 page reads (output/figure4/):
#   fig4_cells.rds              one row per cell and trait: cell, cell_type, trait, cs (SCADS score), fdr (BH FDR of the
#                               one-sided cell-level test); 33,819 cells x 8 traits
#   fig4_heterogeneity.tsv      cell_type_heterogeneity() per trait: cell_type, n, stat, p, fdr
#   fig4_traits.tsv             per trait: GWAS, significant cells, heterogeneous cell types, rank FDR at the top 10%
#   fig4_topic_enrichment.tsv   S-LDSC enrichment and SE of each topic and trait, and whether the topic was floored
# traits.tsv is read from the folder of this script.
args <- commandArgs(TRUE)
if (length(args) < 2) stop("usage: 04_export_figure4.R <score_dir> <out_dir>")
score_dir <- args[1]; out_dir <- args[2]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
mf <- read.delim(file.path(here, "traits.tsv"), stringsAsFactors = FALSE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(l, suffix) file.path(score_dir, paste0(l, suffix))

## per cell
cl <- lapply(mf$label, function(l) readRDS(rd(l, "_cells.rds")))
for (x in cl[-1]) stopifnot(identical(x$cell, cl[[1]]$cell), identical(x$cell_type, cl[[1]]$cell_type))
ct_levels <- sort(unique(cl[[1]]$cell_type))
cells <- do.call(rbind, Map(function(x, l) data.frame(cell = x$cell, cell_type = x$cell_type, trait = l,
                                                      cs = x$cs, fdr = x$fdr, stringsAsFactors = FALSE),
                            cl, mf$label))
cells$cell      <- factor(cells$cell, levels = cl[[1]]$cell)
cells$cell_type <- factor(cells$cell_type, levels = ct_levels)
cells$trait     <- factor(cells$trait, levels = mf$label)
saveRDS(cells, file.path(out_dir, "fig4_cells.rds"))

## heterogeneity test
het <- do.call(rbind, lapply(mf$label, function(l) {
  h <- read.csv(rd(l, "_hetero.csv"), stringsAsFactors = FALSE)
  data.frame(trait = l, h[, c("cell_type", "n", "stat", "p", "fdr")])
}))
write.table(het, file.path(out_dir, "fig4_heterogeneity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## topic enrichments
te <- do.call(rbind, lapply(mf$label, function(l) {
  x <- readRDS(rd(l, "_cs_res.rds"))
  data.frame(trait = l, topic = x$topic_qc$topic, enrichment = x$ldsc_res_table$Enrichment,
             se = x$ldsc_res_table$Enrichment_std_error, floored = x$topic_qc$floored)
}))
write.table(te, file.path(out_dir, "fig4_topic_enrichment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## per trait
tr <- do.call(rbind, lapply(seq_len(nrow(mf)), function(i) {
  l <- mf$label[i]; rf <- read.delim(rd(l, "_rank_fdr.tsv")); x <- cl[[i]]; h <- het[het$trait == l, ]
  data.frame(trait = l, name = mf$name[i], study = mf$study[i], source = mf$source[i],
             n_cells = nrow(x), n_sig = sum(x$fdr < 0.05, na.rm = TRUE),
             n_types_tested = nrow(h), n_types_heterogeneous = sum(h$fdr < 0.05),
             rank_fdr_top10 = round(rf$fdr_top10, 4), n_topics_floored = rf$n_floored)
}))
write.table(tr, file.path(out_dir, "fig4_traits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tr[, -(2:4)])
cat("written:", list.files(out_dir), "\n")
