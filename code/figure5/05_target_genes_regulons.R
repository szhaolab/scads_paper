#!/usr/bin/env Rscript
# 05_target_genes_regulons.R -- Figure 5c: target genes of the selected variants and their DoRothEA regulon enrichment.
# Target genes: each selected variant (04_variant_bins.R, |r| > 0.8) takes the protein-coding genes linked to it by CD8+
# T-cell ENCODE-rE2G predictions, cS2G or CD8+ T-cell eQTLs (variant-to-gene table fig5c_v2g_links.tsv); a variant with no
# protein-coding link takes its nearest protein-coding gene(s). Gene type from org.Hs.eg.db (GENETYPE).
# Enrichment: hypergeometric test (clusterProfiler::enricher) of the target genes in each DoRothEA regulon (confidence
# levels A-C), against all genes in the collection, regulons of 5 to 3,000 genes; BH FDR over all eligible regulons.
# Writes to <out dir>: fig5c_target_genes.tsv (one row per selected variant), fig5c_dorothea_enrichment.tsv (all regulons).
# Usage: Rscript 05_target_genes_regulons.R <fig5c_variant_bins.tsv> <fig5c_v2g_links.tsv> <dorothea_ABC.tsv> <out dir>
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db); library(clusterProfiler) })
a <- commandArgs(TRUE); VB <- a[1]; V2G <- a[2]; DOR <- a[3]; OUT <- a[4]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

vb <- fread(VB); q <- fread(V2G, na.strings = c("NA", ""))
sel <- vb[selected == TRUE]
stopifnot(all(sel$SNP %in% q$SNP))

## protein-coding genes among all linked and nearest genes of the table
sg <- function(x) { x <- x[!is.na(x)]; g <- trimws(unlist(strsplit(x, ";"))); unique(g[g != ""]) }
allg <- unique(unlist(lapply(c("CD8_rE2G_genes", "cS2G_genes", "nearest_genes", "eQTL_genes"), function(cl) sg(q[[cl]]))))
ty <- suppressMessages(mapIds(org.Hs.eg.db, allg, "GENETYPE", "SYMBOL", multiVals = "first"))
ens <- grepl("^ENSG", allg)
if (any(ens)) ty[ens] <- suppressMessages(mapIds(org.Hs.eg.db, allg[ens], "GENETYPE", "ENSEMBL", multiVals = "first"))
pc <- allg[!is.na(ty) & ty == "protein-coding"]

## target genes per variant: protein-coding links, otherwise the nearest protein-coding gene(s)
targets <- rbindlist(lapply(sel$SNP, function(s) {
  x <- q[SNP == s]
  src <- list(rE2G = intersect(sg(x$CD8_rE2G_genes), pc), cS2G = intersect(sg(x$cS2G_genes), pc),
              eQTL = intersect(sg(x$eQTL_genes), pc))
  g <- unique(unlist(src))
  if (length(g)) txt <- sapply(sort(g), function(z) sprintf("%s (%s)", z, paste(names(src)[sapply(src, function(v) z %in% v)], collapse = ", ")))
  else { g <- intersect(sg(x$nearest_genes), pc); txt <- sprintf("%s (nearest)", g) }
  data.table(SNP = s, n_genes = length(g), genes = paste(sort(g), collapse = ";"), sources = paste(txt, collapse = "; "))
}))
targets <- merge(sel[, .(SNP, CHR, BP, PIP, r)], targets, by = "SNP")[order(-r)]
G <- unique(unlist(strsplit(targets$genes, ";")))
cat("selected variants", nrow(targets), "; target genes", length(G), "; variants using the nearest gene",
    sum(grepl("nearest", targets$sources)), "\n")
fwrite(targets, file.path(OUT, "fig5c_target_genes.tsv"), sep = "\t")

## DoRothEA A-C regulons: hypergeometric test against all genes of the collection
d <- fread(DOR)
s <- unique(data.table(term = d$source_genesymbol, gene = d$target_genesymbol))
mn <- 5; mx <- 3000
e <- enricher(G, TERM2GENE = as.data.frame(s), minGSSize = mn, maxGSSize = mx, pvalueCutoff = 1, qvalueCutoff = 1,
              pAdjustMethod = "BH")
x <- as.data.table(e@result)
ne <- s[, .(N = uniqueN(gene)), by = term][N >= mn & N <= mx, .N]           # eligible regulons, with or without a target gene
x[, FDR := p.adjust(pvalue, "BH", n = max(ne, .N))]; setorder(x, pvalue)
x <- x[, .(term = Description, k = Count, GeneRatio, BgRatio, pvalue, FDR, genes = geneID)]
cat("regulons tested", ne, "; FDR < 0.1:", sum(x$FDR < 0.1), "; FDR < 0.2:", sum(x$FDR < 0.2), "\n")
print(x[FDR < 0.1])
fwrite(x, file.path(OUT, "fig5c_dorothea_enrichment.tsv"), sep = "\t")
