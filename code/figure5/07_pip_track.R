#!/usr/bin/env Rscript
# 07_pip_track.R -- Figure 5d, upper part: PIPs of the fine-mapped variants at the ETS1 locus, rs7933433 marked.
# Fine-mapping output of 03_finemapping/ (PolyFun + SuSiE, UK Biobank LD, L = 5; largest PIP per SNP). Drawn with
# locuszoomr (0.3.5) and the Ensembl v75 (hg19) gene models: locus() is given p = 10^-PIP so that the plotted -log10 p is
# the PIP; index SNP rs7933433, view chr11:128,190,000-128,380,000; gene track: ETS1.
# Writes to <out dir>: fig5d_pip_track.png (6 x 3 in) and fig5d_pip_window.tsv (PIPs of the SNPs in the plotted window).
# Usage: Rscript 07_pip_track.R <SuSiE output .txt.gz> <out dir>
suppressPackageStartupMessages({ library(data.table); library(locuszoomr); library(EnsDb.Hsapiens.v75) })
a <- commandArgs(TRUE); FM <- a[1]; OUT <- a[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SNP <- "rs7933433"; XR <- c(128190000, 128380000)

fm <- fread(FM)[, .(rsid = snp, chrom = chr, pos, other_allele = a1, effect_allele = a2, PIP = as.numeric(susie_pip))]
fm <- fm[order(-PIP)][!duplicated(rsid)][, p := 10^(-PIP)]
loc <- locus(data = as.data.frame(fm), index_snp = SNP, flank = 3e6, ens_db = "EnsDb.Hsapiens.v75")
loc$xrange <- XR

png(file.path(OUT, "fig5d_pip_track.png"), width = 6, height = 3, units = "in", res = 300)
locus_plot(loc, filter_gene_name = "ETS1", heights = c(3, 1.7), text_pos = "left", ylab = "PIP", ylim = c(0, 0.4),
           yaxp = c(0, 0.4, 2), labels = "index", label_x = 3, label_y = 0, cex.axis = 1, cex.lab = 1.1, cex.text = 0.9)
invisible(dev.off())

XV <- XR + c(-1, 1) * 0.04 * diff(XR)                        # the plotted window (xrange plus the 4% axis extension)
tab <- fm[chrom == 11 & pos >= XV[1] & pos <= XV[2], .(rsid, pos, PIP)][order(pos)]
cat("SNPs in the window", nrow(tab), "; PIP > 0.1:\n"); print(tab[PIP > 0.1])
fwrite(tab, file.path(OUT, "fig5d_pip_window.tsv"), sep = "\t")
