#!/usr/bin/env Rscript
# Figure 6, step 4: the PIP track at the top of panel c. Functionally informed fine-mapping of IBD (PolyFun + SuSiE,
# L = 5, UK Biobank LD; the SCADS topic annotations as functional annotations; see README.md) gives the PIP of every
# variant. This script takes the fine-mapping locus that contains rs1317209 and rs7553638 and writes the variants and
# protein-coding gene models (Ensembl v75, GRCh37) of the plotted region, chr1:20,125,000-20,245,000.
#
# Reads:  <finemap_table>  SuSiE output over all loci (columns snp, chr, pos, a1, a2, susie_pip, cs, locus_id)
# Writes: <out_dir>/fig6c_pip.tsv    SNP, CHR, BP, PIP, CS of the locus within the region
#         <out_dir>/fig6c_genes.tsv  gene_id, symbol, strand, gene_start, gene_end, exon_start, exon_end
#
# Usage:  Rscript 04_pip_track.R <finemap_table.txt.gz> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(EnsDb.Hsapiens.v75); library(ensembldb) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 04_pip_track.R <finemap_table.txt.gz> <out_dir>")
out_dir <- args[2]
REGION <- c(20125000, 20245000)
SNPS   <- c(rs1317209 = 20140036, rs7553638 = 20198937)

fm  <- fread(args[1])
loc <- unique(fm[snp %in% names(SNPS), locus_id]); stopifnot(length(loc) == 1)
pip <- fm[locus_id == loc & pos >= REGION[1] & pos <= REGION[2],
          .(SNP = snp, CHR = chr, BP = pos, PIP = round(as.numeric(susie_pip), 5), CS = cs)][order(BP)]
stopifnot(!anyDuplicated(pip$SNP), all(names(SNPS) %in% pip$SNP))
cat(sprintf("locus %s: %d variants in the region\n", loc, nrow(pip)))
print(pip[PIP > 0.05])
fwrite(pip, file.path(out_dir, "fig6c_pip.tsv"), sep = "\t")

flt <- AnnotationFilterList(SeqNameFilter("1"), GeneStartFilter(REGION[2], "<="), GeneEndFilter(REGION[1], ">="),
                            GeneBiotypeFilter("protein_coding"))
ex  <- as.data.table(exons(EnsDb.Hsapiens.v75, filter = flt,
                           columns = c("gene_id", "symbol", "gene_seq_start", "gene_seq_end")))
genes <- unique(ex[, .(gene_id, symbol, strand = as.character(strand), gene_start = gene_seq_start,
                       gene_end = gene_seq_end, exon_start = start, exon_end = end)])[order(gene_start, exon_start)]
print(unique(genes[, .(symbol, strand, gene_start, gene_end)]))
fwrite(genes, file.path(out_dir, "fig6c_genes.tsv"), sep = "\t")
