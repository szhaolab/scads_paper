# Figure 5: IBD relevance in CD8+ central memory T cells

Scripts behind `analysis/figure5.Rmd`. Steps 1 to 7 ran on a computing cluster (hg19 throughout); each writes small
tables to `output/figure5/`, from which the page draws the panels with `fig5_plots.R`. Paths are given as arguments
(placeholders `<...>` in the two config files).

| Step | Script | Output (`output/figure5/`) | Panels |
|---|---|---|---|
| 1 | `01_scads_workflow/` (Snakemake): `scads::scads()` with K = 25 topics on the hematopoiesis scATAC-seq counts and the IBD summary statistics (topic model, topic peaks, S-LDSC per topic) | SCADS run directory (not in the repository) | a-d |
| 2 | `02_cell_scores.R`: cell scores and one-sided test with `scads::get_cs()` (raw S-LDSC enrichments, block-jackknife covariance), BH FDR | `fig5ab_cells.rds` | a, b |
| 3 | `03_finemapping/` (Snakemake): PolyFun + SuSiE (L = 5, UK Biobank LD) with the peaks of the 19 topics with S-LDSC p < 0.05 as functional annotations, on the 134 loci in `IBD_finemapping_loci.txt` | SuSiE output (not in the repository) | c, d |
| 4 | `04_variant_bins.R`: accessibility of PIP > 0.3 variants in five SCADS score bins of the 1,685 CD8+ CM cells; CPM filter and \|r\| > 0.8 | `fig5c_variant_bins.tsv`, `fig5d_cd8cm_cells.tsv` | c, d |
| 5 | `05_target_genes_regulons.R`: target genes of the selected variants (`fig5c_v2g_links.tsv`) and DoRothEA regulon enrichment (`dorothea_ABC.tsv`) | `fig5c_target_genes.tsv`, `fig5c_dorothea_enrichment.tsv` | c |
| 6 | `06_rs7933433_insertions.R`: Tn5 insertion sites within 5 kb of rs7933433 from the fragment files | `fig5d_rs7933433_insertions.tsv` | d |
| 7 | `07_pip_track.R`: PIP track at the ETS1 locus with locuszoomr | `fig5d_pip_track.png`, `fig5d_pip_window.tsv` | d |

Commands (`$RUN` = SCADS run directory, `$SE` = hematopoiesis SummarizedExperiment, `$FM` = SuSiE output
`IBD_finemapped_susie_L5_expanded.txt.gz`, `$FRAG` = directory of the fragment files, `$OUT` = output/figure5):

```bash
snakemake -s 01_scads_workflow/Snakefile --configfile 01_scads_workflow/config_IBD_hema.yaml -j 1
Rscript 02_cell_scores.R $RUN $SE $OUT
snakemake -s 03_finemapping/polyfun_susie_pipeline.smk --configfile 03_finemapping/config_IBD_hema_ukbLD.yaml --jobs 80 --latency-wait 60
Rscript 04_variant_bins.R $OUT/fig5ab_cells.rds $RUN/scATAC_Hema1_33K_counts_matrix.rds $FM $OUT
Rscript 05_target_genes_regulons.R $OUT/fig5c_variant_bins.tsv $OUT/fig5c_v2g_links.tsv $OUT/dorothea_ABC.tsv $OUT
Rscript 06_rs7933433_insertions.R $OUT/fig5d_cd8cm_cells.tsv $OUT/fig5c_variant_bins.tsv $FRAG $OUT
Rscript 07_pip_track.R $FM $OUT
```

Steps 2 and 4 to 7 each run in a few minutes; steps 2 and 4 read the full hematopoiesis data (we gave them 64 GB of
memory, the others 16 GB).

R packages: `scads` (https://github.com/szhaolab/scads), `SummarizedExperiment`, `data.table`, `Matrix`,
`GenomicRanges`, `dplyr` (steps 2, 4); `clusterProfiler`, `org.Hs.eg.db` (step 5); `Rsamtools` (step 6);
`locuszoomr` 0.3.5, `EnsDb.Hsapiens.v75` (step 7); `ggplot2`, `patchwork`, `viridisLite` (`fig5_plots.R`).
The fine-mapping pipeline also needs PolyFun (https://github.com/omerwe/polyfun), `susieR`, `vroom`, `plyranges`
and `tidyverse`.

Inputs kept in `output/figure5/`:

- `IBD_finemapping_loci.txt`: the 134 fine-mapping regions (chr, start, end, locus): European LD blocks (LDetect;
  Berisa and Pickrell 2016) with at least one SNP at p < 5e-8 (`03_finemapping/get_signif_loci.R`).
- `fig5c_v2g_links.tsv`: variant-to-gene links of the 149 fine-mapped variants with PIP > 0.3: ENCODE-rE2G
  predictions in 11 CD8+ T-cell biosamples (score >= 0.6; one column per biosample, `CD8_rE2G_genes` = union), cS2G
  (score >= 0.5), CD8+ T-cell eQTLs (TenK10K, OneK1K, DICE, sc-eQTLGen, eQTL Catalogue; `eQTL_genes` = union) and the
  nearest genes.
- `dorothea_ABC.tsv`: DoRothEA TF-target pairs of confidence levels A to C from OmniPath (429 TFs, 32,286 pairs).
