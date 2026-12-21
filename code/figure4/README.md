# Figure 4: eight autoimmune traits on the hematopoiesis scATAC-seq data

Scripts behind Figure 4 and the page `analysis/figure4.Rmd`. Steps 1 and 2 need a compute cluster (Slurm scripts
included); steps 3 and 4 take a few minutes per trait. The page itself only needs the processed results in
`output/figure4/` and `fig4_panels.R`.

Software: R 4.3 with scads 0.9.1 (`remotes::install_github("szhaolab/scads@v0.9.1")`), fastTopics,
SummarizedExperiment and CompQuadForm (exact p-values of the heterogeneity test); PolyFun and ldsc (Python) for
S-LDSC; the 1000 Genomes Phase 3 EUR reference files of S-LDSC (plink files, baseline-LD v2.2 LD scores, allele
frequencies, HapMap3 weights without the MHC, HapMap3 SNP list).

| Step | Script | What it does | Output |
|------|--------|--------------|--------|
| 0 | `00_cell_labels.R` | cell names and cell-type labels of the hematopoiesis data (`scATAC-Healthy-Hematopoiesis-191120.rds`) | cell table (33,819 cells, 23 cell types) |
| 1 | `01_run_scads_ibd.R` | `scads()` with the IBD GWAS: topic model (K = 25), topic annotations, LD scores, S-LDSC for IBD; the topic model is shared by all eight traits (and is the IBD analysis of Figure 5) | `run_fastTopics_res.rds`, `k<k>_output/` |
| 2 | `02_sldsc_task.sh`, `02_sldsc_array.sbatch` | S-LDSC of the seven other traits on the 25 topic annotations of step 1, reusing its LD scores | `<trait>/k<k>_output/results/` |
| 3 | `03_score_cells.R`, `03_score_cells.sbatch` | per trait: jackknife covariance of the topic enrichments, cell scores with the one-sided test and BH FDR, heterogeneity test per cell type, rank FDR | `<trait>_cells.rds`, `_hetero.csv`, `_rank_fdr.tsv`, `_cs_res.rds`, `_jk.rds` |
| 4 | `04_export_figure4.R` | collects the eight traits into the page inputs | `output/figure4/` |
| - | `fig4_panels.R` | summaries and plot functions of panels a-c, sourced by the page | - |

`traits.tsv` lists the traits (label used in the figure, trait name in the S-LDSC files, GWAS and source); the array
jobs index its rows.

Paths are passed as environment variables, described at the top of each script: `COUNTS`, `SUMSTATS`, `OUTDIR`
(step 1); `IBD_RUN` (the output folder of step 1), `SLDSC_DIR`, `MUNGED_DIR` (each trait's
`<trait>_munged_sumstats.parquet`, from PolyFun's `munge_polyfun_sumstats.py` as run by `scads()`), `LDSC_REF`,
`POLYFUN`, `PYTHON` (step 2); `CELLS`, `OUT_DIR` (step 3). Example:

```bash
Rscript 00_cell_labels.R scATAC-Healthy-Hematopoiesis-191120.rds hema_cells.tsv.gz
Rscript 01_run_scads_ibd.R                                  # or as a batch job; about 1-2 days
sbatch 02_sldsc_array.sbatch                                # 7 traits x 25 topics
sbatch --dependency=afterok:<job> 03_score_cells.sbatch     # 8 traits
Rscript 04_export_figure4.R $OUT_DIR ../../output/figure4
```

Files in `output/figure4/` (written by step 4):

- `fig4_cells.rds`: one row per cell and trait (cell, cell type, trait, SCADS score `cs`, BH FDR `fdr`)
- `fig4_heterogeneity.tsv`: heterogeneity test per cell type and trait (`n` cells, statistic, p-value, FDR)
- `fig4_topic_enrichment.tsv`: S-LDSC enrichment and standard error of each topic and trait
- `fig4_traits.tsv`: per trait, the GWAS, the number of significant cells and of heterogeneous cell types, and the rank
  FDR at the top 10% of significant cells
