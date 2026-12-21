# Figure 3: benchmarking with the monocyte count trait

Scripts behind Figure 3 (page: `analysis/figure3.Rmd`). Each script starts with a header saying what it does, what it
reads and what it writes. Run them in this order:

| Step | Script | What it does | Writes |
|------|--------|--------------|--------|
| 1 | `01_simulate_mono_B.R` | Simulates 500 monocytes + 500 B cells from bulk ATAC-seq (GSE74912) with SCAVENGE's scheme; UMAP | `sim_counts.rds`, `sim_umap.tsv` |
| 2 | `02_prepare_hematopoiesis.R` | Haematopoiesis scATAC-seq (Granja et al. 2019) without the unknown clusters: 33,819 cells, 23 cell types | `hema_counts.rds`, `hema_cells.tsv` |
| 3 | `03_run_scads.R` | Cleans the monocyte count GWAS (GCST90002393) and runs `scads()` (topic model, S-LDSC per topic): K = 2 on the simulated data, K = 25 on the haematopoiesis data | `scads_<K>Topics_results.rds`, `k<k>_output/` |
| 4 | `04_gchromvar_scavenge.R` | g-chromVAR z-scores and SCAVENGE TRS from the fine-mapped monocyte count variants shipped with SCAVENGE | `sim_gchromvar_scavenge.tsv`, `hema_gchromvar_scavenge.tsv` |
| 5 | `05_cell_scores.R` | SCADS cell scores and their standard errors (`get_cs()` with the block-jackknife covariance of the topic enrichments) | `sim_cell_scores.tsv`, `hema_cell_scores.tsv` |
| 6 | `06_export_figure3_data.R` | Collects the per-cell results into the tables the page reads | `output/figure3/sim_cells.tsv`, `output/figure3/hema_cells.tsv.gz` |

Example (steps 3-5 once per dataset):

```bash
Rscript 01_simulate_mono_B.R GSE74912_ATACseq_All_Counts.txt.gz fig3
Rscript 02_prepare_hematopoiesis.R scATAC-Healthy-Hematopoiesis-191120.rds fig3
Rscript 03_run_scads.R fig3/sim_counts.rds   2 GCST90002393.h.tsv.gz runs/sim_K2   ~/LDSCORE ~/polyfun ~/ldsc
Rscript 03_run_scads.R fig3/hema_counts.rds 25 GCST90002393.h.tsv.gz runs/hema_K25 ~/LDSCORE ~/polyfun ~/ldsc
Rscript 04_gchromvar_scavenge.R fig3/sim_counts.rds  fig3/sim_gchromvar_scavenge.tsv
Rscript 04_gchromvar_scavenge.R fig3/hema_counts.rds fig3/hema_gchromvar_scavenge.tsv
Rscript 05_cell_scores.R runs/sim_K2   Mono_count fig3/sim
Rscript 05_cell_scores.R runs/hema_K25 Mono_count fig3/hema
Rscript 06_export_figure3_data.R fig3 output/figure3
```

The panels are drawn by `analysis/figure3.Rmd` from the two tables in `output/figure3/`.

Software: R 4.3 with scads 0.9.1 (`remotes::install_github("szhaolab/scads")`, with polyFUN/LDSC as in its README),
SCAVENGE 1.0.2, chromVAR 1.22, gchromVAR 0.3.2, Signac 1.9 and Seurat 4.3. Steps 3 and 4 on the haematopoiesis data
need a compute node (the topic model used up to ~200 GB of memory).
