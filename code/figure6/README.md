# Figure 6: IBD relevance in colon epithelial cells

Scripts behind Figure 6 (page source `analysis/figure6.Rmd`). The steps below write the processed
tables in `output/figure6/`, which the page reads to draw the panels; `fig6_plot.R` holds the plot functions.

## Inputs

| Input | Source |
|---|---|
| Colon epithelium scATAC-seq (44,580 cells; peak-by-cell counts, 10x fragment files) | Hickey et al. 2023, *Nature*; Dryad [doi:10.5061/dryad.0zpc8672f](https://doi.org/10.5061/dryad.0zpc8672f) |
| UMAP coordinates and cell types of the epithelial cells | Hickey et al. 2023, Supplementary Data (sheet "4D - Colon Epi UMAP") |
| IBD GWAS summary statistics | de Lange et al. 2017, GWAS Catalog [GCST004131](https://www.ebi.ac.uk/gwas/studies/GCST004131) |
| S-LDSC reference files (1000 Genomes EUR Phase 3, baseline-LD v2.2, HapMap3 weights) | [Alkes Price group LDSCORE files](https://zenodo.org/records/7768714) |
| LD for fine-mapping | UK Biobank LD matrices (b37) distributed with [PolyFun](https://github.com/omerwe/polyfun) |
| CRISPRi Perturb-seq of a human colon organoid (panels d-f) | this study |

## Steps

| Step | Script | Writes (in `output/figure6/`) | Panels |
|---|---|---|---|
| 0 | `scads()` (R package [scads](https://github.com/szhaolab/scads)): topic model (K = 15) and per-topic S-LDSC on the hg19-lifted count matrix and the IBD GWAS | run directory (`scads_15Topics_results.rds`, `k*_output/`) | |
| 1 | `01_cell_scores.R <run_dir> <out_file>`: jackknife covariance of the topic enrichments and the SCADS cell scores, one-sided test, BH FDR over all cells | `fig6_cell_scores.tsv.gz` | b, c |
| 2 | `02_umap_subset.R <umap.xlsx> <cell_scores> <out_file>`: join to the published UMAP and keep the epithelial subset | `fig6b_cells.tsv.gz` | a, b |
| 3 | `03_trajectory.R <count_matrix.rds> <fig6b_cells> <out_dir>`: Monocle 3 trajectory on the UMAP, rooted at the stem cells | `fig6a_cells.tsv.gz`, `fig6a_trajectory.tsv`, `fig6a_root.tsv` | a |
| 4 | functionally informed fine-mapping (PolyFun + SuSiE, see below), then `04_pip_track.R <finemap_table> <out_dir>` | `fig6c_pip.tsv`, `fig6c_genes.tsv` | c (top) |
| 5 | `05_coverage.R <count_matrix.rds> <fragments_dir> <chain_dir> <fig6b_cells> <cell_scores> <finemap_table> <out_dir>`: Tn5 insertions by score bin and the cell-level test | `fig6c_cells.tsv.gz`, `fig6c_insertions.tsv.gz`, `fig6c_peaks.tsv`, `fig6c_celltest.tsv` | c (bottom) |
| 6 | organoid CRISPRi Perturb-seq: `organoid_seurat.R` (cells, clusters, UMAP), `organoid_sceptre.R` (guide-to-gene tests), then `06_organoid_export.R <seurat_rds> <sceptre_rds> <out_dir>` | `fig6d_cells.tsv.gz`, `fig6d_result.tsv`, `fig6ef_cells.tsv.gz` | d-f |

`run_figure6.sh` runs steps 1-5 in order. Steps 1, 2, 4 and 5 ran with R 4.3.2 and scads 0.9.1, step 3 with R 4.5.1 and
monocle3 1.4.26, step 6 with R 4.3.2, Seurat 4.3.0.1 and sceptre 0.10.3. Each step takes a few minutes, except the
sceptre analysis (about 10 hours on 16 cores); step 5 needs about 30 GB of memory for the count matrix.

`fig6_plot.R` holds the plot function of each panel and is sourced by the page.

### Fine-mapping (step 4)

PolyFun + SuSiE with up to L = 5 causal variants per locus, UK Biobank LD (b37), GWAS N = 59,957 (25,042 cases, 34,915
controls), for the 134 genome-wide significant IBD loci. Functional annotations: the peak sets of the 10 topics
with IBD heritability enrichment P < 0.05 in the SCADS run (topics 1, 2, 4, 6, 7, 9, 10, 12, 13 and 14), together with
the baseline-MAF-LD model (Gazal et al. 2017). The cell-level test of step 5 uses the variants with PIP > 0.3.
