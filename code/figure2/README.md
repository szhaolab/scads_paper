# Figure 2: code

Scripts behind `analysis/figure2.Rmd` (Figure 2: SCADS and SCAVENGE in three simulation settings). They ran on a Slurm
cluster and keep the cluster paths, which have to be changed to run elsewhere. Each script starts with a comment that
says what it does and what it reads and writes. Internally the settings are called `fig2a_c`, `fig2d_f` and `fig2g_i`.

| Setting | Panels | Causal topics | pi_b | pi_k | Fold | h2 | Phenotype seed |
|---|---|---|---|---|---|---|---|
| 1 | a-c | k3 | 1e-3 | 0.02 | 20 | 0.5 | 12 |
| 2 | d-f | k3 | 2.5e-4 | 5e-3 | 20 | 0.5 | 48 |
| 3 | g-i | k1, k3 | 2.5e-4 | 2.5e-3 each | 10 | 0.5 | 48 |

## Steps, in order

1. **Simulated scATAC-seq data and GWAS, one run per setting.** `code/Snakefile` with `config_setting1.yaml`,
   `config_setting2.yaml` or `config_setting3.yaml` (edit the paths first). The scATAC-seq simulation
   (`code/simulate_scATAC.R`: 7,500 cells, 260,000 peaks, 5 topics) uses a fixed seed, so the three settings share one
   dataset and differ only in the simulated phenotype. The Snakefile simulates one causal topic. For Setting 3, run it
   up to the scATAC-seq step (`--until sim_scATAC`), lift `k1_annotations.bed` and `k3_annotations.bed` to hg19 as its
   rule `preprocess_annot_liftover` does, stack the two lifted tables (one header line) into one file, run
   `code/simulate_phenotype.R` with that file and the pi values `3 2.5e-4 2.5e-3 2.5e-3`, and then the GWAS rules.
2. **SCADS pipeline on each run.** `scads()` of the [scads](https://github.com/szhaolab/scads) package on the simulated
   counts (lifted to hg19) and the GWAS: fastTopics topic model with 5 topics, topic annotations, LD scores and S-LDSC
   of each topic with the baseline-LD v2.2 model (`--print-delete-vals`). Its outputs (`scads_5Topics_results.rds`,
   `k<k>_annotations.bed`, `k<k>_output/`) are used by all later steps.
3. **20 GWAS replicates per setting** (`01_gwas_replicate.sh`): a new phenotype seed on the same scATAC-seq data, topic
   model and topic annotations, the GWAS, and S-LDSC of each topic. The 20 seeds per setting (`replicate_seeds.tsv`)
   are a random draw (`set.seed(20261013)`) from the replicates that were run (seeds 1001-1040 for Settings 1 and 2,
   1001-1050 for Setting 3). `01_submit_replicates.sh` submits steps 3-7 with Slurm.
4. **Generator truth** (`02_generator_truth.R`): the true score of each cell, and the S-LDSC topic enrichments with
   their block-jackknife covariance, for the original GWAS and each replicate.
5. **SCADS cell scores** (`03_scads_scores.R`, scads 0.9.1): the S-LDSC or the fine-mapped topic enrichments, as
   chosen by `select_enrichment()`, and the cell scores and FDRs. Uses the fine-mapping of step 6.
6. **SCAVENGE** (`04_scavenge_one.sh`, with the R scripts in `scavenge/`): SuSiE fine-mapping (L = 1) of the GWAS loci
   with UK Biobank LD, and SCAVENGE with the variants of PIP > 0.001. The original GWAS of each setting was run through
   the same steps.
7. **Processed files** (`06_collect.R`, `06_collect.sbatch`): `fig2_cells.rds`, `fig2_runs.tsv` and
   `fig2_settings.tsv`, copied to `output/figure2/`. The UMAP coordinates in `fig2_cells.rds` come from `05_umap.R`
   (Seurat and Signac on the simulated counts; one UMAP for the shared dataset), run once after step 1. A rerun with
   the current software gives the same groups of cells in a different arrangement, so the figure keeps the original
   coordinates (`umap_df.rds` of each run, read by `06_collect.R`).
8. **Panels** (`fig2_panels.R`): plotting functions used by `analysis/figure2.Rmd`, which draws every panel from
   `output/figure2/`.

## Software

R 4.3 with scads 0.9.1, fastTopics, Seurat, Signac, data.table, GenomicRanges, rtracklayer, SummarizedExperiment,
susieR, chromVAR, gchromVAR, SCAVENGE and BSgenome.Hsapiens.UCSC.hg38; PLINK 2; polyfun and LDSC (Python); UCSC
liftOver. The page needs only ggplot2, cowplot, patchwork and knitr.
