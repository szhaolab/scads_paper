#!/bin/bash
# Figure 6: runs the steps of code/figure6 (see README.md) after the scads() run (step 0) and the fine-mapping.
# Edit the input locations below. Run from the repository root; the outputs go to output/figure6/.
set -euo pipefail
RUN_DIR=runs/colon_IBD_K15                     # scads() output: scads_15Topics_results.rds, k*_output/, the hg19 count matrix
COUNTS_HG19=$RUN_DIR/scATAC_Hickey_colon_epi_44K_counts_matrix.rds
COUNTS_HG38=data/Hickey_2023/scATAC_Hickey_colon_epithelial_counts_matrix.rds   # the scads() input (hg38 peaks)
UMAP_XLSX=data/Hickey_2023/41586_2023_5915_MOESM15_ESM_UMAP.xlsx             # Supplementary Data with the UMAP sheet
FRAG_DIR=data/Hickey_2023/fragments/colon      # <sample>_atac_fragments.tsv.gz + .tbi
CHAIN_DIR=data/liftover                        # hg19ToHg38.over.chain, hg38ToHg19.over.chain (UCSC)
FINEMAP=finemapping/IBD_finemapped_susie_L5.txt.gz   # PolyFun + SuSiE output, all loci
OUT=output/figure6
C=code/figure6

Rscript $C/01_cell_scores.R $RUN_DIR $OUT/fig6_cell_scores.tsv.gz
Rscript $C/02_umap_subset.R $UMAP_XLSX $OUT/fig6_cell_scores.tsv.gz $OUT/fig6b_cells.tsv.gz
Rscript $C/03_trajectory.R $COUNTS_HG38 $OUT/fig6b_cells.tsv.gz $OUT        # R with monocle3
Rscript $C/04_pip_track.R $FINEMAP $OUT
Rscript $C/05_coverage.R $COUNTS_HG19 $FRAG_DIR $CHAIN_DIR $OUT/fig6b_cells.tsv.gz $OUT/fig6_cell_scores.tsv.gz $FINEMAP $OUT

# panels d-f, after organoid_seurat.R and organoid_sceptre.R (see README.md)
# Rscript $C/06_organoid_export.R organoid/NT_comb.rds organoid/sceptre_discovery.rds $OUT
