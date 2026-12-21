#!/bin/bash
#SBATCH --job-name=fig4_score
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=1-8
# 03_score_cells.sbatch: 03_score_cells.R for the eight traits, one task per row of traits.tsv. Run after
# 02_sldsc_array.sbatch. Set IBD_RUN, SLDSC_DIR, LDSC_REF, CELLS and OUT_DIR (see 03_score_cells.R) and submit from
# code/figure4/.
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export TRAITS=${TRAITS:-$PWD/traits.tsv}
label=$(awk -F'\t' -v r=$((SLURM_ARRAY_TASK_ID + 1)) 'NR == r {print $1}' "$TRAITS")
Rscript "$PWD/03_score_cells.R" "$label"
