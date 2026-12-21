#!/bin/bash
#SBATCH --job-name=fig4_sldsc
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --array=1-175%60
# 02_sldsc_array.sbatch: the 7 traits other than IBD x 25 topics, one S-LDSC regression per task (02_sldsc_task.sh).
# Task t runs trait row ceil(t / 25) of traits.tsv without IBD and topic ((t - 1) mod 25) + 1.
# Memory: SLE (0.9 million SNPs) needs about 4 GB, the traits with 10-50 million SNPs more than 8 GB.
# Set IBD_RUN, SLDSC_DIR, MUNGED_DIR, LDSC_REF, POLYFUN, PYTHON (see 02_sldsc_task.sh) and submit from code/figure4/.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TRAITS=${TRAITS:-$PWD/traits.tsv}
mapfile -t L < <(awk -F'\t' 'NR > 1 && $1 != "IBD" {print $1}' "$TRAITS")
t=${SLURM_ARRAY_TASK_ID}; i=$(( (t - 1) / 25 )); k=$(( (t - 1) % 25 + 1 ))
bash "$PWD/02_sldsc_task.sh" "${L[$i]}" "$k"
