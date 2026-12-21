#!/bin/bash
#SBATCH --job-name=fig2_collect
#SBATCH --account=free
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=fig2_collect_%j.out
# Builds the processed inputs of the Figure 2 page with 06_collect.R (submit from code/figure2: sbatch 06_collect.sbatch [OUT]);
# copy OUT/fig2_* to output/figure2/ of the repository.
set -euo pipefail
export PATH=/dartfs/rc/lab/S/Szhao/liyang/conda/base_clone/bin:$PATH
export LD_LIBRARY_PATH=/dartfs/rc/lab/S/Szhao/liyang/conda/base_clone/lib:${LD_LIBRARY_PATH:-}
Rscript $SLURM_SUBMIT_DIR/06_collect.R "$@"
