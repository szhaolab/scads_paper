#!/bin/bash
# 01_submit_replicates.sh -- submits, with Slurm, everything behind the Figure 2 page for the 20 GWAS replicates of each
# setting (replicate_seeds.tsv) and for the original GWAS of each setting:
#   per replicate: 01_gwas_replicate.sh sim -> gwas (22 chromosomes) -> post, then 02_generator_truth.R and
#                  04_scavenge_one.sh (SuSiE L = 1; its fine-mapped variants are also the input of 03)
#   per setting:   02_generator_truth.R and 03_scads_scores.R for the original GWAS, 03_scads_scores.R for the replicates
#   at the end:    06_collect.R (the files of output/figure2/)
# The original GWAS, its S-LDSC runs, topic model and SCAVENGE run come from the setting's simulation run (README.md).
# Usage: bash 01_submit_replicates.sh            (run from code/figure2 on the cluster)
set -euo pipefail
C=$(pwd); LOG=/dartfs/rc/lab/S/Szhao/simingz/scads-revision/scads_paper_build/figure2/logs; mkdir -p $LOG
# R 4.3.2 with the packages of the pipeline; SCADS_SRC = source of scads 0.9.1 (03_scads_scores.R)
ENV="${SCADS_ENV:-}"   # commands that set up R (and R_LIBS) on your cluster, e.g. "module load R; export R_LIBS=..."
Y=/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2; REPS=/dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps
REF=/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/SCAVENGE
declare -A SE=([fig2a_c]=$Y/simu5_20250330_k3_final4/SE_7KCx260KP_5T.rds [fig2d_f]=$Y/simu5_20250420_k3_final2/SE_7KCx260KP_5T.rds
               [fig2g_i]=$Y/simu5_20250508_final8/SE_7KCx260KP_5T.rds)
SB="sbatch --parsable --account=free --time=24:00:00"
ALL=""
for SET in fig2a_c fig2d_f fig2g_i; do
  o=$($SB --mem=64G --job-name=f2_truth_${SET}_orig --output=$LOG/truth_${SET}_original.log --wrap "$ENV; Rscript $C/02_generator_truth.R $SET original")
  o3=$($SB --mem=40G --cpus-per-task=2 --dependency=afterok:$o --job-name=f2_cs_${SET}_orig --output=$LOG/scores_${SET}_original.log \
       --wrap "$ENV; Rscript $C/03_scads_scores.R $SET original"); ALL="$ALL:$o3"
  DEP=""
  for SEED in $(awk -F'\t' -v s=$SET '$2 == s {print $3}' $C/replicate_seeds.tsv); do
    a=$($SB --mem=64G --cpus-per-task=8 --job-name=f2_sim_${SET}_${SEED} --output=$LOG/sim_${SET}_${SEED}.log $C/01_gwas_replicate.sh sim $SET $SEED)
    b=$($SB --mem=32G --cpus-per-task=4 --array=1-22 --dependency=afterok:$a --job-name=f2_gwas_${SET}_${SEED} --output=$LOG/gwas_${SET}_${SEED}_%a.log \
         --wrap "bash $C/01_gwas_replicate.sh gwas $SET $SEED \$SLURM_ARRAY_TASK_ID")
    c=$($SB --mem=64G --cpus-per-task=4 --dependency=afterok:$b --job-name=f2_post_${SET}_${SEED} --output=$LOG/post_${SET}_${SEED}.log $C/01_gwas_replicate.sh post $SET $SEED)
    e=$($SB --mem=64G --dependency=afterok:$c --job-name=f2_truth_${SET}_${SEED} --output=$LOG/truth_${SET}_${SEED}.log --wrap "$ENV; Rscript $C/02_generator_truth.R $SET $SEED")
    f=$($SB --mem=64G --cpus-per-task=4 --dependency=afterok:$c --job-name=f2_scav_${SET}_${SEED} --output=$LOG/scav_${SET}_${SEED}.log \
         --wrap "export PATH=/dartfs/rc/lab/S/Szhao/liyang/conda/base_clone/bin:\$PATH; bash $C/04_scavenge_one.sh ${SET}_${SEED} $REPS/$SET/rep$SEED ${SE[$SET]} $REPS/$SET/rep$SEED/finemapping_L1 $C/scavenge $REF /scratch/\$USER/scavenge 1")
    DEP="$DEP:$e:$f"
  done
  g=$($SB --mem=40G --cpus-per-task=2 --dependency=afterok$DEP --job-name=f2_cs_${SET} --output=$LOG/scores_${SET}.log --wrap "$ENV; Rscript $C/03_scads_scores.R $SET replicates")
  ALL="$ALL:$g"; echo "$SET submitted"
done
h=$($SB --mem=16G --dependency=afterok$ALL --job-name=f2_collect --output=$LOG/collect.log --wrap "$ENV; Rscript $C/06_collect.R")
echo "collect job $h"
