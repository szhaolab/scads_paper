#!/bin/bash -l
# 01_gwas_replicate.sh -- one GWAS replicate of a Figure 2 setting: a new phenotype (new seed) on the same simulated
# scATAC-seq data and causal topic annotation, the GWAS, and S-LDSC of each of the 5 topics with the topic annotations
# (LD scores) of the setting's original run. The topic model is not refitted.
#   sim   simulate the phenotype of 45,000 UK Biobank individuals: h2 = 0.5; causal variants drawn with probability pi_b
#         genome-wide and pi_k in the peaks of the causal topic(s) (code/simulate_phenotype.R is the cleaned version of
#         simulate_Y.R; simulate_Y_rds.R is the same script reading the two-topic annotation of Setting 3 from an .rds)
#   gwas  PLINK 2 linear regression, one chromosome per call
#   post  summary statistics (hg19 and hg38; code/postprocess_gwas.R and code/preprocess_sumstats.R are the cleaned
#         versions), munged with polyfun, then S-LDSC per topic (baselineLD v2.2, --print-delete-vals for the jackknife)
# Reads:  the setting's original run directory (causal annotation, topic LD scores), UK Biobank genotypes (pgen),
#         polyfun/LDSC and the 1000 Genomes reference files (LDSCORE/zenodo).
# Writes: <REPS>/<setting>/rep<seed>/: ukb-s80.45/<tag>/phenores.RDS (causal effects), SIM_sumstats.txt.gz (hg38, for
#         04_scavenge_one.sh), <trait>_sumstats.txt.gz (hg19), k<k>_output/results/<trait>.{results,log,part_delete}
# Usage:  01_gwas_replicate.sh <sim|gwas|post> <setting: fig2a_c | fig2d_f | fig2g_i> <seed> [chr]
#         (01_submit_replicates.sh chains the three steps with Slurm)
set -euo pipefail
export PATH=/dartfs/rc/lab/S/Szhao/liyang/conda/base_clone/bin:$PATH
export LD_LIBRARY_PATH=/dartfs/rc/lab/S/Szhao/liyang/conda/base_clone/lib:${LD_LIBRARY_PATH:-}
STEP=$1; SET=$2; SEED=$3; CHR=${4:-}; H2=0.5
Y=/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2                       # original simulation runs
RC=$(cd "$(dirname "$0")" && pwd)/gwas_scripts; RC2=$RC                    # simulation scripts (gwas_scripts/README.md)
UKB=/dartfs/rc/lab/S/Szhao/UKBiobank/genotype; PLINK=/dartfs/rc/lab/S/Szhao/liyang/qtl_mapping/plink2
PY=/dartfs/rc/lab/S/Szhao/liyang/conda/polyfun2/bin/python3; PF=/dartfs/rc/lab/S/Szhao/liyang/polyfun; Z=/dartfs/rc/lab/S/Szhao/liyang/enrichment/LDSCORE/zenodo
CHAIN=/dartfs/rc/lab/S/Szhao/liyang/liftover
REPS=/dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps
case $SET in   # PAR = number of pi values, pi_b, pi_k (one per causal topic)
  fig2a_c) D=$Y/simu5_20250330_k3_final4; TRAIT=SIM_causal_k3;   ANN=$D/k3_annotations_use.bed; PAR="2 0.001 0.02";            SIMS=$RC/simulate_Y.R; QX=1annot_qx;;
  fig2d_f) D=$Y/simu5_20250420_k3_final2; TRAIT=SIM_causal_k3;   ANN=$D/k3_annotations_use.bed; PAR="2 0.00025 5e-3";          SIMS=$RC/simulate_Y.R; QX=1annot_qx;;
  fig2g_i) D=$Y/simu5_20250508_final8;    TRAIT=SIM_causal_k1k3; ANN=$D/annt.rds;               PAR="3 0.00025 0.0025 0.0025";
           SIMS=$RC/simulate_Y_rds.R; QX=2annot_qx;;
  *) echo "unknown setting $SET"; exit 1;;
esac
R=$REPS/$SET/rep$SEED; mkdir -p $R/ukb-s80.45/$QX; cd $R
if [ $STEP = sim ]; then
  Rscript $SIMS 1 $H2 $SEED $UKB/ $UKB/ukb_pgen_s80.45/ukb-s80.45_pgenfs.txt $ANN $R/ukb-s80.45/$QX/ $R/ukb-s80.45/ $PAR
  Rscript $RC/gen_plink_input_phenotypes.R ukb-s80.45/ $QX/ $R/
elif [ $STEP = gwas ]; then
  $PLINK --pfile $UKB/ukb_pgen_s80.45/ukb_chr${CHR}_s80.45 --psam $R/ukb-s80.45/ukb-s80.45_psam.psam --pheno $R/ukb-s80.45/$QX/phenores_Y.txt \
    --pheno-name SIM_PHENOTYPE --glm allow-no-covars --threads 4 --out $R/ukb-s80.45/$QX/gwas_chr${CHR}
elif [ $STEP = post ]; then
  Rscript $RC/preprocess_z_snp.R ukb-s80.45/ $QX/ $R/
  Rscript $RC/preprocess_ss_scads.R $R/ukb-s80.45/$QX/z_stat_all.snpgwas.txt 'chrom,pos,b,SE,alt,ref,id,p' $R/SIM_sumstats.txt.gz $CHAIN/hg19ToHg38.over.chain
  Rscript $RC2/preprocess_ss_scads2.R $R/SIM_sumstats.txt.gz 'chr,pos,beta,se,a0,a1,snp,pval' $R/${TRAIT}_sumstats.txt.gz $CHAIN/hg38ToHg19.over.chain True
  $PY $PF/munge_polyfun_sumstats.py --sumstats $R/${TRAIT}_sumstats.txt.gz --n 45000 --out $R/${TRAIT}_munged_sumstats.parquet
  for k in 1 2 3 4 5; do mkdir -p $R/k${k}_output/results
    $PY $PF/ldsc.py --h2 $R/${TRAIT}_munged_sumstats.parquet --ref-ld-chr $D/k${k}_output/annotations/$TRAIT/$TRAIT.,$Z/1000G_Phase3_baselineLD_v2.2_ldscores/baselineLD. \
      --frqfile-chr $Z/1000G_Phase3_frq/1000G.EUR.QC. --w-ld-chr $Z/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot --print-coefficients --print-delete-vals --out $R/k${k}_output/results/$TRAIT; done
fi
echo "DONE $STEP $SET $SEED $CHR"
