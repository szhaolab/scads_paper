#!/usr/bin/env bash
# 04_scavenge_one.sh -- SCAVENGE for one simulated GWAS (the comparison method of Figure 2): SuSiE fine-mapping of the
# GWAS loci, then SCAVENGE on the simulated scATAC-seq counts with the fine-mapped variants.
#   1. scavenge/assign_locus_snps_hg38.R  assign SNPs to UK Biobank LD blocks (hg38); keep blocks with a SNP at p <= 1e-6
#   2. scavenge/run_susie_hg38_keep.R     susie_rss() per block with UK Biobank LD, L single effects (default 1)
#   3. scavenge/get_fmsnps_from_susie.R   variants with PIP > 0.001 in the SCAVENGE input format
#   4. scavenge/run_scavenge.R            SCAVENGE (chromVAR/gchromVAR weighted deviations, top 5% seed cells, mutual
#                                         30-NN graph on 30 LSI dimensions, random walk gamma 0.05, set.seed(9527)); TRS
# Large intermediates are kept in a scratch folder; only the two small result files are copied to <outdir>.
#
# Reads:  <sumstats_dir>/SIM_sumstats.txt.gz (GWAS summary statistics, hg38), <se_file> (SummarizedExperiment of the
#         simulated counts, SE_7KCx260KP_5T.rds), <ref_dir>/ukb_chunks_hg38.bed and ukb_chunks_hg38_full.bed (LD blocks
#         and the paths of their UK Biobank LD matrices).
# Writes: <outdir>/SCAVENGE_results.txt (cell, z_score, seed, np_score, TRS; cells Cell1..Cell7500 in simulator order)
#         <outdir>/SCAVENGE_finemapped_input_ge0.001.txt (chr, bp, bp2, snp, PIP, trait; also used by 03_scads_scores.R)
# Usage:  04_scavenge_one.sh <run_id> <sumstats_dir> <se_file> <outdir> <r_code_dir> <ref_dir> <scratch_root> [susie_L]
# Example (replicate 1003 of Setting 1, cluster paths):
#   bash 04_scavenge_one.sh fig2a_c_1003 /dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps/fig2a_c/rep1003 \
#     /dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2/simu5_20250330_k3_final4/SE_7KCx260KP_5T.rds \
#     /dartfs/rc/lab/S/Szhao/simingz/scads-revision/gwas_reps/fig2a_c/rep1003/finemapping_L1 \
#     code/figure2/scavenge /dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/SCAVENGE /scratch/$USER/scavenge 1
set -euo pipefail

run_id=$1; sumstats_dir=$2; se_file=$3; outdir=$4
r_code_dir=$5; ref_dir=$6; scratch_root=$7
susie_L=${8:-1}

KEEP1=SCAVENGE_results.txt
KEEP2=SCAVENGE_finemapped_input_ge0.001.txt

if [[ -s "${outdir}/${KEEP1}" && -s "${outdir}/${KEEP2}" ]]; then
  echo "[${run_id}] already complete, skipping"; exit 0
fi
[[ -s "${sumstats_dir}/SIM_sumstats.txt.gz" ]] || { echo "[${run_id}] missing ${sumstats_dir}/SIM_sumstats.txt.gz" >&2; exit 2; }
[[ -s "${se_file}" ]] || { echo "[${run_id}] missing ${se_file}" >&2; exit 2; }

work="${scratch_root}/${run_id}_L${susie_L}"
rm -rf "$work"; mkdir -p "$work"
trap 'rm -rf "$work"' EXIT

# 1) SNPs to LD blocks, blocks with a significant SNP
Rscript "${r_code_dir}/assign_locus_snps_hg38.R" "${sumstats_dir}/SIM_sumstats.txt.gz" "${ref_dir}/ukb_chunks_hg38.bed" "${work}/SIM"
# 2) SuSiE per chromosome
for chr in {1..22}; do
  Rscript "${r_code_dir}/run_susie_hg38_keep.R" "${work}/SIM_chunk_sumstats.txt.gz" "${ref_dir}/ukb_chunks_hg38_full.bed" \
    "${work}/SIM_signif_loci.txt" "${work}/SIM_susie" "${chr}" "${susie_L}"
done
# 3) fine-mapped variants (PIP > 0.001)
Rscript "${r_code_dir}/get_fmsnps_from_susie.R" "$work" SIM "${susie_L}" "$work"
# 4) SCAVENGE
Rscript "${r_code_dir}/run_scavenge.R" "${se_file}" "${work}/${KEEP2}" "$work"

mkdir -p "$outdir"
for f in "$KEEP1" "$KEEP2"; do
  [[ -s "${work}/${f}" ]] || { echo "[${run_id}] expected output missing: $f" >&2; exit 3; }
  cp -p "${work}/${f}" "${outdir}/${f}"
done
echo "[${run_id}] done: results in $outdir"
