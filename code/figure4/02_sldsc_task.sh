#!/bin/bash
# 02_sldsc_task.sh <label> <k>
#
# S-LDSC of one trait (a row of traits.tsv) on the annotation of topic k of the shared topic model.
#
# All eight traits use the topic model and topic annotations of the IBD run (01_run_scads_ibd.R). The LD scores of a
# topic annotation do not depend on the trait, so they are taken from that run and only the regression is run here.
# The output keeps the layout scads() writes, which ldsc_jackknife_cov() and get_cs() read:
#   $SLDSC_DIR/<label>/k<k>_output/annotations/<T>/<T>.<chr>.{annot.gz,l2.ldscore.gz,l2.M,l2.M_5_50}  (links)
#   $SLDSC_DIR/<label>/k<k>_output/results/<T>.{results,log,delete,part_delete}
# where <T> is the trait column of traits.tsv. IBD itself needs no run: its results are in the IBD run folder.
#
# The call is that of scads (build_sldsc_command("h2")): PolyFun's ldsc.py --h2 with the baseline-LD v2.2 model,
# 1000 Genomes EUR allele frequencies and HapMap3 regression weights without the MHC, --overlap-annot
# --print-coefficients --print-delete-vals.
#
# Environment:
#   IBD_RUN     output folder of 01_run_scads_ibd.R
#   SLDSC_DIR   output root for the other traits
#   MUNGED_DIR  munged summary statistics, <T>_munged_sumstats.parquet (PolyFun munge_polyfun_sumstats.py, as run by
#               scads() for each trait)
#   LDSC_REF    1000 Genomes reference folder (see 01_run_scads_ibd.R)
#   POLYFUN     PolyFun code folder; PYTHON  python3 with PolyFun's dependencies
#   TRAITS      traits.tsv (default: next to this script)
set -euo pipefail
LABEL=$1; K=$2
: "${IBD_RUN:?}" "${SLDSC_DIR:?}" "${MUNGED_DIR:?}" "${LDSC_REF:?}" "${POLYFUN:?}"
PYTHON=${PYTHON:-python3}
TRAITS=${TRAITS:-$(dirname "$0")/traits.tsv}

T=$(awk -F'\t' -v l="$LABEL" 'NR > 1 && $1 == l {print $2}' "$TRAITS")
[ -n "$T" ] || { echo "label $LABEL not in $TRAITS"; exit 1; }
D=$SLDSC_DIR/$LABEL/k${K}_output
mkdir -p "$D/annotations/$T" "$D/results"

# the topic's annotation and LD scores, from the IBD run, under the trait's name
for f in "$IBD_RUN/k${K}_output/annotations/IBD/"IBD.*; do b=$(basename "$f"); ln -sfn "$f" "$D/annotations/$T/${T}${b#IBD}"; done
ln -sfn "$IBD_RUN/k${K}_output/k${K}_annotations.bed" "$D/k${K}_annotations.bed"
ln -sfn "$MUNGED_DIR/${T}_munged_sumstats.parquet" "$D/${T}_munged_sumstats.parquet"

echo "trait $T topic $K start $(date)"
"$PYTHON" "$POLYFUN/ldsc.py" \
  --h2 "$D/${T}_munged_sumstats.parquet" \
  --ref-ld-chr "$D/annotations/$T/$T.,$LDSC_REF/1000G_Phase3_baselineLD_v2.2_ldscores/baselineLD." \
  --frqfile-chr "$LDSC_REF/1000G_Phase3_frq/1000G.EUR.QC." \
  --w-ld-chr "$LDSC_REF/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC." \
  --overlap-annot --print-coefficients --print-delete-vals \
  --out "$D/results/$T"
echo "end $(date)"
