##############################################################################
# polyfun_susie_pipeline.smk
# PolyFUN + SuSiE fine-mapping pipeline (Zhao Lab)
#
# All parameters are supplied via a config.yaml; no hardcoded paths.
# See config.yaml for parameter descriptions.
#
# Usage:
#   snakemake -s polyfun_susie_pipeline.smk \
#       --configfile /path/to/config.yaml \
#       --jobs 80 \
#       --cluster "qsub -l walltime=12:00:00,nodes=1:ppn=4,mem=32gb -j oe" \
#       --latency-wait 60
##############################################################################

import os

# ---------------------------------------------------------------------------
# Configuration — all paths from config.yaml
# ---------------------------------------------------------------------------
traits     = config["traits"]
Ls         = config.get("L_values", [1, 5])
chrom      = [str(c) for c in range(1, 23)]

polyfun    = config["polyfun_dir"]
ldsc_dir   = config.get("ldsc_dir", config["polyfun_dir"])

pdout      = config["output_dir"].rstrip("/") + "/"
ld_dir     = config["ld_dir"]

baseline   = config["baseline_prefix"]
onekg      = config["onekg_prefix"]
weights    = config["weights_prefix"]

ld_file_prefix   = config.get("ld_file_prefix", "ukb_b37_0.1_chr")
run_no_prior     = config.get("run_no_prior", True)

trait_params     = config["trait_params"]

# Resolve signif_loci_file per trait:
# If set to "auto", the pipeline generates it via get_signif_loci rule;
# otherwise use the user-supplied path directly.
def get_signif_loci_path(trait):
    val = trait_params[trait].get("signif_loci_file", "auto")
    if val == "auto":
        return results + trait + "_signif_loci.txt"
    return val

# R scripts live alongside this Snakemake file
script_dir        = os.path.dirname(workflow.snakefile)

# Output subdirectories
results         = pdout + "results/"
finemapping     = pdout + "finemapping/"
annotations     = pdout + "annotations/"
munged_sumstats = pdout + "munged_sumstats/"

logdir = pdout + "log/"
os.makedirs(logdir, exist_ok=True)

# ---------------------------------------------------------------------------
# Wildcard constraints
# ---------------------------------------------------------------------------
wildcard_constraints:
    L = r"\d+"

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------
def all_targets(wildcards):
    targets = []
    targets += expand(results + "{t}_enrichment.results", t=traits)
    targets += expand(results + "{t}/{t}.{c}.snpvar_ridge_constrained.gz",
                      t=traits, c=chrom)
    targets += expand(finemapping + "processed/{t}_finemapped_susie_L{L}_expanded.txt.gz",
                      t=traits, L=Ls)
    if run_no_prior:
        targets += expand(finemapping + "processed/{t}_finemapped_susie_L{L}_noPrior_expanded.txt.gz",
                          t=traits, L=Ls)
    return targets

rule all:
    input: all_targets

# ---------------------------------------------------------------------------
# Rules
# ---------------------------------------------------------------------------

rule get_signif_loci:
    input:
        sumstats  = lambda wc: trait_params[wc.traits]["sumstats_dir"].rstrip("/") + \
                               "/" + wc.traits + "_sumstats.txt.gz",
        ldblocks  = lambda wc: trait_params[wc.traits]["ldblocks_file"]
    output:
        results + "{traits}_signif_loci.txt"
    shell:
        "Rscript {script_dir}/get_signif_loci.R {input.sumstats} {input.ldblocks} {output}"


rule munge_sumstats:
    input:
        lambda wc: trait_params[wc.traits]["sumstats_dir"].rstrip("/") + \
                   "/" + wc.traits + "_sumstats.txt.gz"
    output:
        munged_sumstats + "{traits}_munged_sumstats.parquet"
    params:
        n = lambda wc: trait_params[wc.traits]["n_sample"]
    shell:
        "python {polyfun}munge_polyfun_sumstats.py "
        "--sumstats {input} --n {params.n} --out {output}"


rule create_annotations:
    input:
        bim      = onekg + "{chrom}.bim",
        baseline = baseline + "{chrom}.annot.gz"
    output:
        annot = annotations + "{traits}/{traits}.{chrom}.annot.gz",
        M     = annotations + "{traits}/{traits}.{chrom}.l2.M"
    params:
        bed = lambda wc: trait_params[wc.traits]["bed_dir"].rstrip("/") + "/"
    shell:
        "Rscript {script_dir}/create_annotations.R "
        "{input.bim} {params.bed} {input.baseline} {output.annot} {output.M}"


rule compute_ld_scores:
    input:
        annotations + "{traits}/{traits}.{chrom}.annot.gz"
    output:
        annotations + "{traits}/{traits}.{chrom}.l2.ldscore.parquet"
    params:
        prefix = onekg + "{chrom}"
    shell:
        """
        python {polyfun}compute_ldscores.py \
            --bfile {params.prefix} \
            --annot {input} \
            --out {output}
        """


rule polyfun_ldsc:
    input:
        munged_sumstats + "{traits}_munged_sumstats.parquet",
        expand(annotations + "{{traits}}/{{traits}}.{c}.l2.ldscore.parquet", c=chrom)
    output:
        expand(results + "{{traits}}/{{traits}}.{c}.snpvar_ridge.gz",             c=chrom),
        expand(results + "{{traits}}/{{traits}}.{c}.snpvar_ridge_constrained.gz", c=chrom)
    params:
        ld_prefix  = annotations + "{traits}/{traits}.",
        out_prefix = results + "{traits}/{traits}"
    shell:
        """
        python {polyfun}polyfun.py \
            --compute-h2-L2 \
            --no-partitions \
            --output-prefix {params.out_prefix} \
            --sumstats {input[0]} \
            --ref-ld-chr {params.ld_prefix} \
            --w-ld-chr {weights} \
            --allow-missing
        """


rule enrichment_ldsc:
    input:
        munged_sumstats + "{traits}_munged_sumstats.parquet",
        expand(annotations + "{{traits}}/{{traits}}.{c}.l2.ldscore.parquet", c=chrom)
    output:
        results + "{traits}_enrichment.results"
    params:
        annot_prefix = annotations + "{traits}/{traits}.",
        out_prefix   = results + "{traits}_enrichment"
    shell:
        """
        python {polyfun}ldsc.py --h2 {input[0]} \
            --ref-ld-chr {params.annot_prefix} \
            --w-ld-chr {weights} \
            --not-M-5-50 \
            --out {params.out_prefix} \
            --overlap-annot \
            --print-coefficients \
        && sed -i 's/_0//g' {output}
        """


rule run_finemapping_expanded:
    input:
        raw_sumstats = lambda wc: trait_params[wc.traits]["sumstats_dir"].rstrip("/") + \
                                  "/" + wc.traits + "_sumstats.txt.gz",
        signif_loci  = lambda wc: get_signif_loci_path(wc.traits),
        snpvar       = expand(results + "{{traits}}/{{traits}}.{c}.snpvar_ridge_constrained.gz",
                              c=chrom)
    output:
        finemapping + "processed/{traits}_finemapped_susie_L{L}_expanded.txt.gz"
    params:
        snpvar_dir     = results + "{traits}/",
        tmpdir         = lambda wc: finemapping + f"tmp/{wc.traits}_susie_L{wc.L}_expanded/",
        n_sample       = lambda wc: trait_params[wc.traits]["n_sample"],
        ld_file_prefix = ld_file_prefix
    shell:
        """
        Rscript {script_dir}/run_susie.R \
            {input.raw_sumstats} \
            {params.snpvar_dir} \
            {input.signif_loci} \
            {ld_dir} \
            {output} \
            {params.tmpdir} \
            {wildcards.L} \
            TRUE \
            {params.n_sample} \
            {params.ld_file_prefix} \
        && echo "Merge successful - cleaning up intermediates" \
        && rm -rf {params.tmpdir}
        """


rule run_finemapping_noPrior_expanded:
    input:
        raw_sumstats = lambda wc: trait_params[wc.traits]["sumstats_dir"].rstrip("/") + \
                                  "/" + wc.traits + "_sumstats.txt.gz",
        signif_loci  = lambda wc: get_signif_loci_path(wc.traits),
        snpvar       = expand(results + "{{traits}}/{{traits}}.{c}.snpvar_ridge_constrained.gz",
                              c=chrom)
    output:
        finemapping + "processed/{traits}_finemapped_susie_L{L}_noPrior_expanded.txt.gz"
    params:
        snpvar_dir     = results + "{traits}/",
        tmpdir         = lambda wc: finemapping + f"tmp/{wc.traits}_susie_L{wc.L}_noPrior_expanded/",
        n_sample       = lambda wc: trait_params[wc.traits]["n_sample"],
        ld_file_prefix = ld_file_prefix
    shell:
        """
        Rscript {script_dir}/run_susie.R \
            {input.raw_sumstats} \
            {params.snpvar_dir} \
            {input.signif_loci} \
            {ld_dir} \
            {output} \
            {params.tmpdir} \
            {wildcards.L} \
            FALSE \
            {params.n_sample} \
            {params.ld_file_prefix} \
        && echo "Merge successful - cleaning up intermediates" \
        && rm -rf {params.tmpdir}
        """
