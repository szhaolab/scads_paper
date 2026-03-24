configfile: "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/code/workflow2/config4_new_hg38_k5_fdr_gc.yaml"

import os
from snakemake.io import expand, glob_wildcards
import pandas as pd

# Create log directory if it doesn't exist
logdir = "log/"
os.makedirs(logdir, exist_ok=True)

# Load configuration parameters
OUT_DIR = config["output_dir"]
SCTYPE = config["scATAC_type"] 
R_CODE_DIR = config["R_code"]
TRAIT = config["gwas_trait"]
NUM_TOPICS = config["num_topics"]
GWAS_N = config.get("GWAS_n_samp")
NUM_THREADS = config.get("num_threads", 1)
N_MCMC = config.get("num_sims", 1000) 
NUM_CORES = config.get("num_cores", 8) 
BASELINE_METHOD = config["calc_baseline_method"]
BL_CELLTYPE_CELLS = config.get("baseline_celltype_cells", "NULL"),    
BL_PEAKS = config.get("baseline_peaks_bed", "NULL"),

# Cleaned sumstats colnames 
COLUMNS = config["gwas_sumstats_cols"]

# Running polyFUN
POLYFUN_PATH = config["polyfun_path"]
LDSC_PATH = config["ldsc_path"]
ONEKG_PATH = config["onekg_path"]
BASELINE_DIR = config["baseline_path"]
FRQFILE_PREF = config["frq_path"]
HM3_SNPS = config["hm3_snps"]
WEIGHTS_PREF = config["weights_path"]
CONT_TOPIC_ANNOT = config.get("use_cont_topics")

# Snakemake for running scads on real data

rule all:
    input:
        expand(OUT_DIR + 'scATAC_{sctype}_counts_matrix.rds', sctype=SCTYPE),
        expand(OUT_DIR + '{trait}_sumstats.txt.gz', trait=TRAIT),
        expand(OUT_DIR + 'scads_{n_topics}Topics_results.rds', n_topics=NUM_TOPICS)

rule preprocess_scATAC:
    input:
        count_matrix_input=config["count_matrix_input_file"],
        chain_file=config["scATAC_chain_file"],
    output:
        counts_lifted_rds=expand(OUT_DIR + 'scATAC_{sctype}_counts_matrix.rds', sctype=SCTYPE)
    params:
        scATAC_type=config["scATAC_type"],
        liftover=config["scATAC_liftover"],
        output_dir=OUT_DIR
    shell:
        """
        Rscript {R_CODE_DIR}preprocess_scATAC3_use.R {input.count_matrix_input} {params.scATAC_type} {params.output_dir} {params.liftover} {input.chain_file}
        """

rule preprocess_ss:
    input:
        sumstats=config["gwas_sumstats_input_file"],
        chain_file=config["gwas_chain_file"],
    output:
        cleaned_sumstats = expand(OUT_DIR + '{trait}_sumstats.txt.gz', trait=TRAIT)
    params:
        col_names = COLUMNS,  # e.g. "chrom,pos,b,SE,alt,ref,id,p"
        R_script  = R_CODE_DIR + 'preprocess_ss_scads2.R',
        liftover = config["gwas_liftover"]
    shell:
        """
        Rscript {params.R_script} {input.sumstats} '{params.col_names}' {output.cleaned_sumstats} {input.chain_file} {params.liftover}
        """

rule run_scads:
    input:
        cm = expand(OUT_DIR + 'scATAC_{sctype}_counts_matrix.rds', sctype=SCTYPE),
        ss = expand(OUT_DIR + '{trait}_sumstats.txt.gz', trait=TRAIT)
    output:
        res  = expand(OUT_DIR + 'scads_{n_topics}Topics_results.rds', n_topics=NUM_TOPICS)
    params:
        n_topics        = NUM_TOPICS,
        n_sims          = N_MCMC,      
        n_cores         = NUM_CORES,
        baseline_method = BASELINE_METHOD,
        bl_celltype_cells     = BL_CELLTYPE_CELLS,    
        bl_peaks        = BL_PEAKS,
        sumstats_dir    = OUT_DIR,
        gwas_n          = GWAS_N,
        trait           = TRAIT,
        outdir          = OUT_DIR,
        polyfun_path    = POLYFUN_PATH,
        ldsc_path       = LDSC_PATH,
        onekg_path      = ONEKG_PATH,
        baseline_pref   = BASELINE_DIR,
        frq_prefix      = FRQFILE_PREF,
        hm3_snps        = HM3_SNPS,
        weights_pref    = WEIGHTS_PREF,
        cont_topics     = CONT_TOPIC_ANNOT
    threads: NUM_THREADS
    shell:
        """
        Rscript {R_CODE_DIR}run_scads3.R \
          {input.cm} \
          {params.n_topics} \
          {params.n_sims} \
          {params.n_cores} \
          {params.baseline_method} \
          '{params.bl_celltype_cells}' \
          '{params.bl_peaks}' \
          {params.sumstats_dir} \
          {params.gwas_n} \
          {params.trait} \
          {params.outdir} \
          {params.polyfun_path} \
          {params.ldsc_path} \
          {params.onekg_path} \
          {params.baseline_pref} \
          {params.frq_prefix} \
          {params.hm3_snps} \
          {params.weights_pref} \
          {params.cont_topics}
        """

