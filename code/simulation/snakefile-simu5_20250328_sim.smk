configfile: "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/code/workflow3/config-simu5-3-3-final2-s1.yaml"

import os
from snakemake.io import expand, glob_wildcards
import pandas as pd

# Get the name of the current Snakemake file
current_snakemake_file = os.path.basename(__file__).replace('.smk', '')

## Snakemake for simulating data for scads and running scads
# Overall steps:
# 1. Simulating scATAC data via fastTopics model 
# 2. Simulate GWAS phenotype (adapted from Qiaoxue's script) - 1 core
# 3. Run GWAS to get sumstats (Qiaoxue's script) - multi-core
# 4. Run method scads, run_scads.R: take args then calc scDS

# Load configuration parameters
REF_DIR = config["ref_dir"]
BULK_DIR = config["bulk_dir"]
OUT_DIR = config["out_dir"]
R_CODE_DIR = config["R_code"]
# GENO_FILE = config["geno_file"]
NUM_CELLS = config["num_cells"]
NUM_PEAKS = config["num_peaks"]
NUM_TOPICS_SIM = config["num_topics_sim"]
NUM_TOPICS_SCADS = config["num_topics_scads"]
NUM_THREADS = config.get("num_threads", 1)  # Default to 1 if not specified
USE_BULK = config.get("use_bulk")
BULK_COL = config.get("bulk_col_to_use")
LIFTOVER = config["liftover_chain_hg19_to_hg38"]
TRAIT = config.get("trait", "SIM")
GWAS_N = config.get("GWAS_n_samp")
ALPHA = config["alpha"]         # e.g. "0.2" or "0.1,0.3,0.7"
OPEN_THRESHOLD = config["open_threshold"]  # e.g. 5

CAUSAL_TOPIC = config.get("causal_topic", "k1")  # e.g. "k1"
# CAUSAL_TOPICS = config.get("causal_topics", [1])  
LIFTOVER_38to19 = config["liftover_chain_hg38_to_hg19"]

MYHOMEDIR = config["myHomeDir"]
DATA_TAG = config["data_tag"] # genotype data tag: e.g. ukb-s80.45
SIM_TAG = config["sim_tag"] # simulation tag: e.g. null_only
SIG2E = config["sig2_e"]
H2 = config["h2"]
SEED = config["seed"]
PIK = config["pi_k"]
PIK_NUM = len(PIK)

POLYFUN_PATH = config["polyfun_path"]
LDSC_PATH = config["ldsc_path"]
ONEKG_PATH = config["onekg_path"]
BASELINE_DIR = config["baseline_path"]
FRQFILE_PREF = config["frq_path"]
HM3_SNPS = config["hm3_snps"]

# Precompute num_cells_k and num_peaks_k
NUM_CELLS_K = int(NUM_CELLS) // 1000  # Integer division to get values like 1, 5, etc.
NUM_PEAKS_K = int(NUM_PEAKS) // 1000

# Define chromosomes to process
chrs = range(1, 23)
# CHROMOSOMES = [str(chr_num) for chr_num in range(1, 23)]

# Cleaned sumstats colnames 
COLUMNS = "chrom,pos,b,SE,alt,ref,id,p"

rule all:
    input:
        expand(OUT_DIR + 'sim_scATAC_{num_cells_k}KCx{num_peaks_k}KP_{num_topics}T.RData',
               num_cells_k=[NUM_CELLS_K], num_peaks_k=[NUM_PEAKS_K], num_topics=[NUM_TOPICS_SIM]),
        expand(OUT_DIR + 'count_matrix_{num_cells_k}KCx{num_peaks_k}KP_{num_topics}T.rds',
               num_cells_k=[NUM_CELLS_K], num_peaks_k=[NUM_PEAKS_K], num_topics=[NUM_TOPICS_SIM]),
        expand(OUT_DIR + 'SE_{num_cells_k}KCx{num_peaks_k}KP_{num_topics}T.rds',
               num_cells_k=[NUM_CELLS_K], num_peaks_k=[NUM_PEAKS_K], num_topics=[NUM_TOPICS_SIM]),
        expand(OUT_DIR + 'k{topic}_annotations.bed', topic=range(1, NUM_TOPICS_SIM + 1)),
        f"{OUT_DIR}{CAUSAL_TOPIC}_annotations_use.bed",
        OUT_DIR + DATA_TAG + "ukb-s80.45_pvarfs.txt",
        OUT_DIR + DATA_TAG + SIM_TAG + "phenores.RDS",
        OUT_DIR + DATA_TAG + "ukb-s80.45_pgenfs.txt",
        OUT_DIR + DATA_TAG + SIM_TAG + "phenores_Y.txt",
        OUT_DIR + DATA_TAG + "ukb-s80.45_psam.psam",
        expand(OUT_DIR + DATA_TAG + SIM_TAG + "gwas_chr{chr}.SIM_PHENOTYPE.glm.linear", chr=chrs), 
        OUT_DIR + DATA_TAG + SIM_TAG + "z_stat_all.snpgwas.txt",
        expand(OUT_DIR + '{trait}_sumstats.txt.gz', trait=TRAIT),
        # expand(OUT_DIR + 'scads_{n_topics}Topics_results.rds', n_topics=NUM_TOPICS_SCADS),
        # OUT_DIR + "enrichment_results.txt",
        # OUT_DIR + "sim_enrichment_results.txt"

rule sim_scATAC:
    input:
        ref_file=REF_DIR,
        bulk_file=BULK_DIR
    output:
        expand(OUT_DIR + 'sim_scATAC_{nc_k}KCx{np_k}KP_{nt}T.RData',
               nc_k=[NUM_CELLS_K], np_k=[NUM_PEAKS_K], nt=[NUM_TOPICS_SIM]),
        expand(OUT_DIR + 'count_matrix_{nc_k}KCx{np_k}KP_{nt}T.rds',
               nc_k=[NUM_CELLS_K], np_k=[NUM_PEAKS_K], nt=[NUM_TOPICS_SIM]),
        expand(OUT_DIR + 'SE_{nc_k}KCx{np_k}KP_{nt}T.rds',
               nc_k=[NUM_CELLS_K], np_k=[NUM_PEAKS_K], nt=[NUM_TOPICS_SIM]),
        bed_files=expand(OUT_DIR + 'k{topic}_annotations.bed', topic=range(1, NUM_TOPICS_SIM+1))
    params:
        num_cells=NUM_CELLS,
        num_peaks=NUM_PEAKS,
        num_topics=NUM_TOPICS_SIM,
        output_dir=OUT_DIR,
        num_threads=NUM_THREADS,
        use_bulk=USE_BULK,
        bulk_col=BULK_COL,
        alpha=ALPHA,
        open_threshold=OPEN_THRESHOLD,
        liftover_chain=LIFTOVER
    shell:
        """
        Rscript {R_CODE_DIR}sim_scATAC2_hg38_PNMF2.R {params.num_cells} {params.num_peaks} {params.num_topics} {input.ref_file} {params.output_dir} {params.alpha} {params.open_threshold} {params.liftover_chain} {params.num_threads} {params.use_bulk} {input.bulk_file} "{params.bulk_col}"
        """

rule preprocess_annot_liftover:
    input:
        annot_file=f"{OUT_DIR}{CAUSAL_TOPIC}_annotations.bed"
    output:
        use_annot=f"{OUT_DIR}{CAUSAL_TOPIC}_annotations_use.bed"
    params:
        chain=LIFTOVER_38to19
    shell:
        """
        # 1) LiftOver from hg38 to hg19
        liftOver {input.annot_file} {params.chain} {output.use_annot}.lifted {output.use_annot}.unmapped

        # 2) Convert to desired 5-column format with awk
        #    "V1"   "Chr"    "Pos_start"  "Pos_end"  "Annotation"
        #    plus we embed the topic name in the "Annotation" column
        awk -v start=1 -v annotation="{CAUSAL_TOPIC}" '
            BEGIN {{
                OFS = "\\t";
                print "V1", "Chr", "Pos_start", "Pos_end", "Annotation"
            }}
            {{
                # For lines like "chr1  100  200"
                # strip "chr" from $1 to get numeric portion
                chr_num = substr($1, 4)
                v1 = start + NR - 1
                print v1, chr_num, $2, $3, annotation
            }}
        ' {output.use_annot}.lifted > {output.use_annot}

        # 3) Cleanup temporary files
        rm {output.use_annot}.lifted {output.use_annot}.unmapped
        """

rule get_GWAS_Y:
    input:
        X_dir = MYHOMEDIR + "UKBiobank/genotype/ukb_pgen_s80.45/ukb-s80.45_pgenfs.txt",
        Rscript = R_CODE_DIR + "simulate_Y.R",
        annt_liver_dir = f"{OUT_DIR}{CAUSAL_TOPIC}_annotations_use.bed"
    output:
        pvarfs = OUT_DIR + DATA_TAG + "ukb-s80.45_pvarfs.txt",
        phenores = OUT_DIR + DATA_TAG + SIM_TAG + "phenores.RDS",
        pgenfs = OUT_DIR + DATA_TAG + "ukb-s80.45_pgenfs.txt"
    params:
        X_root_dir = MYHOMEDIR + "UKBiobank/genotype/",
        dataoutputdir = OUT_DIR + DATA_TAG,
        outputdir = OUT_DIR + DATA_TAG + SIM_TAG,
        sig2_e = config["sig2_e"],
        h2 = config["h2"],
        seed = config["seed"],
        pi_k = config["pi_k"],
        pik_num = PIK_NUM
    resources: 
        cpus=24,
        mem=64000
    shell:
        """
        # Run the R script to get Y
        Rscript {input.Rscript} {params.sig2_e} {params.h2} {params.seed} {params.X_root_dir} {input.X_dir} {input.annt_liver_dir} {params.outputdir} {params.dataoutputdir} {params.pik_num} {params.pi_k}
        """

rule prep_plink_inputs:
    input:
        phenores_res = OUT_DIR + DATA_TAG + SIM_TAG + "phenores.RDS",
        Rscript_prep_plink_inputs = R_CODE_DIR + "gen_plink_input_phenotypes.R"
    output:
        Y_res = OUT_DIR + DATA_TAG + SIM_TAG + "phenores_Y.txt",
        psam_res = OUT_DIR + DATA_TAG + "ukb-s80.45_psam.psam"
    params:
        data_tag = DATA_TAG,
        sim_tag = SIM_TAG,
        out_dir = OUT_DIR
    shell:
        """
        # Run the R script to get Y
        Rscript {input.Rscript_prep_plink_inputs} {params.data_tag} {params.sim_tag} {params.out_dir}
        """

rule plink_gwas:
    input:
        pgenfile = MYHOMEDIR + "UKBiobank/genotype/ukb_pgen_s80.45/ukb_chr{chr}_s80.45.pgen",
        pvarfile = MYHOMEDIR + "UKBiobank/genotype/ukb_pgen_s80.45/ukb_chr{chr}_s80.45.pvar",
        psam = OUT_DIR + DATA_TAG + "ukb-s80.45_psam.psam",
        pheno = OUT_DIR + DATA_TAG + SIM_TAG + "phenores_Y.txt"
    output:
        out = OUT_DIR + DATA_TAG + SIM_TAG + "gwas_chr{chr}.SIM_PHENOTYPE.glm.linear"
    params:
        input_pfiles = MYHOMEDIR + "UKBiobank/genotype/ukb_pgen_s80.45/ukb_chr{chr}_s80.45",
        output_filetag = OUT_DIR + DATA_TAG + SIM_TAG + "gwas_chr{chr}"
    resources: 
        cpus=24,
        mem=64000
    shell:
        """
        /dartfs/rc/lab/S/Szhao/liyang/qtl_mapping/plink2 \
            --pfile {params.input_pfiles} \
            --psam {input.psam} \
            --pheno {input.pheno} \
            --pheno-name SIM_PHENOTYPE \
            --glm allow-no-covars \
            --threads {threads} \
            --out {params.output_filetag}
        """

rule postprocess_gwas:
    input:
        gwas_res = expand(OUT_DIR + DATA_TAG + SIM_TAG + "gwas_chr{chr}.SIM_PHENOTYPE.glm.linear", chr = chrs),
        pvarfile = expand(MYHOMEDIR + "UKBiobank/genotype/ukb_pgen_s80.45/ukb_chr{chr}_s80.45.pvar", chr = chrs),
        Rscript_process_z = R_CODE_DIR + "preprocess_z_snp.R"
    output:
        OUT_DIR + DATA_TAG + SIM_TAG + "z_stat_all.snpgwas.txt"
    resources: 
        cpus=24,
        mem=64000
    params:
        data_tag = DATA_TAG,
        sim_tag = SIM_TAG,
        out_dir = OUT_DIR
    shell:
        """
        Rscript {input.Rscript_process_z} {params.data_tag} {params.sim_tag} {params.out_dir}
        """

rule preprocess_ss:
    input:
        sumstats = OUT_DIR + DATA_TAG + SIM_TAG + "z_stat_all.snpgwas.txt"
    output:
        cleaned_sumstats = expand(OUT_DIR + '{trait}_sumstats.txt.gz', trait=TRAIT)
    params:
        col_names = COLUMNS,  # e.g. "chrom,pos,b,SE,alt,ref,id,p"
        R_script  = R_CODE_DIR + 'preprocess_ss_scads.R',
        liftover_chain = LIFTOVER
    shell:
        """
        Rscript {params.R_script} \
            {input.sumstats} \
            '{params.col_names}' \
            {output.cleaned_sumstats} \
            {params.liftover_chain}
        """


# rule run_scads:
#     input:
#         count_matrix = expand(OUT_DIR + 'count_matrix_{num_cells_k}KCx{num_peaks_k}KP_{num_topics}T.rds',
#                               num_cells_k=[NUM_CELLS_K], 
#                               num_peaks_k=[NUM_PEAKS_K], 
#                               num_topics=[NUM_TOPICS_SIM]),
#         sumstats_file = expand(OUT_DIR + '{trait}_sumstats.txt.gz', trait=TRAIT)
#     output:
#         scads_results = expand(OUT_DIR + 'scads_{n_topics}Topics_results.rds', n_topics=NUM_TOPICS_SCADS)
#     resources:
#         mem_mb=128000,  # e.g. 128 GB
#         cores=NUM_THREADS
#     params:
#         # Original arguments
#         num_topics          = NUM_TOPICS_SCADS,
#         sumstats_file_path  = OUT_DIR,
#         num_samples         = GWAS_N,
#         trait               = TRAIT,
#         output_dir          = OUT_DIR,
#         R_script            = R_CODE_DIR + 'run_scads2.R',
#         # New additional arguments
#         polyfun_path        = POLYFUN_PATH,
#         ldsc_path           = LDSC_PATH,
#         onekg_path          = ONEKG_PATH,
#         baseline_dir        = BASELINE_DIR,
#         frqfile_pref        = FRQFILE_PREF,
#         hm3_snps            = HM3_SNPS
#     shell:
#         """
#         Rscript {params.R_script} {input.count_matrix} {params.num_topics} {params.sumstats_file_path} {params.num_samples} {params.trait} {params.output_dir} {params.polyfun_path} {params.ldsc_path} {params.onekg_path} {params.baseline_dir} {params.frqfile_pref} {params.hm3_snps}
#         """

# rule calc_true_enrichment:
#     input:
#         # expand(OUT_DIR + "k{topic}_output/k{topic}_annotations.bed", topic=range(1, NUM_TOPICS_SIM+1)),
#         scads_results = expand(OUT_DIR + 'scads_{n_topics}Topics_results.rds', n_topics=NUM_TOPICS_SCADS),
#         phenores = OUT_DIR + DATA_TAG + SIM_TAG + "phenores.RDS",
#         snps = "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2/simu3_20250211/ukb-s80.45/snps.RDS" 
#     output:
#         enrichment = OUT_DIR + "enrichment_results.txt"
#     params:
#         n_topics = NUM_TOPICS_SCADS,
#         R_script = R_CODE_DIR + "calc_true_enrichment.R",
#         chain_file = "/dartfs/rc/lab/S/Szhao/liyang/liftover/hg38ToHg19.over.chain"
#     shell:
#         """
#         Rscript {params.R_script} {input.phenores} {input.snps} {OUT_DIR} {params.n_topics} {params.chain_file}
#         """

# rule calc_sim_true_enrichment:
#     input:
#         # expand(OUT_DIR + "k{topic}_output/k{topic}_annotations.bed", topic=range(1, NUM_TOPICS_SIM+1)),
#         scads_results = expand(OUT_DIR + 'scads_{n_topics}Topics_results.rds', n_topics=NUM_TOPICS_SCADS),
#         phenores = OUT_DIR + DATA_TAG + SIM_TAG + "phenores.RDS",
#         snps = "/dartfs/rc/lab/S/Szhao/liyang/SCSviaTM/analysis/Y_sim2/simu3_20250211/ukb-s80.45/snps.RDS" 
#     output:
#         enrichment = OUT_DIR + "sim_enrichment_results.txt"
#     params:
#         n_topics = NUM_TOPICS_SIM,
#         R_script = R_CODE_DIR + "calc_sim_true_enrichment.R",
#         chain_file = "/dartfs/rc/lab/S/Szhao/liyang/liftover/hg38ToHg19.over.chain"
#     shell:
#         """
#         Rscript {params.R_script} {input.phenores} {input.snps} {OUT_DIR} {params.n_topics} {params.chain_file}
#         """