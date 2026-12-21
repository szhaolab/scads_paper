#!/usr/bin/env Rscript
# 01_run_scads_ibd.R
#
# The SCADS run that provides the topic model and topic annotations shared by all eight Figure 4 traits (it is also the
# IBD analysis of Figure 5). scads() on the hematopoiesis count matrix (33,819 cells x 452,004 peaks, hg19; peaks with
# no reads removed) and the IBD GWAS:
#   1. topic model with fastTopics, K = 25
#   2. differential accessibility of each topic against the GC-content baseline (MCMC, 1,000 draws) and one
#      annotation (open-region set) per topic
#   3. LD scores of each topic annotation and S-LDSC for IBD (baseline-LD v2.2, 1000 Genomes EUR)
#   4. cell scores (Figure 4 recomputes this step for every trait with 03_score_cells.R)
# Outputs in OUTDIR: run_fastTopics_res.rds (topic model: Lmat, cells x topics; Pmat, peaks x topics),
# k<k>_output/ (topic annotation, LD scores, S-LDSC results; one folder per topic) and scads_25Topics_results.rds.
#
# Paths are set through environment variables:
#   COUNTS   count matrix (peaks x cells, dgCMatrix, peak names chr:start-end, hg19), from the SummarizedExperiment
#            scATAC-Healthy-Hematopoiesis-191120.rds (assay 1)
#   SUMSTATS folder with IBD_sumstats.txt.gz, the IBD summary statistics (GCST004131, hg19) in the input format of
#            PolyFun's munge_polyfun_sumstats.py
#   OUTDIR   output folder
#   POLYFUN, LDSC  code folders of PolyFun and ldsc
#   LDSC_REF folder with the 1000 Genomes reference files: 1000G_EUR_Phase3_plink/, 1000G_Phase3_baselineLD_v2.2_ldscores/,
#            1000G_Phase3_frq/, 1000G_Phase3_weights_hm3_no_MHC/ and hm3_no_MHC.list.txt
# Run time on 16 cores (Methods, Computational cost): topic model 15-25 h, GC baseline and differential accessibility
# up to 3 h, S-LDSC 2-3 h per topic; peak memory 160-195 GB.
suppressPackageStartupMessages({ library(Matrix); library(scads) })
env <- function(x) { v <- Sys.getenv(x); if (!nzchar(v)) stop("set ", x); v }
ref <- env("LDSC_REF")

RcppParallel::setThreadOptions(numThreads = 16)
RhpcBLASctl::blas_set_num_threads(16)

count_matrix <- readRDS(env("COUNTS"))
res <- scads(count_matrix,
             nTopics          = 25,
             n_s              = 1000,              # MCMC draws for the differential accessibility test
             n_c              = 16,
             baseline_method  = "gc",              # GC-content-dependent background
             sumstats_dir     = env("SUMSTATS"),
             gwas_nsamps      = 764667,            # N passed to munge_polyfun_sumstats.py
             gwas_trait       = "IBD",
             outdir           = env("OUTDIR"),
             polyfun_code_dir = env("POLYFUN"),
             ldsc_code_dir    = env("LDSC"),
             onekg_path       = file.path(ref, "1000G_EUR_Phase3_plink", "1000G.EUR.QC."),
             baseline_dir     = file.path(ref, "1000G_Phase3_baselineLD_v2.2_ldscores", "baselineLD."),
             frqfile_pref     = file.path(ref, "1000G_Phase3_frq", "1000G.EUR.QC."),
             hm3_snps         = file.path(ref, "hm3_no_MHC.list.txt"),
             weights_pref     = file.path(ref, "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC."))
saveRDS(res, file.path(env("OUTDIR"), "scads_25Topics_results.rds"))
