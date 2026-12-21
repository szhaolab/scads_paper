#!/usr/bin/env Rscript
# Organoid CRISPRi Perturb-seq (panels d-f), part 2: guide-to-gene tests with sceptre (high MOI). Responses: all genes
# (RNA counts); guides: the gRNA assay of the Seurat object (organoid_seurat.R). Each candidate element is targeted by two
# guides (candidate_5 = the element containing rs7553638); positive-control guides target KRT8, CD46, HSPA8,
# PPIA, RPL22, B2M and APC; four non-targeting guides. Left-sided test (repression), with the cluster as an extra
# covariate; mixture-model guide assignment; cell QC with mitochondrial fraction < 7.5%; then the calibration check
# (negative control pairs), the power check (positive control pairs) and the discovery analysis (every candidate element
# against every gene). The control cells are sceptre's default for high MOI, the cells without a guide to the element.
#
# Usage:  Rscript organoid_sceptre.R <seurat_rds> <out.rds>
# Run with R 4.3.2, Seurat 4.3.0.1 and sceptre 0.10.3 (16 cores; about 10 hours).
suppressPackageStartupMessages({ library(Seurat); library(sceptre); library(BiocParallel) })
register(MulticoreParam(workers = 16))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript organoid_sceptre.R <seurat_rds> <out.rds>")
comb <- readRDS(args[1])

response_matrix <- GetAssayData(comb, assay = "RNA")
grna_matrix     <- GetAssayData(comb, assay = "gRNA")
# guide targets in the row order of the guide library: 12 positive-control guides, 2 guides for each of 10 candidate
# elements, 4 non-targeting guides
grna_target <- c("KRT8", "KRT8", "CD46", "CD46", "HSPA8", "HSPA8", "PPIA", "PPIA", "RPL22", "B2M", "APC", "APC",
                 rep(paste0("candidate_", 1:10), each = 2), rep("non-targeting", 4))
grna_target_data_frame <- data.frame(grna_id = rownames(grna_matrix), grna_target = grna_target)

so <- import_data(response_matrix = response_matrix, grna_matrix = grna_matrix,
                  grna_target_data_frame = grna_target_data_frame, moi = "high",
                  extra_covariates = data.frame(seurat_cluster = comb@meta.data$seurat_clusters))

positive_control_pairs <- data.frame(grna_target = c("KRT8", "CD46", "HSPA8", "PPIA", "B2M", "APC"),
                                     response_id = c("KRT8", "CD46", "HSPA8", "PPIA", "B2M", "APC"))
discovery_pairs <- expand.grid(grna_target = paste0("candidate_", 1:10),
                               response_id = rownames(so@response_matrix[[1]]), stringsAsFactors = FALSE)
so <- set_analysis_parameters(so, discovery_pairs = discovery_pairs, positive_control_pairs = positive_control_pairs,
                              side = "left",
                              formula_object = ~ log(response_n_nonzero) + log(response_n_umis) + log(grna_n_nonzero) +
                                log(grna_n_umis) + response_p_mito + seurat_cluster)
so <- assign_grnas(so, parallel = TRUE, method = "mixture")
so <- run_qc(so, p_mito_threshold = 0.075)
so <- run_calibration_check(so, parallel = TRUE)
so <- run_power_check(so, parallel = TRUE)
so <- run_discovery_analysis(so, parallel = TRUE)
saveRDS(so, args[2])
