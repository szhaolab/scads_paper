############################################################
# Helper functions for simulate_Y.R
############################################################

# Prepare genotype files
prep_data <- function(X_root_dir, X_dir, dataoutputdir) {
  pgenfs_dir <- paste0(dataoutputdir, "ukb-s80.45_pgenfs.txt")

  X <- read.table(X_dir, header = FALSE)
  for (k in seq_len(nrow(X))) {
    X$V1[k] <- gsub("/home/simingz/causalTWAS/ukbiobank/", X_root_dir, X$V1[k])
  }
  writeLines(X$V1, pgenfs_dir)

  pgenfs <- read.table(pgenfs_dir)$V1
  pvarfs <- sapply(pgenfs, prep_pvar, outputdir = dataoutputdir)

  pvarfs_file <- paste0(dataoutputdir, "ukb-s80.45_pvarfs.txt")
  if (!file.exists(pvarfs_file)) {
    writeLines(pvarfs, pvarfs_file)
  }

  M.b <- as.numeric(sapply(pvarfs, function(x) nrow(read_pvar(x))))
  M.total <- sum(M.b)

  snps <- do.call(rbind, lapply(pvarfs, read_pvar))

  list(M.b = M.b, M.total = M.total, pvarfs = pvarfs, pgenfs = pgenfs, snps = snps)
}

# Prepare simulation parameters from annotation file
prep_para <- function(annt_liver_dir, pi_k, h2, sig2_e, M.total, outputdir, snps) {
  annt_liver <- data.table::fread(annt_liver_dir)
  matched_annt <- expand_annotation(annt_liver, snps)
  snps_id_annt <- matched_annt[[2]]
  annot_num <- length(matched_annt[[1]])

  if ((1 + annot_num) < length(pi_k)) {
    stop("Fewer annotations in file than provided pi values.")
  }

  if (annot_num >= 1) {
    h2_props <- M.total / matched_annt[[1]] * pi_k[1] / pi_k[-1]
    h2_k <- h2 / (1 + sum(1 / h2_props))
    h2_k <- c(h2_k, h2_k / h2_props)
    sig2bk <- as.numeric(h2_k[1] * sig2_e / ((1 - sum(h2_k)) * M.total * pi_k[1]))
    sig2b <- rep(sig2bk, 1 + annot_num)
  }

  sim_grid <- c(pi_k, h2, h2_k, sig2bk, sig2_e)
  pik_name <- paste0("pi_", 0:annot_num)
  h2k_name <- paste0("h2_", 0:annot_num)
  names(sim_grid) <- c(pik_name, "h2", h2k_name, "sig2bk", "sig2e")
  write.table(sim_grid, file = paste0(outputdir, "sim_grid.txt"))

  list(h2_k = h2_k, sig2b = sig2b, annot_num = annot_num, snps_id_annt = snps_id_annt)
}

# Simulate phenotype Y across chromosomes
get_Y <- function(snps, pgenfs, pvarfs, annot_num, snps_id_annt,
                  pi_k, sig2b, M.b, outputdir, seed = 10) {
  Annt_num <- annot_num + 1
  phenores <- list(batch = list())
  N <- NA

  for (chr in seq_along(pgenfs)) {
    var.snp <- numeric(Annt_num)
    id.SNP.count <- numeric(Annt_num)
    id.cSNP.list <- list()

    cur_chr_id <- snps$id[snps$chrom == chr]
    pgen <- prep_pgen(pgenf = pgenfs[chr], pvarfs[chr])

    if (is.na(N)) N <- pgenlibr::GetRawSampleCt(pgen)

    for (k in seq_len(Annt_num)) {
      set.seed((seed + k) * chr)

      if (k > 1) {
        SNPs_w_annt <- snps_id_annt[[k - 1]]
        cur_SNPs_w_annt <- intersect(cur_chr_id, SNPs_w_annt)
        id.SNP.count[k] <- length(cur_SNPs_w_annt)
      } else {
        id.SNP.count[k] <- length(cur_chr_id)
        cur_SNPs_w_annt <- cur_chr_id
      }

      set.seed((seed + k) * chr)
      nonzero_beta <- rbinom(id.SNP.count[k], 1, pi_k[k]) == 1
      cur_cSNP_k_id <- cur_SNPs_w_annt[nonzero_beta]

      if (length(cur_cSNP_k_id) < 1) {
        id.cSNP.list <- append(id.cSNP.list, list(character(0)))
        next
      }

      idx.cSNP <- match(cur_cSNP_k_id, cur_chr_id)
      X.s <- read_pgen(pgen, variantidx = idx.cSNP)
      X.s <- scale(X.s)

      beta_k <- rnorm(length(cur_cSNP_k_id), mean = 0, sd = sqrt(sig2b[k]))
      var.snp[k] <- var(X.s %*% beta_k)

      if (k == 1) {
        Y.s <- X.s %*% beta_k
        beta.all <- beta_k
      } else {
        Y.s <- Y.s + X.s %*% beta_k
        beta.all <- c(beta.all, beta_k)
      }

      id.cSNP.list <- append(id.cSNP.list, list(cur_cSNP_k_id))
    }

    phenores$batch[[chr]] <- tibble::lst(
      Y.s, beta.all, id.cSNP.list, id.SNP.count,
      M = M.b[chr], N, var.snp
    )
    logging::loginfo(paste0("Chr", chr))
  }

  Y.matrix <- do.call(cbind, lapply(phenores$batch, "[[", "Y.s"))
  Y.rowsum <- rowSums(Y.matrix) + rnorm(nrow(Y.matrix))
  phenores$Y <- matrix(Y.rowsum, ncol = 1)

  var.y <- var(Y.rowsum)
  phenores$param$pve.snp.sim <- sum(unlist(lapply(phenores$batch, "[[", "var.snp"))) / var.y

  saveRDS(phenores, paste0(outputdir, "phenores.RDS"))
  phenores
}
