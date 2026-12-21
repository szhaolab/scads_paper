
# Prepare genotype files ####
prep_data <- function(X_root_dir, X_dir, dataoutputdir) {

  pgenfs_dir <- paste0(dataoutputdir, "ukb-s80.45_pgenfs.txt")
  # if (!file.exists(pgenfs_dir)) {
  X <- read.table(X_dir, header = FALSE)
  for (k in 1:nrow(X)) {
    X$V1[k] <- gsub("/home/simingz/causalTWAS/ukbiobank/", X_root_dir , X$V1[k]) 
  }

  # if (!file.exists(pgenfs_dir)) {
  #   print(!file.exists(pgenfs_dir))
  #   print(pgenfs_dir)
  #   writeLines(X$V1, pgenfs_dir)
  #   print("Write pgenfs file.")
  # }
  writeLines(X$V1, pgenfs_dir)
  
  pgenfs <- read.table(pgenfs_dir) # genotype files: store the genotype information for each variant
  pgenfs <- pgenfs$V1
  pvarfs <- sapply(pgenfs, prep_pvar, outputdir = dataoutputdir)
  if (!file.exists(paste0(dataoutputdir, "ukb-s80.45_pvarfs.txt"))) {
    print(paste0(dataoutputdir, "ukb-s80.45_pvarfs.txt"))
    writeLines(pvarfs, paste0(dataoutputdir, "ukb-s80.45_pvarfs.txt"))
    print("Write pvarfs file.")
  }
  # writeLines(pvarfs, paste0(dataoutputdir, "ukb-s80.45_pvarfs.txt"))
  M.b <- sapply(pvarfs, function(x) nrow(read_pvar(x))) # Number of variants in each chromosome
  M.b <- as.numeric(M.b)
  M.total <- sum(M.b) # 6228664 variants in total (all chromosomes)
  # M <- sum(M.b)

  snps <- c()
  for (k in 1:length(pvarfs)) {
    if(is.null(nrow(snps))) {
      snps <- read_pvar(pvarfs[k])
    } else {
      snps <- rbind(snps, read_pvar(pvarfs[k]))
    }
  } # Number of variants in each chromosome
  #
  # saveRDS(snps, paste0(dataoutputdir, "snps.RDS"))

  return(list(M.b = M.b, M.total = M.total, pvarfs = pvarfs, pgenfs = pgenfs, snps = snps))

  # return(list(M.b = M.b, M.total = M.total, pvarfs = pvarfs, pgenfs = pgenfs))
}


# prepare parameters ####
prep_para <- function(annt_liver_dir, pi_k, h2, sig2_e, M.total, outputdir, snps) {
  # annotation
  # annt_liver <- fread(annt_liver_dir) # one causal annot
  annt_liver <- readRDS(annt_liver_dir) # multiple causal annot
  matched_annt <- expand_annotation(annt_liver, snps)
  # m_k <- matched_annt[[1]] # 67210 A vector stores the number of SNPs in each annotation, with a length of k
  # snps_idx_annt <- matched_annt[[2]]
  snps_id_annt <- matched_annt[[2]] # change to id
  annot_num <- length(matched_annt[[1]])

  if ((1+annot_num) < length(pi_k)) { # add the null annotation
    print(paste0("annot_num: 1 + ", annot_num, "; pi_k length: ", length(pi_k)))
    stop("Less annotation number in annotation file than the provided pi") # TODO: Rescale pi if provided more pi than the number of annotation in annot file
  }

  # Get h2_k & sigma2 _k
  if (annot_num >= 1) {
    h2_props <- M.total/matched_annt[[1]] * pi_k[1]/pi_k[-1]
    h2_k <- h2/(1+sum(1/h2_props)) # The first number in h2_k (null annotation)
    h2_k <- c(h2_k, h2_k/h2_props)
    # sigma2 _k assumed to be the same for both annotations
    sig2bk <- as.numeric(h2_k[1]*sig2_e/((1-sum(h2_k))*M.total*pi_k[1]))
    sig2b <- rep(sig2bk, 1 + annot_num)
  }
  sim_grid <- c(pi_k, h2, h2_k, sig2bk, sig2_e)
  pik_name <- unlist(lapply(0:annot_num, function(k) {paste0("pi_", k)}))
  h2k_name <- unlist(lapply(0:annot_num, function(k) {paste0("h2_", k)}))
  names(sim_grid) <- c(pik_name, "h2", h2k_name, "sig2bk", "sig2e")
  print(sim_grid)
  # saveRDS(sim_grid, paste0(outputdir, "sim_grid.RDS"))
  write.table(sim_grid, file = paste0(outputdir, "sim_grid.txt"))
  return(list(h2_k = h2_k, sig2b = sig2b, annot_num = annot_num,
              snps_id_annt = snps_id_annt)) # change to id
              # snps_idx_annt = snps_idx_annt))#, m_k = m_k)
}

# prepare parameters ####
prep_para_given_sigmak <- function(annt_liver_dir, pi_k, sig2bk, sig2_e, M.total, outputdir, snps) {
  # annotation
  # annt_liver <- fread(annt_liver_dir)
  annt_liver <- readRDS(annt_liver_dir)
  matched_annt <- expand_annotation(annt_liver, snps)
  m_k <- matched_annt[[1]] # 67210 A vector stores the number of SNPs in each annotation, with a length of k
  # snps_idx_annt <- matched_annt[[2]]
  snps_id_annt <- matched_annt[[2]] # change to id
  annot_num <- length(matched_annt[[1]])

  if ((1+annot_num) < length(pi_k) | (1+annot_num) < length(sig2bk)) { # add the null annotation
    print(paste0("annot_num: 1 + ", annot_num, "; pi_k length: ", length(pi_k)))
    print(paste0("annot_num: 1 + ", annot_num, "; sigma_k length: ", length(sig2bk)))
    stop("Less annotation number in annotation file than the provided pi / sigma") # TODO: Rescale pi if provided more pi than the number of annotation in annot file
  }

  # Get h2_k & sigma2 _k
  h2_k <- rep(0, annot_num + 1)
  h2_k[1] <- sig2bk[1]*sig2_e*pi_k[1]*M.total/(1+sig2bk[1]*sig2_e*pi_k[1]*M.total)
  if (annot_num >= 1) {
    h2_k[2:(annot_num+1)] <- sig2bk[-1]*sig2_e*pi_k[-1]*m_k/(1+sum(sig2bk[-1]*sig2_e*pi_k[-1]*m_k))
  }
  h2 <- sum(h2_k)
  sim_grid <- c(pi_k, h2, h2_k, sig2bk, sig2_e)
  pik_name <- unlist(lapply(0:annot_num, function(k) {paste0("pi_", k)}))
  h2k_name <- unlist(lapply(0:annot_num, function(k) {paste0("h2_", k)}))
  names(sim_grid) <- c(pik_name, "h2", h2k_name, "sig2bk", "sig2e")
  print(sim_grid)
  saveRDS(sim_grid, paste0(outputdir, "sim_grid.RDS"))
  return(list(h2_k = h2_k, sig2b = sig2b, annot_num = annot_num,
              snps_id_annt = snps_id_annt)) # change to id
  # snps_idx_annt = snps_idx_annt))#, m_k = m_k)
}

# Simulate Y ####
get_Y <- function(snps, pgenfs, pvarfs, annot_num, snps_id_annt, # snps_idx_annt, # change to id
                  pi_k, sig2b, M.b,
                  outputdir, seed = 10) {

  Annt_num <- annot_num + 1 # annotation in annot file + null annotation

  phenores <- list("batch" = list())
  N <- NA # initialize the total number of samples in the dataset; the number of samples should be the same for all chromosomes, if there is no missing values

  # snp_annt_bychr <- list()
  for (chr in 1:length(pgenfs)) { # chr represents the order of chromosome included in pgen files

    # browser()
    var.snp <- numeric(Annt_num) # initialize the variance of SNP with length equal to Annt_num
    # idx.SNP.count <- numeric(Annt_num) # store the number of non-zero beta_0/SNP for each annotation
    id.SNP.count <- numeric(Annt_num) # initialize the number of SNP in each annotation with length equal to Annt_num
    # idx.cSNP.list <- list() # a list that stores the index of the causal variants
    id.cSNP.list <- list() # a list that stores the index of the causal variants

    # for each chromosome, expand the annotation file within this chromosome (i.e. match annotation with the SNPs in this chromosome)
    # cur_matched_annt <- expand_annotation(annt_liver, snps[snps$CHROM == chr_lst[chr]])

    # get the index of snps in the current chromosome
    # cur_chr_idx <- which(snps$chrom == chr)
    cur_chr_id <- snps$id[snps$chrom == chr] # change to id; introduce a smaller scope

    # prepare pgen file for this chromosome
    pgen <- prep_pgen(pgenf = pgenfs[chr], pvarfs[chr])

    if (is.na(N)) { # only need to write N once since assuming the number of samples are the same for all chromosomes if there is no missing values
      N <- pgenlibr::GetRawSampleCt(pgen)
    }

    # For each annotation, simulate Y
    for (k in 1:Annt_num) { # **** A LOT OF REPEATED WORK!!! **** < read pgen files many times
      set.seed((seed + k)*chr)

      # Obtain the number of SNPs fall in the current annotation for this chromosome
      if (k > 1) {
        SNPs_w_annt <- snps_id_annt[[k - 1]] # record the SNP id with annotation k
        cur_SNPs_w_annt <- intersect(cur_chr_id, SNPs_w_annt) # record the SNP id in the current chromorsome with annotation k
        id.SNP.count[k] <- length(cur_SNPs_w_annt) # get the number of SNPs with annotation k in the current chromosome
      } else {
        id.SNP.count[k] <- length(cur_chr_id)
        cur_SNPs_w_annt <- cur_chr_id
      }

      # if (k > 1) { # Assuming annotation 1 has null annotation
      #   SNPs_w_annt <- snps_idx_annt[[k - 1]]
      #   cur_SNPs_w_annt <- intersect(cur_chr_idx, SNPs_w_annt)
      #   idx.SNP.count[k] <- length(cur_SNPs_w_annt)
      # } else { # for null annotation
      #   # idx.SNP.count[k] <- M.b[chr] # total number of SNPs in a chr
      #   idx.SNP.count[k] <- length(cur_chr_idx)
      # }

      set.seed((seed + k)*chr)
      nonzero_beta <- rbinom(id.SNP.count[k], 1, pi_k[k]) == 1#rescale_pi_k[k]) == 1 # simulate (using bernoulli) non-zero beta_0 for each SNP
      cur_cSNP_k_id <- cur_SNPs_w_annt[nonzero_beta]
      # # browser()
      # idx.cSNP_temp <- which(nonzero_beta) # get index of SNPs with non-zero beta_0 from original SNP file
      # if (k > 1) {
      #   idx.cSNP <- which(cur_chr_idx %in% cur_SNPs_w_annt[idx.cSNP_temp]) # get index of SNPs with non-zero beta_0 from those with annotation; This is the index within each chromosome (global index)
      # } else {
      #   idx.cSNP <- idx.cSNP_temp
      # }
      # print(head(idx.cSNP))

      print(head(cur_cSNP_k_id))

      # if (is.null(idx.cSNP)) { next } # ignore annotation with no causal SNP in it
      if (length(cur_cSNP_k_id)<1) {
        id.cSNP.list <- append(id.cSNP.list, list(vector("character")))
        next
      } # ignore annotation with no causal SNP in it
      idx.cSNP <- match(cur_cSNP_k_id, cur_chr_id) # change to id; get the local index of the causal SNPs in the current chromosome
      X.s <- read_pgen(pgen, variantidx = idx.cSNP) # genotype for this specific annotation
      X.s <- scaleRcpp(X.s) # always scale genotype; X.s: genotype of 8(value of idx.cSNP) SNPs for each individual; row = number of individual; column = number of effective SNPs with this annotation

      # **** Ignore normal mixture
      beta_k <- rnorm(length(cur_cSNP_k_id), mean = 0, sd = sqrt(sig2b[k]))# rescale_sig2b[k]))
      var.snp[k] <- var(X.s %*% beta_k)

      if (k == 1) { # initialize in the first iteration; which is the null annotation
        Y.s <- X.s %*% beta_k
        beta.all <- beta_k
      } else {
        Y.s <- Y.s + X.s %*% beta_k
        beta.all <- c(beta.all, beta_k)
      }

      # idx.cSNP.list <- append(idx.cSNP.list, list(idx.cSNP))
      id.cSNP.list <- append(id.cSNP.list, list(cur_cSNP_k_id)) # change to id
    }

    phenores[["batch"]][[chr]] <- tibble::lst(Y.s, beta.all,
                                              id.cSNP.list,
                                              # idx.cSNP.list,
                                              id.SNP.count,
                                              # idx.SNP.count,
                                              M = M.b[chr],
                                              N, var.snp)
    loginfo(paste0("Chr", chr))
  }

  Y.matrix <- do.call(cbind, lapply(phenores[["batch"]], '[[', "Y.s")) # combine Y in all chromosomes
  Y.rowsum <- rowSums(Y.matrix) + rnorm(nrow(Y.matrix))#, sd = sqrt(sig2_e))
  phenores$Y <- matrix(Y.rowsum, ncol = 1)

  var.y <- var(Y.rowsum)
  phenores$param$pve.snp.sim <- sum(unlist(lapply(phenores[["batch"]], '[[', "var.snp")))/var.y

  saveRDS(phenores, paste0(outputdir, "phenores.RDS"))
  return(phenores)
}

