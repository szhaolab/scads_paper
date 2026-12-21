##############################################################################
# run_susie.R
# Fine-mapping with SuSiE-RSS using UKBiobank LD matrices (hg19 / b37)
# and S-LDSC / PolyFun SNP-level priors.
#
# Crash-safety strategy:
#   Each locus is written to its own intermediate file in <tmpdir>/ as soon
#   as it finishes. If the job is restarted, already-completed loci are
#   skipped (resume mode). Once all loci are done, intermediates are merged
#   into the final output file.
#
# Output columns (per SNP):
#   -- from raw sumstats  : chr, pos, snp, a1, a2, beta, se, zscore, pval, n
#   -- from PolyFun prior : snpvar (PolyFun per-SNP prior variance)
#   -- from SuSiE         : susie_pip, cs, cs_id
#   -- bookkeeping        : locus, locus_id, chunk_idx, chunk_file
#
# Usage (called from Snakemake rule or command line):
#   Rscript run_susie.R \
#       <raw_sumstats>      # cleaned sumstats .txt.gz
#       <snpvar_dir>        # directory of per-chrom snpvar_ridge_constrained.gz
#       <signif_loci_file>  # BED output of get_signif_loci.R
#       <ld_dir>            # path to UKB_LDR_0.1_b37/
#       <outfile>           # final merged output .txt.gz
#       <tmpdir>            # directory for per-locus intermediate files
#       <L>                 # number of causal signals per chunk (default 5)
#       <use_prior>         # TRUE / FALSE – use PolyFun SNPVAR as prior_weights
#       <n_sample>          # GWAS sample size integer; fallback when sumstats has no n column
##############################################################################

suppressMessages(library(tidyverse))
suppressMessages(library(susieR))
suppressMessages(library(vroom))

# ---------------------------------------------------------------------------
# 1.  Find ALL UKB LD chunks overlapping a locus
# ---------------------------------------------------------------------------
find_ld_chunks <- function(ld_dir, chrom, locus_start, locus_end,
                           ld_file_prefix = "ukb_b37_0.1_chr") {

  pattern   <- paste0(ld_file_prefix, chrom, "\\.R_snp\\.[0-9]+_[0-9]+\\.RDS$")
  rds_files <- list.files(ld_dir, pattern = pattern, full.names = TRUE)

  if (length(rds_files) == 0) {
    warning(sprintf("  No LD files found for chr%s", chrom))
    return(list())
  }

  coords      <- stringr::str_match(basename(rds_files),
                                    "R_snp\\.([0-9]+)_([0-9]+)\\.RDS")
  chunk_start <- as.numeric(coords[, 2])
  chunk_end   <- as.numeric(coords[, 3])

  hits <- which(chunk_start <= locus_end & chunk_end >= locus_start)

  if (length(hits) == 0) {
    warning(sprintf("  No LD chunk overlaps locus chr%s:%d-%d",
                    chrom, locus_start, locus_end))
    return(list())
  }

  hits <- hits[order(chunk_start[hits])]

  lapply(hits, function(i) {
    list(
      rds         = rds_files[i],
      rvar        = sub("\\.RDS$", ".Rvar", rds_files[i]),
      chunk_start = chunk_start[i],
      chunk_end   = chunk_end[i]
    )
  })
}

# ---------------------------------------------------------------------------
# 2.  Run SuSiE on one (locus x chunk) pair
# ---------------------------------------------------------------------------
run_susie_one_chunk <- function(sub.sumstats, chunk, locus_id, chunk_idx,
                                L = 5, use_prior = TRUE, n_sample = NULL) {

  cat(sprintf("    Chunk %d  [%d-%d]: %s\n",
              chunk_idx, chunk$chunk_start, chunk$chunk_end,
              basename(chunk$rds)))

  # ---- Load LD data --------------------------------------------------------
  R_full <- tryCatch(readRDS(chunk$rds), error = function(e) {
    warning(sprintf("    Could not load RDS: %s", e$message)); NULL
  })
  if (is.null(R_full)) return(NULL)

  rvar <- tryCatch(
    vroom(chunk$rvar, col_types = cols(.default = "c"), show_col_types = FALSE),
    error = function(e) {
      warning(sprintf("    Could not load Rvar: %s", e$message)); NULL
    }
  )
  if (is.null(rvar)) return(NULL)

  colnames(rvar) <- tolower(colnames(rvar))
  rvar <- rvar %>% mutate(pos = as.integer(pos))

  # ---- Restrict to SNPs present in this chunk's Rvar -----------------------
  # Using Rvar membership (not filename coordinates) as the authoritative
  # boundary avoids edge cases where locus start barely overlaps a chunk.
  chunk_sumstats <- sub.sumstats %>%
    filter(pos %in% rvar$pos)

  if (nrow(chunk_sumstats) <= 1) {
    message(sprintf("    Skipping chunk %d (<=1 sumstat SNP found in Rvar).",
                    chunk_idx))
    return(NULL)
  }

  cat(sprintf("    %d sumstat SNPs found in Rvar\n", nrow(chunk_sumstats)))

  # ---- Match and align to LD matrix rows/cols ------------------------------
  chunk_sumstats <- chunk_sumstats %>%
    distinct(pos, .keep_all = TRUE) %>%
    arrange(pos)

  rvar_sub <- rvar %>%
    filter(pos %in% chunk_sumstats$pos) %>%
    distinct(pos, .keep_all = TRUE) %>%
    arrange(pos)

  idx   <- match(rvar_sub$pos, rvar$pos)
  valid <- !is.na(idx)
  if (sum(valid) <= 1) {
    message("    Too few SNPs matched to LD matrix – skipping chunk.")
    return(NULL)
  }
  chunk_sumstats <- chunk_sumstats[valid, ]
  idx            <- idx[valid]

  R_sub      <- R_full[idx, idx, drop = FALSE]
  R_sub      <- cov2cor(R_sub)
  diag(R_sub) <- 1

  zhat <- chunk_sumstats$zscore

  # ---- Sample size ---------------------------------------------------------
  n_eff <- NULL
  if ("n" %in% colnames(chunk_sumstats)) {
    n_vals <- chunk_sumstats$n[!is.na(chunk_sumstats$n) & chunk_sumstats$n > 0]
    if (length(n_vals) > 0) {
      n_eff <- as.integer(median(n_vals))
      cat(sprintf("    Using n = %d (from sumstats n column)\n", n_eff))
    }
  }
  if (is.null(n_eff) && !is.null(n_sample) && !is.na(n_sample) && n_sample > 0) {
    n_eff <- n_sample
    cat(sprintf("    Using n = %d (from n_sample argument)\n", n_eff))
  }
  if (is.null(n_eff)) {
    cat("    WARNING: n not available – susie_rss may behave poorly\n")
  }

  # ---- SuSiE-RSS -----------------------------------------------------------
  tryCatch({
    if (use_prior && "snpvar" %in% colnames(chunk_sumstats)) {
      prior_w <- chunk_sumstats$snpvar
      prior_w[is.na(prior_w) | prior_w <= 0] <- 1e-8
      prior_w <- prior_w / sum(prior_w)

      res <- susie_rss(
        z                          = zhat,
        R                          = R_sub,
        L                          = L,
        n                          = n_eff,
        prior_weights              = prior_w,
        estimate_residual_variance = TRUE,
        verbose                    = FALSE
      )
    } else {
      res <- susie_rss(
        z                          = zhat,
        R                          = R_sub,
        L                          = L,
        n                          = n_eff,
        estimate_residual_variance = TRUE,
        verbose                    = FALSE
      )
    }

    cat(sprintf("    -> susie_rss done: pip length=%d, nrow=%d, nCS=%d\n",
                length(res$pip), nrow(chunk_sumstats), length(res$sets$cs)))
    if (length(res$pip) != nrow(chunk_sumstats)) {
      warning(sprintf("    pip length mismatch (%d vs %d) – skipping chunk",
                      length(res$pip), nrow(chunk_sumstats)))
      return(NULL)
    }

    chunk_sumstats$susie_pip <- res$pip

    chunk_sumstats$cs <- NA_integer_
    if (!is.null(res$sets$cs)) {
      for (cs_i in seq_along(res$sets$cs)) {
        chunk_sumstats$cs[res$sets$cs[[cs_i]]] <- cs_i
      }
    }

    chunk_sumstats$cs_id <- ifelse(
      is.na(chunk_sumstats$cs),
      NA_character_,
      paste0(locus_id, "_chunk", chunk_idx, "_cs", chunk_sumstats$cs)
    )

    chunk_sumstats$locus_id   <- locus_id
    chunk_sumstats$chunk_idx  <- chunk_idx
    chunk_sumstats$chunk_file <- basename(chunk$rds)

    cat(sprintf("    -> %d SNPs, %d credible set(s)\n",
                nrow(chunk_sumstats), length(res$sets$cs)))

    return(chunk_sumstats)

  }, error = function(e) {
    cat(sprintf("    *** SuSiE ERROR locus %s chunk %d: %s\n",
                locus_id, chunk_idx, e$message))
    warning(sprintf("SuSiE failed for locus %s chunk %d: %s",
                    locus_id, chunk_idx, e$message))
    return(NULL)
  })
}

# ---------------------------------------------------------------------------
# 3.  Process one locus: run SuSiE on all chunks, write intermediate file
# ---------------------------------------------------------------------------
run.susie <- function(sumstats, ld_dir, locus_id, tmpdir, L = 5,
                      use_prior = TRUE, n_sample = NULL,
                      ld_file_prefix = "ukb_b37_0.1_chr") {

  # Intermediate file for this locus — if it already exists, skip (resume)
  locus_file <- file.path(tmpdir, paste0("locus_", locus_id, ".txt.gz"))
  if (file.exists(locus_file)) {
    cat(sprintf("  [SKIP] Already done: %s\n", basename(locus_file)))
    return(locus_file)
  }

  sub.sumstats <- sumstats[sumstats$locus == locus_id, ]
  cat(sprintf("\n=== Locus %s  (%d SNPs total) ===\n",
              locus_id, nrow(sub.sumstats)))

  if (nrow(sub.sumstats) <= 1) {
    message("  Skipping locus (<=1 SNP).")
    return(NULL)
  }

  chrom <- unique(sub.sumstats$chr)
  if (length(chrom) != 1) {
    warning("  Locus spans multiple chromosomes – skipping.")
    return(NULL)
  }

  chunks <- find_ld_chunks(ld_dir, chrom,
                           min(sub.sumstats$pos),
                           max(sub.sumstats$pos),
                           ld_file_prefix = ld_file_prefix)
  if (length(chunks) == 0) return(NULL)

  cat(sprintf("  Found %d overlapping LD chunk(s).\n", length(chunks)))

  chunk_results <- vector("list", length(chunks))
  for (k in seq_along(chunks)) {
    chunk_results[[k]] <- run_susie_one_chunk(
      sub.sumstats = sub.sumstats,
      chunk        = chunks[[k]],
      locus_id     = locus_id,
      chunk_idx    = k,
      L            = L,
      use_prior    = use_prior,
      n_sample     = n_sample
    )
  }

  locus_df <- bind_rows(chunk_results)

  if (is.null(locus_df) || nrow(locus_df) == 0) {
    warning(sprintf("  Locus %s: no results from any chunk.", locus_id))
    return(NULL)
  }

  # Write intermediate file immediately so this locus is safe on restart
  vroom_write(locus_df, locus_file)
  cat(sprintf("  Wrote intermediate: %s (%d rows)\n",
              basename(locus_file), nrow(locus_df)))

  return(locus_file)
}

# ---------------------------------------------------------------------------
# 4.  Main
# ---------------------------------------------------------------------------
main <- function() {

  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 9) {
    stop(paste(
      "Usage: Rscript run_susie.R",
      "<raw_sumstats>",
      "<snpvar_dir_or_file>",
      "<signif_loci_file>",
      "<ld_dir>",
      "<outfile>",
      "<tmpdir>",
      "<L>",
      "<use_prior (TRUE/FALSE)>",
      "<n_sample>",
      "[ld_file_prefix]   # optional, default: ukb_b37_0.1_chr"
    ))
  }

  raw_sumstats_file <- args[1]
  snpvar_path       <- args[2]
  signif_loci_file  <- args[3]
  ld_dir            <- args[4]
  outfile           <- args[5]
  tmpdir            <- args[6]
  L                 <- as.integer(args[7])
  use_prior         <- as.logical(args[8])
  n_sample          <- as.integer(args[9])
  ld_file_prefix    <- if (length(args) >= 10) args[10] else "ukb_b37_0.1_chr"

  cat("=== run_susie.R ===\n")
  cat(sprintf("  raw sumstats : %s\n", raw_sumstats_file))
  cat(sprintf("  snpvar path  : %s\n", snpvar_path))
  cat(sprintf("  signif loci  : %s\n", signif_loci_file))
  cat(sprintf("  LD dir       : %s\n", ld_dir))
  cat(sprintf("  outfile      : %s\n", outfile))
  cat(sprintf("  tmpdir       : %s\n", tmpdir))
  cat(sprintf("  L            : %d\n", L))
  cat(sprintf("  use_prior    : %s\n", use_prior))
  cat(sprintf("  n_sample     : %d\n", n_sample))
  cat(sprintf("  ld_file_prefix: %s\n", ld_file_prefix))

  # Create tmpdir if needed
  if (!dir.exists(tmpdir)) {
    dir.create(tmpdir, recursive = TRUE)
    cat(sprintf("  Created tmpdir: %s\n", tmpdir))
  }

  # ---- Significant loci ----------------------------------------------------
  signif_loci <- vroom(signif_loci_file, col_names = FALSE,
                       show_col_types = FALSE)
  colnames(signif_loci) <- c("chr", "start", "end", "locus")
  cat(sprintf("  Significant loci to fine-map: %d\n", nrow(signif_loci)))

  # ---- Raw sumstats --------------------------------------------------------
  cat("  Loading raw sumstats...\n")
  raw_ss <- vroom(raw_sumstats_file, show_col_types = FALSE)
  colnames(raw_ss) <- tolower(colnames(raw_ss))

  raw_ss <- raw_ss %>%
    rename(any_of(c(
      pos    = "bp",        pos    = "position",
      snp    = "rsid",      snp    = "variant_id",
      pval   = "p",         pval   = "p_value",     pval = "pvalue",
      beta   = "effect",    se     = "standard_error",
      zscore = "z",         zscore = "z_score",
      n      = "n_total",   n      = "sample_size",
      # a0/a1 convention (ref/alt) -> a1/a2 as used throughout pipeline
      a1     = "a0",        a2     = "a1"
    )))

  cat(sprintf("  Raw sumstats columns after renaming: %s\n",
              paste(colnames(raw_ss), collapse = ", ")))

  # zscore is required – derive from beta/se if still absent after renaming
  if (!"zscore" %in% colnames(raw_ss)) {
    if (all(c("beta", "se") %in% colnames(raw_ss))) {
      cat("  'zscore' column not found – computing from beta / se\n")
      raw_ss <- raw_ss %>% mutate(zscore = beta / se)
    } else {
      stop("Cannot find or derive 'zscore': need a zscore/z/z_score column or both beta and se.")
    }
  }

  ss_cols <- intersect(
    c("snp", "chr", "pos", "a1", "a2", "beta", "se", "zscore", "pval", "n"),
    colnames(raw_ss)
  )
  raw_ss <- raw_ss %>% select(all_of(ss_cols))

  # ---- PolyFun priors ------------------------------------------------------
  cat("  Loading PolyFun priors...\n")
  if (dir.exists(snpvar_path)) {
    flist <- list.files(snpvar_path,
                        pattern    = "snpvar_ridge_constrained\\.gz$",
                        full.names = TRUE)
    cat(sprintf("  Loading %d per-chromosome snpvar files...\n", length(flist)))
    prior_df <- map_dfr(flist, vroom, show_col_types = FALSE)
  } else {
    prior_df <- vroom(snpvar_path, show_col_types = FALSE)
  }

  colnames(prior_df) <- tolower(colnames(prior_df))
  prior_df <- prior_df %>%
    rename(any_of(c(pos = "bp"))) %>%
    select(any_of(c("snp", "chr", "pos", "a1", "a2", "snpvar")))

  # ---- Join sumstats + prior -----------------------------------------------
  cat("  Joining raw sumstats with PolyFun priors...\n")

  raw_ss   <- raw_ss   %>% mutate(chr = as.character(chr), pos = as.integer(pos))
  prior_df <- prior_df %>% mutate(chr = as.character(chr), pos = as.integer(pos))

  sumstats <- raw_ss %>%
    inner_join(prior_df %>% select(chr, pos, snpvar), by = c("chr", "pos"))

  cat(sprintf("  %d SNPs after join (raw: %d, prior: %d)\n",
              nrow(sumstats), nrow(raw_ss), nrow(prior_df)))

  # ---- Assign locus labels -------------------------------------------------
  assign_locus <- function(df, loci_bed) {
    df <- df %>% mutate(locus = NA_character_)
    for (i in seq_len(nrow(loci_bed))) {
      hits <- which(
        df$chr == as.character(loci_bed$chr[i]) &
        df$pos >= loci_bed$start[i] &
        df$pos <= loci_bed$end[i]
      )
      df$locus[hits] <- as.character(loci_bed$locus[i])
    }
    df
  }

  cat("  Assigning locus labels to SNPs...\n")
  sumstats <- assign_locus(sumstats, signif_loci) %>% filter(!is.na(locus))
  cat(sprintf("  %d SNPs fall within significant loci.\n", nrow(sumstats)))

  # ---- Loop over loci, writing one file per locus --------------------------
  locus_ids    <- unique(signif_loci$locus)
  locus_files  <- vector("character", length(locus_ids))

  for (i in seq_along(locus_ids)) {
    cat(sprintf("\nProcessing locus %d / %d : %s\n",
                i, length(locus_ids), locus_ids[i]))
    result <- run.susie(
      sumstats       = sumstats,
      ld_dir         = ld_dir,
      locus_id       = locus_ids[i],
      tmpdir         = tmpdir,
      L              = L,
      use_prior      = use_prior,
      n_sample       = n_sample,
      ld_file_prefix = ld_file_prefix
    )
    locus_files[i] <- if (is.null(result)) NA_character_ else result
  }

  # ---- Merge all intermediate files into final output ----------------------
  completed <- locus_files[!is.na(locus_files) & nzchar(locus_files) &
                             file.exists(locus_files)]
  n_success <- length(completed)
  n_total   <- length(locus_ids)

  cat(sprintf("\n=== Merging %d / %d completed loci ===\n", n_success, n_total))

  if (n_success == 0) {
    stop("No SuSiE results produced for any locus – check inputs.")
  }

  if (n_success < n_total) {
    warning(sprintf(
      "%d / %d loci produced no output (skipped or failed) – see warnings above.",
      n_total - n_success, n_total
    ))
  }

  # Stream-merge: read and write one locus at a time to avoid loading
  # everything into memory simultaneously
  out_con <- gzfile(outfile, "wb")

  front_cols <- c("locus_id", "locus", "chunk_idx", "chunk_file",
                  "chr", "pos", "snp", "a1", "a2",
                  "beta", "se", "zscore", "pval", "n",
                  "snpvar", "susie_pip", "cs", "cs_id")

  header_written <- FALSE
  total_rows     <- 0L

  for (f in completed) {
    df <- vroom(f, show_col_types = FALSE)

    # Reorder columns consistently
    extra_cols <- setdiff(colnames(df), front_cols)
    df <- df %>% select(any_of(front_cols), any_of(extra_cols))

    if (!header_written) {
      writeLines(paste(colnames(df), collapse = "\t"), out_con)
      header_written <- TRUE
    }

    write.table(df, out_con, sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = FALSE)
    total_rows <- total_rows + nrow(df)
  }

  close(out_con)

  cat(sprintf("Wrote %d rows x %d columns to %s\n",
              total_rows, length(front_cols), outfile))
  cat(sprintf("Loci with results: %d / %d\n", n_success, n_total))
  cat("Done.\n")
}

main()