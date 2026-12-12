# ==============================================================================
# 00_config_and_helpers.R
# Central configuration and statistical helper functions for FinnGen R13
# Dual-Outcome Validation, Cross-Cohort Difference Replication, FADS1 Subsite
# Analysis, and Regional Colocalization
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(TwoSampleMR)
})

# ------------------------------------------------------------------------------
# 1. USER PATH CONFIGURATION (ONLY EDIT THIS SECTION BEFORE RUNNING)
# ------------------------------------------------------------------------------
CFG <- list(
  # Directory containing the 10 downloaded finngen_R13_*.gz files
  finngen_dir  = "R13",

  # Exposure file (5e-6 filtered + LD-clumped CLSA 1,400 exposures)
  exposure_xlsx = "1400dxwexposureF.xlsx",

  # Metabolite ID -> Full CLSA name mapping file
  id_map_xlsx   = "1400_id.xlsx",

  # Existing Supplementary Tables workbook (for MVP + GCST90255675 comparison)
  supp_v3_xlsx  = "Supplementary_Tables.xlsx",

  # Optional: local chr11 NYGC GRCh38 LD RDS (leave "" if skipping coloc.susie)
  nygc_ld_rds   = "",

  # Optional: local CLSA lipid / GTEx eQTL Chr 11 regional summary files (leave "" to skip)
  # If provided, Step 04 will also run FinnGen R13 lipid/eQTL coloc.abf + coloc.susie
  coloc_trait_dir = "",

  # Output directories
  cache_dir    = "finngen_R13_cache",
  out_dir      = "finngen_R13_results",

  # Chr 11 FADS leave-region-out window (GRCh38, bp)
  fads_chr     = 11L,
  fads_start   = 60500000L,
  fads_end     = 62800000L,

  # Chr 11 colocalization window (±500 kb around rs1535, GRCh38)
  coloc_start  = 61330500L,
  coloc_end    = 62330500L,

  # Run MR-PRESSO on MVP 96 discovery / top FinnGen traits if MRPRESSO is installed
  run_mrpresso = TRUE,
  mrpresso_nb  = 1000L,

  # Approximate population prevalences for binary Steiger R2 calculation
  prev_crc     = 0.04,
  prev_benign  = 0.15
)

dir.create(CFG$cache_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(CFG$out_dir,   showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. FINNGEN R13 ENDPOINT METADATA (EXACT COUNTS FROM finngen_R13_manifest.tsv)
# ------------------------------------------------------------------------------
FG_ENDPOINTS <- data.table(
  code = c(
    "C3_COLORECTAL",
    "C3_COLORECTAL_ADENO",
    "C3_COLON_WIDE",
    "C3_RECTUM_WIDE",
    "CD2_BENIGN_COLORECANI",
    "CD2_BENIGN_COLON",
    "CD2_BENIGN_ASCENDING_COLON",
    "CD2_BENIGN_TRANSVERSE_COLON",
    "CD2_BENIGN_DESCENDING_COLON",
    "CD2_BENIGN_SIGMOID_COLON"
  ),
  file = c(
    "finngen_R13_C3_COLORECTAL.gz",
    "finngen_R13_C3_COLORECTAL_ADENO.gz",
    "finngen_R13_C3_COLON_WIDE.gz",
    "finngen_R13_C3_RECTUM_WIDE.gz",
    "finngen_R13_CD2_BENIGN_COLORECANI.gz",
    "finngen_R13_CD2_BENIGN_COLON.gz",
    "finngen_R13_CD2_BENIGN_ASCENDING_COLON.gz",
    "finngen_R13_CD2_BENIGN_TRANSVERSE_COLON.gz",
    "finngen_R13_CD2_BENIGN_DESCENDING_COLON.gz",
    "finngen_R13_CD2_BENIGN_SIGMOID_COLON.gz"
  ),
  ncase = c(
    10545L, 8624L, 8259L, 5118L,
    32220L, 26439L, 5489L, 4089L, 2597L, 7922L
  ),
  ncontrol = c(
    372159L, 372159L, 372159L, 372159L,
    467966L, 473747L, 494697L, 496097L, 497589L, 492264L
  ),
  prev = c(
    0.04, 0.035, 0.03, 0.015,
    0.15, 0.12, 0.04, 0.03, 0.02, 0.05
  )
)
FG_ENDPOINTS[, n_total := ncase + ncontrol]
FG_ENDPOINTS[, n_eff   := round(4 / (1 / ncase + 1 / ncontrol))]

# Sentinel lookup SNPs (Chr 11 FADS1 & Chr 5 SLC36A2/3)
SENTINEL_SNPS <- c("rs1535", "rs174546", "rs174547", "rs146767775", "rs77010315")

# Key ratio numerator / denominator definitions (verified from 1400_id.xlsx)
RATIO_DECOMP_MAP <- data.table(
  ratio_id    = c("GCST90200979", "GCST90200740", "GCST90200899", "GCST90200825"),
  ratio_label = c(
    "Arachidonate / linoleate ratio",
    "Arachidonate / oleate-vaccenate ratio",
    "Citrulline / ornithine ratio",
    "Phosphate / sulfate ratio"
  ),
  num_id      = c("GCST90200358", "GCST90200358", "GCST90200403", "GCST90200393"),
  num_label   = c("Arachidonate (20:4n6)", "Arachidonate (20:4n6)", "Citrulline", "Phosphate"),
  den_id      = c("GCST90200354", "GCST90200042", "GCST90200404", "GCST90199896"),
  den_label   = c("Linoleate (18:2n6)", "Oleate/vaccenate (18:1)", "Ornithine", "Sulfate")
)

# ------------------------------------------------------------------------------
# 3. FAST FINNGEN R13 READER (HANDLES MULTI-RSID COMMA SPLITTING CLEANLY)
# ------------------------------------------------------------------------------
read_finngen_iv_and_chr11 <- function(gz_path, target_snps, extract_chr11 = FALSE,
                                      coloc_start = 61330500L, coloc_end = 62330500L) {
  if (!file.exists(gz_path)) stop("Missing FinnGen file: ", gz_path)
  cols_keep <- c("#chrom", "pos", "ref", "alt", "rsids", "nearest_genes",
                 "pval", "beta", "sebeta", "af_alt")
  dt <- fread(gz_path, select = cols_keep, showProgress = FALSE)
  setnames(dt, "#chrom", "chrom", skip_absent = TRUE)

  # Optional Chr 11 ±500 kb regional slice for colocalization
  chr11_dt <- NULL
  if (extract_chr11) {
    chr11_dt <- dt[as.character(chrom) == "11" & pos >= coloc_start & pos <= coloc_end]
  }

  # Fast extraction of target rsIDs (splitting only comma-containing rows!)
  dt_has_rs <- dt[!is.na(rsids) & rsids != ""]
  is_multi  <- grepl(",", dt_has_rs$rsids, fixed = TRUE)

  single_hit <- dt_has_rs[!is_multi & rsids %chin% target_snps]
  if (nrow(single_hit) > 0) single_hit[, SNP := rsids]

  multi_dt <- dt_has_rs[is_multi]
  multi_hit <- NULL
  if (nrow(multi_dt) > 0) {
    # Quick pre-filter: expand multi-rsid rows and retain only those in target_snps
    sp <- strsplit(multi_dt$rsids, ",", fixed = TRUE)
    lens <- lengths(sp)
    flat_rs <- unlist(sp, use.names = FALSE)
    keep_idx <- which(flat_rs %chin% target_snps)
    if (length(keep_idx) > 0) {
      row_rep <- rep(seq_len(nrow(multi_dt)), lens)[keep_idx]
      multi_hit <- multi_dt[row_rep]
      multi_hit[, SNP := flat_rs[keep_idx]]
    }
  }

  iv_dt <- rbindlist(list(single_hit, multi_hit), use.names = TRUE, fill = TRUE)
  if (nrow(iv_dt) > 0) {
    # Deduplicate by SNP keeping smallest pval
    setorder(iv_dt, SNP, pval)
    iv_dt <- iv_dt[!duplicated(SNP)]
  }
  rm(dt, dt_has_rs, multi_dt); gc(FALSE)
  list(iv = iv_dt, chr11 = chr11_dt)
}

# ------------------------------------------------------------------------------
# 4. EMPIRICAL OVERLAP ERROR CORRELATION (rho_hat) BETWEEN TWO FINNGEN ENDPOINTS
# ------------------------------------------------------------------------------
estimate_finngen_rho <- function(gz_path_1, gz_path_2, bin_bp = 500000L) {
  cols_rho <- c("#chrom", "pos", "ref", "alt", "pval", "beta", "sebeta", "af_alt")
  dt1 <- fread(gz_path_1, select = cols_rho, showProgress = FALSE)
  setnames(dt1, "#chrom", "chrom", skip_absent = TRUE)
  dt1 <- dt1[as.character(chrom) %chin% as.character(1:22) &
             is.finite(pval) & pval > 0.05 &
             is.finite(af_alt) & af_alt > 0.05 & af_alt < 0.95 &
             is.finite(beta) & is.finite(sebeta) & sebeta > 0]
  dt1[, z1 := beta / sebeta]
  dt1[, key := paste(chrom, pos, ref, alt, sep = ":")]
  dt1 <- dt1[, .(key, chrom = as.integer(chrom), pos = as.integer(pos), z1)]

  dt2 <- fread(gz_path_2, select = cols_rho, showProgress = FALSE)
  setnames(dt2, "#chrom", "chrom", skip_absent = TRUE)
  dt2 <- dt2[as.character(chrom) %chin% as.character(1:22) &
             is.finite(pval) & pval > 0.05 &
             is.finite(af_alt) & af_alt > 0.05 & af_alt < 0.95 &
             is.finite(beta) & is.finite(sebeta) & sebeta > 0]
  dt2[, z2 := beta / sebeta]
  dt2[, key := paste(chrom, pos, ref, alt, sep = ":")]
  dt2 <- dt2[, .(key, z2)]

  setkey(dt1, key); setkey(dt2, key)
  m <- dt1[dt2, nomatch = 0L]
  rm(dt1, dt2); gc(FALSE)

  # Prune to 1 independent null variant per 500 kb physical window (deterministic: first pos in bin)
  m[, bin := paste(chrom, pos %/% bin_bp, sep = ":")]
  setorder(m, chrom, pos)
  m_pruned <- m[!duplicated(bin)]

  ct <- cor.test(m_pruned$z1, m_pruned$z2, method = "pearson")
  list(
    n_null_total  = nrow(m),
    n_null_pruned = nrow(m_pruned),
    rho_hat       = unname(ct$estimate),
    ci_low        = ct$conf.int[1],
    ci_high       = ct$conf.int[2],
    p_value       = ct$p.value
  )
}

# ------------------------------------------------------------------------------
# 5. CORE MR, STEIGER DIRECTIONALITY & OVERLAP-ADJUSTED DIFFERENCE ENGINE
# ------------------------------------------------------------------------------
format_fg_as_outcome <- function(fg_dt, outcome_name, ncase, ncontrol) {
  out <- data.frame(
    SNP                   = fg_dt$SNP,
    effect_allele.outcome = toupper(fg_dt$alt),
    other_allele.outcome  = toupper(fg_dt$ref),
    eaf.outcome           = as.numeric(fg_dt$af_alt),
    beta.outcome          = as.numeric(fg_dt$beta),
    se.outcome            = as.numeric(fg_dt$sebeta),
    pval.outcome          = as.numeric(fg_dt$pval),
    outcome               = outcome_name,
    id.outcome            = outcome_name,
    ncase.outcome         = ncase,
    ncontrol.outcome      = ncontrol,
    samplesize.outcome    = ncase + ncontrol,
    mr_keep.outcome       = TRUE,
    stringsAsFactors      = FALSE
  )
  out
}

# Exact multiplicative random-effects IVW (TwoSampleMR::mr_ivw convention) or Wald ratio
run_ivw_or_wald <- function(b_exp, b_out, se_exp, se_out) {
  m <- length(b_exp)
  if (m == 0L) {
    return(list(nsnp = 0L, b = NA_real_, se = NA_real_, p = NA_real_, q = NA_real_, q_p = NA_real_))
  }
  if (m == 1L) {
    b  <- b_out / b_exp
    se <- se_out / abs(b_exp)
    p  <- 2 * pnorm(-abs(b / se))
    return(list(nsnp = 1L, b = b, se = se, p = p, q = NA_real_, q_p = NA_real_))
  }
  res <- TwoSampleMR::mr_ivw(b_exp, b_out, se_exp, se_out)
  list(nsnp = m, b = res$b, se = res$se, p = res$pval, q = res$Q, q_p = res$Q_pval)
}

# Safe Steiger test (exposure R2 vs binary outcome liability-scale R2)
compute_steiger <- function(b_exp, se_exp, eaf_exp, n_exp, r2_exp_vec,
                            b_out, eaf_out, ncase, ncontrol, prev) {
  # Exposure total R2
  if (!is.null(r2_exp_vec) && all(is.finite(r2_exp_vec))) {
    r2_exp <- sum(r2_exp_vec)
  } else {
    f_vec  <- (b_exp / se_exp)^2
    r2_exp <- sum(f_vec / (f_vec + n_exp - 2), na.rm = TRUE)
  }
  # Outcome liability-scale R2 via TwoSampleMR::get_r_from_lor
  af_use <- ifelse(is.finite(eaf_out) & eaf_out > 0.001 & eaf_out < 0.999, eaf_out,
                   ifelse(is.finite(eaf_exp) & eaf_exp > 0.001 & eaf_exp < 0.999, eaf_exp, NA_real_))
  r_out_vec <- tryCatch(
    TwoSampleMR::get_r_from_lor(
      lor = b_out, af = af_use, ncase = ncase, ncontrol = ncontrol,
      prevalence = prev, model = "logit", correction = FALSE
    ),
    error = function(e) rep(NA_real_, length(b_out))
  )
  r2_out <- sum(r_out_vec^2, na.rm = TRUE)
  n_e <- median(n_exp, na.rm = TRUE)
  n_o <- ncase + ncontrol
  if (!is.finite(r2_exp) || !is.finite(r2_out) || r2_exp <= 0 || r2_out <= 0 || r2_exp >= 1 || r2_out >= 1) {
    return(list(r2_exp = r2_exp, r2_out = r2_out, correct_dir = r2_exp > r2_out, steiger_p = NA_real_))
  }
  # Steiger Z test on Fisher-z transformed r
  z_e <- atanh(sqrt(r2_exp))
  z_o <- atanh(sqrt(r2_out))
  se_z <- sqrt(1 / (n_e - 3) + 1 / (n_o - 3))
  p_st <- 2 * pnorm(-abs((z_e - z_o) / se_z))
  list(r2_exp = r2_exp, r2_out = r2_out, correct_dir = (r2_exp > r2_out), steiger_p = p_st)
}

# Full dual-outcome harmonized MR for a single metabolic exposure
run_dual_trait_mr <- function(exp_sub, out1_df, out2_df, rho_hat,
                              ncase1, nctrl1, prev1,
                              ncase2, nctrl2, prev2,
                              fads_snps = character(0),
                              do_presso = FALSE, presso_nb = 1000L) {
  # Harmonize separately against Outcome 1 (CRC) and Outcome 2 (Benign) with action = 2
  h1 <- suppressMessages(TwoSampleMR::harmonise_data(exp_sub, out1_df, action = 2))
  h1 <- h1[h1$mr_keep, , drop = FALSE]
  h2 <- suppressMessages(TwoSampleMR::harmonise_data(exp_sub, out2_df, action = 2))
  h2 <- h2[h2$mr_keep, , drop = FALSE]

  shared_snps <- intersect(h1$SNP, h2$SNP)
  if (length(shared_snps) == 0L) return(NULL)

  h1 <- h1[match(shared_snps, h1$SNP), , drop = FALSE]
  h2 <- h2[match(shared_snps, h2$SNP), , drop = FALSE]

  # Verify exposure alleles match identically across h1 and h2; align if ever flipped
  flip <- (h1$effect_allele.exposure != h2$effect_allele.exposure)
  if (any(flip)) {
    h2$beta.exposure[flip] <- -h2$beta.exposure[flip]
    h2$beta.outcome[flip]  <- -h2$beta.outcome[flip]
  }

  m <- nrow(h1)
  b_exp  <- h1$beta.exposure
  se_exp <- h1$se.exposure
  b1     <- h1$beta.outcome; se1 <- h1$se.outcome
  b2     <- h2$beta.outcome; se2 <- h2$se.outcome
  f_vec  <- if ("f" %in% names(h1)) h1$f else (b_exp / se_exp)^2
  r2_vec <- if ("R2" %in% names(h1)) h1$R2 else f_vec / (f_vec + h1$samplesize.exposure - 2)

  # Primary IVW / Wald
  ivw1 <- run_ivw_or_wald(b_exp, b1, se_exp, se1)
  ivw2 <- run_ivw_or_wald(b_exp, b2, se_exp, se2)

  # Weighted median & MR-Egger (require >= 3 SNPs)
  wm1 <- wm2 <- egg1 <- egg2 <- list(b = NA_real_, p = NA_real_)
  if (m >= 3L) {
    wm1_r <- tryCatch(TwoSampleMR::mr_weighted_median(b_exp, b1, se_exp, se1), error = function(e) NULL)
    wm2_r <- tryCatch(TwoSampleMR::mr_weighted_median(b_exp, b2, se_exp, se2), error = function(e) NULL)
    eg1_r <- tryCatch(TwoSampleMR::mr_egger_regression(b_exp, b1, se_exp, se1), error = function(e) NULL)
    eg2_r <- tryCatch(TwoSampleMR::mr_egger_regression(b_exp, b2, se_exp, se2), error = function(e) NULL)
    if (!is.null(wm1_r)) wm1 <- list(b = wm1_r$b, p = wm1_r$pval)
    if (!is.null(wm2_r)) wm2 <- list(b = wm2_r$b, p = wm2_r$pval)
    if (!is.null(eg1_r)) egg1 <- list(b = eg1_r$b_i, p = eg1_r$pval_i)
    if (!is.null(eg2_r)) egg2 <- list(b = eg2_r$b_i, p = eg2_r$pval_i)
  }

  # Steiger directionality for both outcomes
  st1 <- compute_steiger(b_exp, se_exp, h1$eaf.exposure, h1$samplesize.exposure, r2_vec,
                         b1, h1$eaf.outcome, ncase1, nctrl1, prev1)
  st2 <- compute_steiger(b_exp, se_exp, h2$eaf.exposure, h2$samplesize.exposure, r2_vec,
                         b2, h2$eaf.outcome, ncase2, nctrl2, prev2)

  # Overlap-adjusted SNP-level difference test (Eq. S4-S5)
  dj    <- b1 - b2
  se_dj <- sqrt(pmax(1e-12, se1^2 + se2^2 - 2 * rho_hat * se1 * se2))
  diff_ivw <- run_ivw_or_wald(b_exp, dj, se_exp, se_dj)

  # Summary-level Z-test sensitivity across rho in {0, rho_hat, 0.5}
  diff_sum <- ivw1$b - ivw2$b
  calc_z_p <- function(r) {
    sd_r <- sqrt(pmax(1e-12, ivw1$se^2 + ivw2$se^2 - 2 * r * ivw1$se * ivw2$se))
    2 * pnorm(-abs(diff_sum / sd_r))
  }

  # Chr 11 FADS leave-region-out sensitivity
  in_fads   <- shared_snps %chin% fads_snps
  n_in_fads <- sum(in_fads)
  keep_nf   <- !in_fads
  ivw1_nf   <- run_ivw_or_wald(b_exp[keep_nf], b1[keep_nf], se_exp[keep_nf], se1[keep_nf])
  ivw2_nf   <- run_ivw_or_wald(b_exp[keep_nf], b2[keep_nf], se_exp[keep_nf], se2[keep_nf])
  diff_nf   <- run_ivw_or_wald(b_exp[keep_nf], dj[keep_nf], se_exp[keep_nf], se_dj[keep_nf])

  # Optional MR-PRESSO (only when requested, package installed, and m >= 4)
  presso_gp1 <- presso_gp2 <- NA_real_
  presso_b1  <- presso_p1  <- NA_real_
  presso_b2  <- presso_p2  <- NA_real_
  if (do_presso && m >= 4L && requireNamespace("MRPRESSO", quietly = TRUE)) {
    df_p1 <- data.frame(bx = b_exp, by = b1, bxse = se_exp, byse = se1)
    pr1 <- tryCatch(
      suppressMessages(MRPRESSO::mr_presso(
        BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "byse", SdExposure = "bxse",
        OUTLIERtest = TRUE, DISTORTIONtest = FALSE, data = df_p1, NbDistribution = presso_nb, SignifThreshold = 0.05
      )),
      error = function(e) NULL
    )
    if (!is.null(pr1)) {
      presso_gp1 <- suppressWarnings(as.numeric(gsub("<", "", pr1$`MR-PRESSO results`$`Global Test`$Pvalue)))
      mr_tab <- pr1$`Main MR results`
      row_use <- if (!is.na(mr_tab$`Causal Estimate`[2])) 2L else 1L
      presso_b1 <- mr_tab$`Causal Estimate`[row_use]
      presso_p1 <- mr_tab$`P-value`[row_use]
    }
    df_p2 <- data.frame(bx = b_exp, by = b2, bxse = se_exp, byse = se2)
    pr2 <- tryCatch(
      suppressMessages(MRPRESSO::mr_presso(
        BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "byse", SdExposure = "bxse",
        OUTLIERtest = TRUE, DISTORTIONtest = FALSE, data = df_p2, NbDistribution = presso_nb, SignifThreshold = 0.05
      )),
      error = function(e) NULL
    )
    if (!is.null(pr2)) {
      presso_gp2 <- suppressWarnings(as.numeric(gsub("<", "", pr2$`MR-PRESSO results`$`Global Test`$Pvalue)))
      mr_tab <- pr2$`Main MR results`
      row_use <- if (!is.na(mr_tab$`Causal Estimate`[2])) 2L else 1L
      presso_b2 <- mr_tab$`Causal Estimate`[row_use]
      presso_p2 <- mr_tab$`P-value`[row_use]
    }
  }

  data.table(
    id.exposure       = h1$id.exposure[1],
    nsnp_shared       = m,
    total_R2          = sum(r2_vec, na.rm = TRUE),
    min_F             = min(f_vec, na.rm = TRUE),
    mean_F            = mean(f_vec, na.rm = TRUE),
    b_crc             = ivw1$b,
    se_crc            = ivw1$se,
    or_crc            = exp(ivw1$b),
    or_crc_lci        = exp(ivw1$b - 1.959964 * ivw1$se),
    or_crc_uci        = exp(ivw1$b + 1.959964 * ivw1$se),
    p_crc             = ivw1$p,
    q_crc             = ivw1$q,
    q_p_crc           = ivw1$q_p,
    wm_b_crc          = wm1$b,
    wm_p_crc          = wm1$p,
    egger_int_crc     = egg1$b,
    egger_int_p_crc   = egg1$p,
    steiger_dir_crc   = st1$correct_dir,
    steiger_p_crc     = st1$steiger_p,
    presso_global_p_crc = presso_gp1,
    presso_b_crc      = presso_b1,
    presso_p_crc      = presso_p1,
    b_benign          = ivw2$b,
    se_benign         = ivw2$se,
    or_benign         = exp(ivw2$b),
    or_benign_lci     = exp(ivw2$b - 1.959964 * ivw2$se),
    or_benign_uci     = exp(ivw2$b + 1.959964 * ivw2$se),
    p_benign          = ivw2$p,
    q_benign          = ivw2$q,
    q_p_benign        = ivw2$q_p,
    wm_b_benign       = wm2$b,
    wm_p_benign       = wm2$p,
    egger_int_benign  = egg2$b,
    egger_int_p_benign = egg2$p,
    steiger_dir_benign = st2$correct_dir,
    steiger_p_benign  = st2$steiger_p,
    presso_global_p_benign = presso_gp2,
    presso_b_benign   = presso_b2,
    presso_p_benign   = presso_p2,
    diff_b_summary    = diff_sum,
    diff_b_snp_ivw    = diff_ivw$b,
    diff_se_snp_ivw   = diff_ivw$se,
    diff_p_snp_ivw    = diff_ivw$p,
    diff_p_z_rho0     = calc_z_p(0),
    diff_p_z_rhohat   = calc_z_p(rho_hat),
    diff_p_z_rho05    = calc_z_p(0.5),
    rho_used          = rho_hat,
    nsnp_in_FADS      = n_in_fads,
    nsnp_noFADS       = ivw1_nf$nsnp,
    b_crc_noFADS      = ivw1_nf$b,
    se_crc_noFADS     = ivw1_nf$se,
    or_crc_noFADS     = exp(ivw1_nf$b),
    p_crc_noFADS      = ivw1_nf$p,
    b_benign_noFADS   = ivw2_nf$b,
    se_benign_noFADS  = ivw2_nf$se,
    or_benign_noFADS  = exp(ivw2_nf$b),
    p_benign_noFADS   = ivw2_nf$p,
    diff_b_noFADS     = diff_nf$b,
    diff_p_noFADS     = diff_nf$p
  )
}

# Storey pi_1 (lambda = 0.5) & linear regression slope summary
calc_pi1 <- function(pvals, lambda = 0.5) {
  p <- pvals[is.finite(pvals)]
  if (length(p) == 0L) return(NA_real_)
  pi0 <- min(1.0, mean(p > lambda) / (1.0 - lambda))
  1.0 - pi0
}

calc_slope_stats <- function(x, y, pvals_y = NULL) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3L) {
    return(data.table(n = length(x), slope = NA_real_, se = NA_real_, p_slope = NA_real_,
                      r_pearson = NA_real_, r_spearman = NA_real_, dir_conc = NA_real_, pi1 = NA_real_))
  }
  fit <- summary(lm(y ~ x))$coefficients
  ct_p <- cor.test(x, y, method = "pearson")
  ct_s <- suppressWarnings(cor.test(x, y, method = "spearman"))
  data.table(
    n          = length(x),
    slope      = fit["x", "Estimate"],
    se         = fit["x", "Std. Error"],
    p_slope    = fit["x", "Pr(>|t|)"],
    r_pearson  = unname(ct_p$estimate),
    r_spearman = unname(ct_s$estimate),
    dir_conc   = mean(sign(x) == sign(y)),
    pi1        = if (!is.null(pvals_y)) calc_pi1(pvals_y[ok]) else NA_real_
  )
}
