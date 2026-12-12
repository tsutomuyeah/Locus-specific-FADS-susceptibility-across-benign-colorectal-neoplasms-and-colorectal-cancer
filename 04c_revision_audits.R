# ==============================================================================
# 04c_revision_audits.R
# Revision Audit & GTEx Multi-Tissue TPM Profiling Script
# Covers all 7 reviewer-requested quantitative checks + GTEx v8 TPM audit:
#   Part 1: Post-FADS R2, F-stat, 80% power MDE (OR) & FinnGen Delta_beta power
#   Part 2: Arachidonate (GCST90200358) & key FADS lipids — Inside vs Outside FADS
#   Part 3: Ratio constituents (incl. Linoleate) in GCST90255675 (optional path)
#   Part 4: Identify the 3 diff-replicated traits & MVP sensitivity at rho = 0.1426
#   Part 5: Subsite overlap-adjusted heterogeneity (pairwise rho_hat, OR ratio, 95% CI, MDE)
#   Part 6: Complete effect-direction chain verification (rs1535 & rs174546)
#   Part 7: GTEx v8 54-tissue median TPM for FADS1/FADS2/FADS3/TMEM258/FEN1/MYRF
#           via xQTLbiolinks (with automatic GTEx Portal API v2 fallback)
# ==============================================================================

source("00_config_and_helpers.R")

# ------------------------------------------------------------------------------
# USER SETTINGS (EDIT ONLY IF FILES ARE IN OTHER FOLDERS)
# ------------------------------------------------------------------------------
GTEX_SIGMOID_TSV   <- "colon_sigmoid_chr5_and_11.tsv"
GTEX_TRANS_TSV     <- "colon_transverse_chr5_and_11.tsv"

# Optional: path to local GCST90255675 CRC summary stats (leave "" to skip GCST lookup)
GCST_CRC_GWAS_PATH <- "GCST90255675_buildGRCh37.tsv"

# Toggle pairwise subsite rho_hat estimation (~1-2 min first run; cached thereafter)
RUN_SUBSITE_RHO    <- TRUE

# Toggle GTEx v8 multi-tissue median TPM retrieval (requires internet)
RUN_GTEX_TPM       <- TRUE

t0 <- proc.time()
cat("=== [Step 04c] Starting Revision Audits & GTEx v8 Multi-Tissue TPM Profiling ===\n")

# Load cached Step 01-03 objects
cache_exp <- readRDS(file.path(CFG$cache_dir, "exposure_annotated_grch38.rds"))
iv_list   <- readRDS(file.path(CFG$cache_dir, "finngen_extracted_iv_snps.rds"))
rho_dt    <- fread(file.path(CFG$cache_dir, "finngen_rho_summary.csv"))
master_dt <- fread(file.path(CFG$out_dir, "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv"))
fg1_dt    <- fread(file.path(CFG$out_dir, "FG_01_Primary_DualOutcome_MR_5e6.csv"))

exp_annot <- cache_exp$exp_annot
id_dt     <- cache_exp$id_dt
fads_snps <- cache_exp$fads_snps

Z_PWR80   <- qnorm(0.975) + qnorm(0.80)  # 2.801585 for two-sided alpha=0.05, 80% power

# Helper: harmonize one exposure against FinnGen C3_COLORECTAL & CD2_BENIGN_COLORECANI
ep_crc <- FG_ENDPOINTS[code == "C3_COLORECTAL"]
ep_ben <- FG_ENDPOINTS[code == "CD2_BENIGN_COLORECANI"]
out_crc_df <- format_fg_as_outcome(iv_list[["C3_COLORECTAL"]],         "C3_COLORECTAL",         ep_crc$ncase, ep_crc$ncontrol)
out_ben_df <- format_fg_as_outcome(iv_list[["CD2_BENIGN_COLORECANI"]], "CD2_BENIGN_COLORECANI", ep_ben$ncase, ep_ben$ncontrol)

get_harmonized_fg_pair <- function(tid, p_cut = 5e-6) {
  exp_s <- as.data.frame(exp_annot[id.exposure == tid & pval.exposure < p_cut])
  if (nrow(exp_s) == 0L) return(NULL)
  h1 <- suppressMessages(TwoSampleMR::harmonise_data(exp_s, out_crc_df, action = 2))
  h1 <- h1[h1$mr_keep, , drop = FALSE]
  h2 <- suppressMessages(TwoSampleMR::harmonise_data(exp_s, out_ben_df, action = 2))
  h2 <- h2[h2$mr_keep, , drop = FALSE]
  sh <- intersect(h1$SNP, h2$SNP)
  if (length(sh) == 0L) return(NULL)
  h1 <- h1[match(sh, h1$SNP), , drop = FALSE]
  h2 <- h2[match(sh, h2$SNP), , drop = FALSE]
  flip <- (h1$effect_allele.exposure != h2$effect_allele.exposure)
  if (any(flip)) {
    h2$beta.exposure[flip] <- -h2$beta.exposure[flip]
    h2$beta.outcome[flip]  <- -h2$beta.outcome[flip]
  }
  f_vec  <- if ("f" %in% names(h1)) h1$f else (h1$beta.exposure / h1$se.exposure)^2
  r2_vec <- if ("R2" %in% names(h1)) h1$R2 else f_vec / (f_vec + h1$samplesize.exposure - 2)
  data.table(
    id.exposure    = tid,
    SNP            = h1$SNP,
    chrom          = as.character(h1$chrom_grch38),
    pos            = as.integer(h1$pos_grch38),
    nearest_genes  = as.character(h1$nearest_genes),
    in_FADS        = h1$SNP %chin% fads_snps,
    ea             = h1$effect_allele.exposure,
    oa             = h1$other_allele.exposure,
    eaf            = h1$eaf.exposure,
    b_exp          = h1$beta.exposure,
    se_exp         = h1$se.exposure,
    p_exp          = h1$pval.exposure,
    R2             = r2_vec,
    F_stat         = f_vec,
    b_crc          = h1$beta.outcome,
    se_crc         = h1$se.outcome,
    p_crc          = h1$pval.outcome,
    b_ben          = h2$beta.outcome,
    se_ben         = h2$se.outcome,
    p_ben          = h2$pval.outcome
  )
}

# ==============================================================================
# PART 1: POST-FADS R2, F-STAT, 80% POWER MDE & FINNGEN DELTA_BETA POWER
# ==============================================================================
cat("\n--- [Part 1] Computing Post-FADS R2, F, MDE (80% power) & FinnGen Delta_beta Power ---\n")

sub96_ids <- master_dt[stratum != "Not_CRC_nominal", id.exposure]
extra_ids <- unique(c(RATIO_DECOMP_MAP$num_id, RATIO_DECOMP_MAP$den_id))
audit_ids <- unique(c(sub96_ids, extra_ids))

r2_rows <- vector("list", length(audit_ids))
for (k in seq_along(audit_ids)) {
  tid <- audit_ids[k]
  hdt <- get_harmonized_fg_pair(tid, p_cut = 5e-6)
  if (is.null(hdt)) next

  h_fads   <- hdt[in_FADS == TRUE]
  h_nofads <- hdt[in_FADS == FALSE]

  ivw_c_all <- run_ivw_or_wald(hdt$b_exp, hdt$b_crc, hdt$se_exp, hdt$se_crc)
  ivw_b_all <- run_ivw_or_wald(hdt$b_exp, hdt$b_ben, hdt$se_exp, hdt$se_ben)
  ivw_c_nf  <- run_ivw_or_wald(h_nofads$b_exp, h_nofads$b_crc, h_nofads$se_exp, h_nofads$se_crc)
  ivw_b_nf  <- run_ivw_or_wald(h_nofads$b_exp, h_nofads$b_ben, h_nofads$se_exp, h_nofads$se_ben)

  r2_all   <- sum(hdt$R2, na.rm = TRUE)
  r2_fads  <- sum(h_fads$R2, na.rm = TRUE)
  r2_nf    <- sum(h_nofads$R2, na.rm = TRUE)

  m_row <- master_dt[id.exposure == tid]
  r2_rows[[k]] <- data.table(
    id.exposure            = tid,
    Metabolite_Trait       = id_dt[id.exposure == tid, Metabolite_Trait][1],
    stratum                = if (nrow(m_row) == 1L) m_row$stratum else "Constituent",
    nsnp_all               = nrow(hdt),
    nsnp_in_FADS           = nrow(h_fads),
    nsnp_noFADS            = nrow(h_nofads),
    R2_all                 = r2_all,
    R2_in_FADS             = r2_fads,
    R2_noFADS              = r2_nf,
    Pct_R2_from_FADS       = if (r2_all > 0) 100 * r2_fads / r2_all else 0,
    mean_F_all             = mean(hdt$F_stat, na.rm = TRUE),
    min_F_all              = min(hdt$F_stat, na.rm = TRUE),
    mean_F_noFADS          = if (nrow(h_nofads) > 0) mean(h_nofads$F_stat, na.rm = TRUE) else NA_real_,
    min_F_noFADS           = if (nrow(h_nofads) > 0) min(h_nofads$F_stat, na.rm = TRUE) else NA_real_,
    FG_CRC_OR_all          = exp(ivw_c_all$b),
    FG_CRC_P_all           = ivw_c_all$p,
    FG_CRC_MDE80_OR_all    = exp(Z_PWR80 * ivw_c_all$se),
    FG_CRC_OR_noFADS       = exp(ivw_c_nf$b),
    FG_CRC_P_noFADS        = ivw_c_nf$p,
    FG_CRC_MDE80_OR_noFADS = exp(Z_PWR80 * ivw_c_nf$se),
    FG_Ben_OR_all          = exp(ivw_b_all$b),
    FG_Ben_P_all           = ivw_b_all$p,
    FG_Ben_MDE80_OR_all    = exp(Z_PWR80 * ivw_b_all$se),
    FG_Ben_OR_noFADS       = exp(ivw_b_nf$b),
    FG_Ben_P_noFADS        = ivw_b_nf$p,
    FG_Ben_MDE80_OR_noFADS = exp(Z_PWR80 * ivw_b_nf$se)
  )
}
r2_dt <- rbindlist(r2_rows, fill = TRUE)
fwrite(r2_dt, file.path(CFG$out_dir, "RevAudit_01_PostFADS_R2_F_MDE_Power.csv"))

# Print concise summary for FADS-carrying traits
fads_carriers <- r2_dt[nsnp_in_FADS > 0 & stratum %chin% c("Shared", "Exploratory")]
cat(sprintf("FADS-carrying traits in MVP-96 (n=%d): median R2_all=%.3f -> R2_noFADS=%.3f (median %.1f%% of R2 from FADS)\n",
            nrow(fads_carriers), median(fads_carriers$R2_all), median(fads_carriers$R2_noFADS),
            median(fads_carriers$Pct_R2_from_FADS)))
cat(sprintf("  Median CRC MDE80 OR: with FADS = %.3f -> post-FADS = %.3f | Benign MDE80 OR: %.3f -> %.3f\n",
            median(fads_carriers$FG_CRC_MDE80_OR_all, na.rm = TRUE),
            median(fads_carriers$FG_CRC_MDE80_OR_noFADS, na.rm = TRUE),
            median(fads_carriers$FG_Ben_MDE80_OR_all, na.rm = TRUE),
            median(fads_carriers$FG_Ben_MDE80_OR_noFADS, na.rm = TRUE)))

# FinnGen power to detect MVP Delta_beta (100% unshrunk & 50% winner's-curse shrunk) for all 35 CRC_diff traits
diff35 <- master_dt[stratum == "CRC_diff", .(
  id.exposure, Metabolite_Trait,
  mvp_diff_b = diff_b_snp_ivw, mvp_diff_se = diff_se_snp_ivw,
  mvp_diff_p = diff_p_snp_ivw, mvp_diff_fdr = diff_fdr_within_crc_nom,
  gcst_p_ext = p_ext,
  fg_diff_b, fg_diff_se, fg_diff_p,
  diff_b_meta, diff_p_meta, diff_p_het
)]
calc_pwr <- function(delta_true, se_rep) {
  ncp <- abs(delta_true) / se_rep
  pnorm(qnorm(0.025) + ncp) + pnorm(qnorm(0.025) - ncp)
}
diff35[, FG_MDE80_diff_beta   := Z_PWR80 * fg_diff_se]
diff35[, FG_Power_100pct_MVP  := calc_pwr(mvp_diff_b, fg_diff_se)]
diff35[, FG_Power_50pct_MVP   := calc_pwr(0.5 * mvp_diff_b, fg_diff_se)]
setorder(diff35, mvp_diff_p)
fwrite(diff35, file.path(CFG$out_dir, "RevAudit_02_FinnGen_DiffPower_35CRCdiff.csv"))

cat(sprintf("35 CRC-diff traits FinnGen Delta_beta power: median(100%% MVP)=%.2f [IQR %.2f-%.2f] | median(50%% shrunk)=%.2f [IQR %.2f-%.2f]\n",
            median(diff35$FG_Power_100pct_MVP, na.rm = TRUE),
            quantile(diff35$FG_Power_100pct_MVP, 0.25, na.rm = TRUE),
            quantile(diff35$FG_Power_100pct_MVP, 0.75, na.rm = TRUE),
            median(diff35$FG_Power_50pct_MVP, na.rm = TRUE),
            quantile(diff35$FG_Power_50pct_MVP, 0.25, na.rm = TRUE),
            quantile(diff35$FG_Power_50pct_MVP, 0.75, na.rm = TRUE)))

# ==============================================================================
# PART 2: ARACHIDONATE (GCST90200358) & KEY FADS LIPIDS — FADS vs NON-FADS IV DISSECTION
# ==============================================================================
cat("\n--- [Part 2] Arachidonate & Key FADS Lipids: Inside-FADS vs Outside-FADS IV Dissection ---\n")

aa_hdt <- get_harmonized_fg_pair("GCST90200358", p_cut = 5e-6)
if (!is.null(aa_hdt)) {
  aa_hdt[, Wald_b_crc   := b_crc / b_exp]
  aa_hdt[, Wald_se_crc  := se_crc / abs(b_exp)]
  aa_hdt[, Wald_OR_crc  := exp(Wald_b_crc)]
  aa_hdt[, Wald_P_crc   := 2 * pnorm(-abs(Wald_b_crc / Wald_se_crc))]
  aa_hdt[, Wald_b_ben   := b_ben / b_exp]
  aa_hdt[, Wald_se_ben  := se_ben / abs(b_exp)]
  aa_hdt[, Wald_OR_ben  := exp(Wald_b_ben)]
  aa_hdt[, Wald_P_ben   := 2 * pnorm(-abs(Wald_b_ben / Wald_se_ben))]
  setorder(aa_hdt, -in_FADS, -R2)
  fwrite(aa_hdt, file.path(CFG$out_dir, "RevAudit_03a_Arachidonate_SNP_Dissection.csv"))
}

dissect_ids <- c("GCST90200358", "GCST90200979", "GCST90200740", "GCST90200692", "GCST90200052")
dissect_rows <- list()
for (tid in dissect_ids) {
  hdt <- get_harmonized_fg_pair(tid, p_cut = 5e-6)
  if (is.null(hdt)) next
  tname <- id_dt[id.exposure == tid, Metabolite_Trait][1]
  hf <- hdt[in_FADS == TRUE]
  hn <- hdt[in_FADS == FALSE]

  for (out_lbl in c("FG_C3_COLORECTAL", "FG_CD2_BENIGN_COLORECANI")) {
    bc_all <- if (out_lbl == "FG_C3_COLORECTAL") hdt$b_crc else hdt$b_ben
    sc_all <- if (out_lbl == "FG_C3_COLORECTAL") hdt$se_crc else hdt$se_ben
    bc_f   <- if (out_lbl == "FG_C3_COLORECTAL") hf$b_crc else hf$b_ben
    sc_f   <- if (out_lbl == "FG_C3_COLORECTAL") hf$se_crc else hf$se_ben
    bc_n   <- if (out_lbl == "FG_C3_COLORECTAL") hn$b_crc else hn$b_ben
    sc_n   <- if (out_lbl == "FG_C3_COLORECTAL") hn$se_crc else hn$se_ben

    r_all <- run_ivw_or_wald(hdt$b_exp, bc_all, hdt$se_exp, sc_all)
    r_f   <- run_ivw_or_wald(hf$b_exp,  bc_f,   hf$se_exp,  sc_f)
    r_n   <- run_ivw_or_wald(hn$b_exp,  bc_n,   hn$se_exp,  sc_n)

    # Cochran's Q heterogeneity between FADS-only IV estimate and Non-FADS IV estimate
    p_het_fn <- NA_real_
    if (is.finite(r_f$b) && is.finite(r_n$b) && is.finite(r_f$se) && is.finite(r_n$se)) {
      z_fn <- (r_f$b - r_n$b) / sqrt(r_f$se^2 + r_n$se^2)
      p_het_fn <- 2 * pnorm(-abs(z_fn))
    }

    dissect_rows[[length(dissect_rows) + 1L]] <- data.table(
      id.exposure       = tid,
      Metabolite_Trait  = tname,
      Outcome           = out_lbl,
      nsnp_FADS         = nrow(hf),
      R2_FADS           = sum(hf$R2, na.rm = TRUE),
      Pct_R2_FADS       = 100 * sum(hf$R2, na.rm = TRUE) / sum(hdt$R2, na.rm = TRUE),
      OR_FADS           = exp(r_f$b),
      OR_FADS_LCI       = exp(r_f$b - 1.959964 * r_f$se),
      OR_FADS_UCI       = exp(r_f$b + 1.959964 * r_f$se),
      P_FADS            = r_f$p,
      nsnp_NonFADS      = nrow(hn),
      R2_NonFADS        = sum(hn$R2, na.rm = TRUE),
      OR_NonFADS        = exp(r_n$b),
      OR_NonFADS_LCI    = exp(r_n$b - 1.959964 * r_n$se),
      OR_NonFADS_UCI    = exp(r_n$b + 1.959964 * r_n$se),
      P_NonFADS         = r_n$p,
      MDE80_OR_NonFADS  = exp(Z_PWR80 * r_n$se),
      P_het_FADS_vs_Non = p_het_fn
    )
  }
}
dissect_dt <- rbindlist(dissect_rows)
fwrite(dissect_dt, file.path(CFG$out_dir, "RevAudit_03b_FADS_vs_NonFADS_Summary.csv"))
print(dissect_dt[, .(id.exposure, Outcome, Pct_R2_FADS = round(Pct_R2_FADS, 1),
                     OR_FADS = round(OR_FADS, 3), P_FADS = signif(P_FADS, 2),
                     OR_NonFADS = round(OR_NonFADS, 3), P_NonFADS = signif(P_NonFADS, 2),
                     MDE80_Non = round(MDE80_OR_NonFADS, 3), P_het = signif(P_het_FADS_vs_Non, 2))])

# ==============================================================================
# PART 3: OPTIONAL GCST90255675 LOOKUP FOR RATIO CONSTITUENTS (INCL. LINOLEATE)
# ==============================================================================
cat("\n--- [Part 3] Ratio Constituents Three-Cohort Check (incl. Linoleate) ---\n")
ratio_comp_ids <- unique(c(RATIO_DECOMP_MAP$ratio_id, RATIO_DECOMP_MAP$num_id, RATIO_DECOMP_MAP$den_id))
ratio_base <- fread(file.path(CFG$out_dir, "CrossCohort_05_Ratio_Numerator_Denominator_Decomposition.csv"))

if (nzchar(GCST_CRC_GWAS_PATH) && file.exists(GCST_CRC_GWAS_PATH)) {
  cat("Reading local GCST90255675 file for ratio constituent & Arachidonate dissection...\n")
  comp_snps <- unique(exp_annot[id.exposure %chin% ratio_comp_ids, SNP])
  gcst_raw  <- fread(GCST_CRC_GWAS_PATH, showProgress = FALSE)
  nms <- tolower(names(gcst_raw))
  names(gcst_raw) <- nms

  pick_col <- function(cands) { hit <- intersect(cands, nms); if (length(hit) > 0) hit[1] else NA_character_ }
  c_snp  <- pick_col(c("rsid", "rs_id", "snp", "variant_id", "hm_rsid"))
  c_ea   <- pick_col(c("effect_allele", "hm_effect_allele", "a1", "alt"))
  c_oa   <- pick_col(c("other_allele", "hm_other_allele", "a2", "ref"))
  c_b    <- pick_col(c("beta", "hm_beta", "b", "effect"))
  c_se   <- pick_col(c("standard_error", "se", "sebeta"))
  c_p    <- pick_col(c("p_value", "pval", "p"))
  c_eaf  <- pick_col(c("effect_allele_frequency", "hm_effect_allele_frequency", "eaf", "af"))

  if (any(is.na(c(c_snp, c_ea, c_oa, c_b, c_se, c_p)))) {
    cat("Warning: Could not auto-detect all columns in GCST_CRC_GWAS_PATH; columns were:", paste(nms, collapse = ", "), "\n")
  } else {
    g_sub <- gcst_raw[get(c_snp) %chin% comp_snps]
    out_gcst <- data.frame(
      SNP = as.character(g_sub[[c_snp]]),
      effect_allele.outcome = toupper(as.character(g_sub[[c_ea]])),
      other_allele.outcome  = toupper(as.character(g_sub[[c_oa]])),
      beta.outcome          = as.numeric(g_sub[[c_b]]),
      se.outcome            = as.numeric(g_sub[[c_se]]),
      pval.outcome          = as.numeric(g_sub[[c_p]]),
      eaf.outcome           = if (!is.na(c_eaf)) as.numeric(g_sub[[c_eaf]]) else NA_real_,
      outcome               = "GCST90255675_CRC",
      id.outcome            = "GCST90255675_CRC",
      mr_keep.outcome       = TRUE,
      stringsAsFactors      = FALSE
    )
    gcst_comp_rows <- list()
    for (tid in ratio_comp_ids) {
      es <- as.data.frame(exp_annot[id.exposure == tid & pval.exposure < 5e-6])
      h  <- suppressMessages(TwoSampleMR::harmonise_data(es, out_gcst, action = 2))
      h  <- h[h$mr_keep, , drop = FALSE]
      if (nrow(h) == 0L) next
      ivw_a  <- run_ivw_or_wald(h$beta.exposure, h$beta.outcome, h$se.exposure, h$se.outcome)
      in_f   <- h$SNP %chin% fads_snps
      ivw_f  <- run_ivw_or_wald(h$beta.exposure[in_f],  h$beta.outcome[in_f],  h$se.exposure[in_f],  h$se.outcome[in_f])
      ivw_nf <- run_ivw_or_wald(h$beta.exposure[!in_f], h$beta.outcome[!in_f], h$se.exposure[!in_f], h$se.outcome[!in_f])
      gcst_comp_rows[[tid]] <- data.table(
        id.exposure = tid, GCST_nsnp = ivw_a$nsnp,
        GCST_CRC_OR_new = exp(ivw_a$b), GCST_CRC_P_new = ivw_a$p,
        GCST_FADS_OR = exp(ivw_f$b), GCST_FADS_P = ivw_f$p,
        GCST_noFADS_OR = exp(ivw_nf$b), GCST_noFADS_P = ivw_nf$p
      )
    }
    gcst_comp_dt <- rbindlist(gcst_comp_rows)
    ratio_base <- merge(ratio_base, gcst_comp_dt, by = "id.exposure", all.x = TRUE, sort = FALSE)
    print(gcst_comp_dt)
  }
} else {
  cat("GCST_CRC_GWAS_PATH is empty; exporting existing MVP + FinnGen ratio constituent table.\n")
  cat("  (Tip: fill GCST_CRC_GWAS_PATH and rerun 04c to populate Linoleate & constituent GCST columns.)\n")
}
fwrite(ratio_base, file.path(CFG$out_dir, "RevAudit_04_Ratio_Constituents_ThreeCohort.csv"))

# ==============================================================================
# PART 4: IDENTIFY THE 3 DIFF-REPLICATED TRAITS & MVP SENSITIVITY AT rho = 0.1426
# ==============================================================================
cat("\n--- [Part 4] 3 Diff-Replicated Traits in FinnGen & MVP rho = 0.1426 Sensitivity ---\n")

sub96 <- master_dt[stratum != "Not_CRC_nominal"]
rep3 <- sub96[diff_rep_in_FG == TRUE, .(
  id.exposure, Metabolite_Trait, stratum,
  mvp_b_crc = b_crc, mvp_p_crc = p_crc, mvp_b_polyp = b_polyp, mvp_p_polyp = p_polyp,
  mvp_diff_b = diff_b_snp_ivw, mvp_diff_p = diff_p_snp_ivw,
  gcst_p_ext = p_ext,
  fg_b_crc, fg_p_crc, fg_b_benign, fg_p_benign, fg_diff_b, fg_diff_p, fg_nsnp_in_FADS
)]
fwrite(rep3, file.path(CFG$out_dir, "RevAudit_05a_Three_DiffReplicated_Traits.csv"))
cat(sprintf("Traits with direction-concordant FG diff P < 0.05 among MVP-96: %d / 96 (random expectation = %.1f)\n",
            nrow(rep3), 96 * 0.025))
print(rep3[, .(id.exposure, Metabolite_Trait, stratum,
               mvp_diff_b = round(mvp_diff_b, 3), mvp_diff_p = signif(mvp_diff_p, 2),
               fg_diff_b  = round(fg_diff_b, 3),  fg_diff_p  = signif(fg_diff_p, 2), fg_nsnp_in_FADS)])

# MVP summary-level difference test sensitivity across rho = 0, 0.093, 0.1426, 0.50
rho_fg_prim <- rho_dt[pair_name == "Primary_CRC_vs_Benign", rho_hat][1]
calc_mvp_z_p <- function(r) {
  se_d <- sqrt(pmax(1e-12, sub96$se_crc^2 + sub96$se_polyp^2 - 2 * r * sub96$se_crc * sub96$se_polyp))
  2 * pnorm(-abs(sub96$diff_b_summary / se_d))
}
mvp_rho_sens <- sub96[, .(
  id.exposure, Metabolite_Trait, stratum,
  p_polyp, diff_p_snp_ivw,
  p_z_rho0    = calc_mvp_z_p(0),
  p_z_rho093  = calc_mvp_z_p(0.093),
  p_z_rho1426 = calc_mvp_z_p(rho_fg_prim),
  p_z_rho050  = calc_mvp_z_p(0.50)
)]
fwrite(mvp_rho_sens, file.path(CFG$out_dir, "RevAudit_05b_MVP_Diff_Rho0143_Sensitivity.csv"))
cat(sprintf("MVP 96 traits with p_polyp >= 0.05 & P_diff < 0.05: SNP-IVW(0.093)=%d | Z(0)=%d | Z(0.093)=%d | Z(0.1426)=%d | Z(0.50)=%d\n",
            sum(mvp_rho_sens$p_polyp >= 0.05 & mvp_rho_sens$diff_p_snp_ivw < 0.05),
            sum(mvp_rho_sens$p_polyp >= 0.05 & mvp_rho_sens$p_z_rho0 < 0.05),
            sum(mvp_rho_sens$p_polyp >= 0.05 & mvp_rho_sens$p_z_rho093 < 0.05),
            sum(mvp_rho_sens$p_polyp >= 0.05 & mvp_rho_sens$p_z_rho1426 < 0.05),
            sum(mvp_rho_sens$p_polyp >= 0.05 & mvp_rho_sens$p_z_rho050 < 0.05)))

# ==============================================================================
# PART 5: SUBSITE OVERLAP-ADJUSTED HETEROGENEITY (EXACT PAIRWISE RHO_HAT + OR RATIO CI)
# ==============================================================================
cat("\n--- [Part 5] Subsite Overlap-Adjusted Heterogeneity (Pairwise rho_hat + OR Ratio 95% CI) ---\n")

ben_subs <- c("CD2_BENIGN_ASCENDING_COLON", "CD2_BENIGN_TRANSVERSE_COLON",
              "CD2_BENIGN_DESCENDING_COLON", "CD2_BENIGN_SIGMOID_COLON")
can_subs <- c("C3_COLON_WIDE", "C3_RECTUM_WIDE")

sub_rho_cache <- file.path(CFG$cache_dir, "subsite_pairwise_rho.csv")
if (file.exists(sub_rho_cache)) {
  sub_rho_dt <- fread(sub_rho_cache)
  cat("Loaded cached pairwise subsite rho_hat from:", sub_rho_cache, "\n")
} else if (RUN_SUBSITE_RHO) {
  pairs_to_run <- list()
  for (i in 1:3) for (j in (i + 1):4) pairs_to_run[[length(pairs_to_run) + 1L]] <- c(ben_subs[i], ben_subs[j])
  pairs_to_run[[length(pairs_to_run) + 1L]] <- can_subs

  sr_rows <- list()
  for (pr in pairs_to_run) {
    f1 <- file.path(CFG$finngen_dir, FG_ENDPOINTS[code == pr[1], file])
    f2 <- file.path(CFG$finngen_dir, FG_ENDPOINTS[code == pr[2], file])
    cat(sprintf("  Estimating pairwise rho_hat: %s vs %s...\n", pr[1], pr[2]))
    rr <- estimate_finngen_rho(f1, f2, bin_bp = 500000L)
    sr_rows[[length(sr_rows) + 1L]] <- data.table(
      ep1 = pr[1], ep2 = pr[2],
      n_pruned = rr$n_null_pruned, rho_hat = rr$rho_hat,
      ci_low = rr$ci_low, ci_high = rr$ci_high, p_value = rr$p_value
    )
  }
  sub_rho_dt <- rbindlist(sr_rows)
  fwrite(sub_rho_dt, sub_rho_cache)
} else {
  sub_rho_dt <- data.table(ep1 = character(), ep2 = character(), rho_hat = numeric())
}
fwrite(sub_rho_dt, file.path(CFG$out_dir, "RevAudit_06a_Subsite_Pairwise_Rho.csv"))
if (nrow(sub_rho_dt) > 0) print(sub_rho_dt)

# Build 4x4 correlation matrix for benign subsites & 2x2 for colon/rectum cancer
R_ben <- diag(4); rownames(R_ben) <- colnames(R_ben) <- ben_subs
for (i in seq_len(nrow(sub_rho_dt))) {
  r <- sub_rho_dt[i]
  if (r$ep1 %chin% ben_subs && r$ep2 %chin% ben_subs) {
    R_ben[r$ep1, r$ep2] <- R_ben[r$ep2, r$ep1] <- r$rho_hat
  }
}
rho_col_rec <- sub_rho_dt[(ep1 == "C3_COLON_WIDE" & ep2 == "C3_RECTUM_WIDE") |
                          (ep2 == "C3_COLON_WIDE" & ep1 == "C3_RECTUM_WIDE"), rho_hat]
if (length(rho_col_rec) == 0L) rho_col_rec <- 0.0

# Exact covariance-adjusted generalized Cochran's Q & Proximal vs Distal contrast
eval_subsite_het <- function(label, b4, se4, b_col, se_col, b_rec, se_rec) {
  # 4x4 covariance matrix: Sigma = diag(se) %*% R_ben %*% diag(se)
  Sig4_cov  <- outer(se4, se4) * R_ben
  Sig4_ind  <- diag(se4^2)

  gls_q <- function(b, Sig) {
    invS <- solve(Sig)
    ones <- rep(1, length(b))
    b_fe <- as.numeric((t(ones) %*% invS %*% b) / (t(ones) %*% invS %*% ones))
    Q    <- as.numeric(t(b - b_fe) %*% invS %*% (b - b_fe))
    list(b_fe = b_fe, Q = Q, p = pchisq(Q, df = length(b) - 1L, lower.tail = FALSE))
  }
  q4_ind <- gls_q(b4, Sig4_ind)
  q4_cov <- gls_q(b4, Sig4_cov)

  # Proximal (Asc + Trans, idx 1:2) vs Distal (Desc + Sig, idx 3:4) inverse-variance weights
  w_p <- (1 / se4[1:2]^2); w_p <- w_p / sum(w_p)
  w_d <- (1 / se4[3:4]^2); w_d <- w_d / sum(w_d)
  c_vec <- c(w_p, -w_d)

  b_prx <- sum(w_p * b4[1:2])
  b_dst <- sum(w_d * b4[3:4])
  db_pd <- as.numeric(t(c_vec) %*% b4)
  se_pd_ind <- sqrt(as.numeric(t(c_vec) %*% Sig4_ind %*% c_vec))
  se_pd_cov <- sqrt(as.numeric(t(c_vec) %*% Sig4_cov %*% c_vec))
  p_pd_ind  <- 2 * pnorm(-abs(db_pd / se_pd_ind))
  p_pd_cov  <- 2 * pnorm(-abs(db_pd / se_pd_cov))

  # Colon vs Rectum cancer
  db_cr     <- b_col - b_rec
  se_cr_ind <- sqrt(se_col^2 + se_rec^2)
  se_cr_cov <- sqrt(pmax(1e-12, se_col^2 + se_rec^2 - 2 * rho_col_rec * se_col * se_rec))
  p_cr_ind  <- 2 * pnorm(-abs(db_cr / se_cr_ind))
  p_cr_cov  <- 2 * pnorm(-abs(db_cr / se_cr_cov))

  data.table(
    Target               = label,
    Q4_Naive_P           = q4_ind$p,
    Q4_CovAdj_P          = q4_cov$p,
    Prox_OR              = exp(b_prx),
    Dist_OR              = exp(b_dst),
    PD_beta_diff         = db_pd,
    PD_OR_ratio          = exp(db_pd),
    PD_OR_ratio_LCI_cov  = exp(db_pd - 1.959964 * se_pd_cov),
    PD_OR_ratio_UCI_cov  = exp(db_pd + 1.959964 * se_pd_cov),
    PD_P_naive           = p_pd_ind,
    PD_P_CovAdj          = p_pd_cov,
    PD_MDE80_beta_CovAdj = Z_PWR80 * se_pd_cov,
    Colon_OR             = exp(b_col),
    Rectum_OR            = exp(b_rec),
    CR_beta_diff         = db_cr,
    CR_OR_ratio          = exp(db_cr),
    CR_OR_ratio_LCI_cov  = exp(db_cr - 1.959964 * se_cr_cov),
    CR_OR_ratio_UCI_cov  = exp(db_cr + 1.959964 * se_cr_cov),
    CR_P_naive           = p_cr_ind,
    CR_P_CovAdj          = p_cr_cov,
    CR_MDE80_beta_CovAdj = Z_PWR80 * se_cr_cov
  )
}

sub_het_rows <- list()
for (snp_k in c("rs1535", "rs174546")) {
  b4  <- sapply(ben_subs, function(ep) iv_list[[ep]][SNP == snp_k, beta][1])
  se4 <- sapply(ben_subs, function(ep) iv_list[[ep]][SNP == snp_k, sebeta][1])
  bc  <- iv_list[["C3_COLON_WIDE"]][SNP == snp_k, beta][1]
  sec <- iv_list[["C3_COLON_WIDE"]][SNP == snp_k, sebeta][1]
  br  <- iv_list[["C3_RECTUM_WIDE"]][SNP == snp_k, beta][1]
  ser <- iv_list[["C3_RECTUM_WIDE"]][SNP == snp_k, sebeta][1]
  sub_het_rows[[snp_k]] <- eval_subsite_het(paste0("SNP ", snp_k), b4, se4, bc, sec, br, ser)
}

# Also run covariance-adjusted subsite heterogeneity for the 5 representative FADS1 lipids
mr_sub_file <- file.path(CFG$out_dir, "Subsite_03_FADS1_Lipids_MR_Across_Subsites.csv")
if (file.exists(mr_sub_file)) {
  mr_sub <- fread(mr_sub_file)[p_threshold == "5e-06"]
  for (tid in unique(mr_sub$id.exposure)) {
    s <- mr_sub[id.exposure == tid]
    if (all(c(ben_subs, can_subs) %chin% s$endpoint)) {
      b4  <- s[match(ben_subs, endpoint), b]
      se4 <- s[match(ben_subs, endpoint), se]
      bc  <- s[endpoint == "C3_COLON_WIDE", b];  sec <- s[endpoint == "C3_COLON_WIDE", se]
      br  <- s[endpoint == "C3_RECTUM_WIDE", b]; ser <- s[endpoint == "C3_RECTUM_WIDE", se]
      sub_het_rows[[tid]] <- eval_subsite_het(paste0(tid, " (", s$Metabolite_Trait[1], ")"),
                                              b4, se4, bc, sec, br, ser)
    }
  }
}
sub_het_dt <- rbindlist(sub_het_rows)
fwrite(sub_het_dt, file.path(CFG$out_dir, "RevAudit_06b_Subsite_CovAdjusted_Heterogeneity.csv"))
print(sub_het_dt[, .(Target = substr(Target, 1, 34), Q4_CovAdj_P = signif(Q4_CovAdj_P, 3),
                     PD_OR_ratio = round(PD_OR_ratio, 3), PD_LCI = round(PD_OR_ratio_LCI_cov, 3),
                     PD_UCI = round(PD_OR_ratio_UCI_cov, 3), PD_P_Cov = signif(PD_P_CovAdj, 3),
                     CR_OR_ratio = round(CR_OR_ratio, 3), CR_P_Cov = signif(CR_P_CovAdj, 3))])

# ==============================================================================
# PART 6: COMPLETE EFFECT-DIRECTION CHAIN VERIFICATION (rs1535-G & rs174546-T)
# ==============================================================================
cat("\n--- [Part 6] Verifying Complete Effect-Direction Chain for rs1535-G & rs174546-T ---\n")

# Target aligned effect alleles: rs1535 -> G (alt in FinnGen, AF ~0.41); rs174546 -> T (alt in FinnGen, AF ~0.41)
CHAIN_TARGETS <- data.table(
  SNP = c("rs1535", "rs174546"),
  pos = c(61830500L, 61802358L),
  ref_allele = c("A", "C"),
  eff_allele = c("G", "T")
)

align_single_beta <- function(ea_obs, oa_obs, beta_obs, target_ea, target_oa) {
  ea_obs <- toupper(ea_obs); oa_obs <- toupper(oa_obs)
  if (ea_obs == target_ea && oa_obs == target_oa) return(beta_obs)
  if (ea_obs == target_oa && oa_obs == target_ea) return(-beta_obs)
  NA_real_
}

chain_rows <- list()

# 6A. GTEx Colon Sigmoid & Transverse eQTLs (FADS1, FADS2, TMEM258)
gtex_genes <- data.table(
  gene_clean  = c("ENSG00000149485", "ENSG00000134824", "ENSG00000134825"),
  gene_symbol = c("FADS1", "FADS2", "TMEM258")
)
for (t_pair in list(list(file = GTEX_SIGMOID_TSV, lbl = "GTEx_Colon_Sigmoid"),
                    list(file = GTEX_TRANS_TSV,   lbl = "GTEx_Colon_Transverse"))) {
  if (!file.exists(t_pair$file)) next
  g <- fread(t_pair$file, showProgress = FALSE)
  g[, gene_clean := sub("\\..*$", "", as.character(gene_id))]
  g <- g[as.character(chromosome) == "11" & position %in% CHAIN_TARGETS$pos & gene_clean %chin% gtex_genes$gene_clean]
  g <- merge(g, gtex_genes, by = "gene_clean")
  g <- merge(g, CHAIN_TARGETS, by.x = "position", by.y = "pos")
  for (i in seq_len(nrow(g))) {
    r <- g[i]
    b_al <- align_single_beta(r$alt, r$ref, r$beta, r$eff_allele, r$ref_allele)
    chain_rows[[length(chain_rows) + 1L]] <- data.table(
      SNP = r$SNP, Aligned_Effect_Allele = r$eff_allele, Layer = "GTEx_eQTL",
      Trait = paste0(r$gene_symbol, " (", t_pair$lbl, ")"),
      Aligned_Beta = b_al, SE = r$se, Aligned_OR = NA_real_, P = r$pvalue
    )
  }
}

# 6B. CLSA Lipids (from clumped exposure table; note which FADS sentinel was selected as IV)
clsa_check_ids <- c("GCST90200979", "GCST90200740", "GCST90200358", "GCST90200692", "GCST90199995", "GCST90200052")
clsa_fads_ivs <- exp_annot[id.exposure %chin% clsa_check_ids & in_FADS_region == TRUE]
for (i in seq_len(nrow(clsa_fads_ivs))) {
  r <- clsa_fads_ivs[i]
  # Check if it's rs1535/rs174546 directly, otherwise report its exact allele (with LD note)
  if (r$SNP %chin% CHAIN_TARGETS$SNP) {
    ct <- CHAIN_TARGETS[SNP == r$SNP]
    b_al <- align_single_beta(r$effect_allele.exposure, r$other_allele.exposure, r$beta.exposure, ct$eff_allele, ct$ref_allele)
    ea_lbl <- ct$eff_allele
  } else {
    # Align to minor allele (eaf < 0.5) for immediate comparison with minor alleles rs1535-G / rs174546-T
    if (is.finite(r$eaf.exposure) && r$eaf.exposure > 0.5) {
      b_al <- -r$beta.exposure; ea_lbl <- paste0(r$other_allele.exposure, " (minor, EAF=", round(1 - r$eaf.exposure, 3), ")")
    } else {
      b_al <- r$beta.exposure;  ea_lbl <- paste0(r$effect_allele.exposure, " (minor, EAF=", round(r$eaf.exposure, 3), ")")
    }
  }
  chain_rows[[length(chain_rows) + 1L]] <- data.table(
    SNP = r$SNP, Aligned_Effect_Allele = ea_lbl, Layer = "CLSA_Lipid_IV",
    Trait = paste0(r$id.exposure, ": ", r$Metabolite_Trait),
    Aligned_Beta = b_al, SE = r$se.exposure, Aligned_OR = NA_real_, P = r$pval.exposure
  )
}

# 6C. FinnGen R13 Outcomes
for (epc in c("C3_COLORECTAL", "C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON")) {
  for (i in seq_len(nrow(CHAIN_TARGETS))) {
    ct <- CHAIN_TARGETS[i]
    hit <- iv_list[[epc]][SNP == ct$SNP]
    if (nrow(hit) == 1L) {
      b_al <- align_single_beta(hit$alt, hit$ref, hit$beta, ct$eff_allele, ct$ref_allele)
      chain_rows[[length(chain_rows) + 1L]] <- data.table(
        SNP = ct$SNP, Aligned_Effect_Allele = ct$eff_allele, Layer = "FinnGen_R13_Outcome",
        Trait = epc, Aligned_Beta = b_al, SE = hit$sebeta, Aligned_OR = exp(b_al), P = hit$pval
      )
    }
  }
}

chain_dt <- rbindlist(chain_rows)
fwrite(chain_dt, file.path(CFG$out_dir, "RevAudit_07_Effect_Direction_Chain_rs1535_rs174546.csv"))
print(chain_dt[, .(SNP, EA = Aligned_Effect_Allele, Layer, Trait = substr(Trait, 1, 42),
                   Beta = round(Aligned_Beta, 4), OR = round(Aligned_OR, 4), P = signif(P, 3))])

# ==============================================================================
# PART 7: GTEX v8 54-TISSUE MEDIAN TPM AUDIT (xQTLbiolinks + GTEx API v2 FALLBACK)
# ==============================================================================
if (RUN_GTEX_TPM) {
  cat("\n--- [Part 7] Fetching GTEx v8 Multi-Tissue Median TPM for All 6 Chr 11 Candidate Genes ---\n")
  genes_6 <- c("FADS1", "FADS2", "FADS3", "TMEM258", "FEN1", "MYRF")
  tpm_long <- NULL

  # Method 1: Try xQTLbiolinks::xQTLdownload_geneMedExp if installed
  if (requireNamespace("xQTLbiolinks", quietly = TRUE)) {
    cat("Attempting xQTLbiolinks::xQTLdownload_geneMedExp()...\n")
    xq_res <- tryCatch(
      xQTLbiolinks::xQTLdownload_geneMedExp(genes = genes_6, geneType = "geneSymbol"),
      error = function(e) {
        cat("  xQTLbiolinks call returned error:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (!is.null(xq_res) && nrow(as.data.frame(xq_res)) > 0) {
      xq_dt <- as.data.table(xq_res)
      cat("  xQTLbiolinks succeeded! Columns:", paste(names(xq_dt), collapse = ", "), "\n")
      # Standardize column names if xQTLbiolinks returns wide or long format
      if ("tissueSiteDetailId" %in% names(xq_dt) && "median" %in% names(xq_dt)) {
        gcol <- intersect(c("geneSymbol", "gene_symbol", "Description"), names(xq_dt))[1]
        tpm_long <- xq_dt[, .(tissue = as.character(tissueSiteDetailId),
                              gene   = as.character(get(gcol)),
                              median_tpm = as.numeric(median))]
      }
    }
  }

  # Method 2: Official GTEx Portal v2 REST API fallback (gtex_v8, GENCODE v26)
  if (is.null(tpm_long) && requireNamespace("jsonlite", quietly = TRUE)) {
    cat("Using official GTEx Portal API v2 (datasetId = gtex_v8) for 54-tissue median TPM...\n")
    api_rows <- list()
    for (gsym in genes_6) {
      ref_url <- paste0("https://gtexportal.org/api/v2/reference/gene?geneId=", gsym, "&gencodeVersion=v26")
      ref_js  <- tryCatch(jsonlite::fromJSON(ref_url), error = function(e) NULL)
      if (is.null(ref_js) || is.null(ref_js$data) || nrow(as.data.frame(ref_js$data)) == 0) {
        cat("  Warning: could not resolve GENCODE v26 ID for", gsym, "\n")
        next
      }
      ref_df <- as.data.frame(ref_js$data)
      exact_i <- which(toupper(ref_df$geneSymbol) == toupper(gsym))
      gcid <- if (length(exact_i) > 0) ref_df$gencodeId[exact_i[1]] else ref_df$gencodeId[1]

      exp_url <- paste0("https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=",
                        gcid, "&datasetId=gtex_v8&itemsPerPage=200")
      exp_js  <- tryCatch(jsonlite::fromJSON(exp_url), error = function(e) NULL)
      if (!is.null(exp_js) && !is.null(exp_js$data) && nrow(as.data.frame(exp_js$data)) > 0) {
        edf <- as.data.table(exp_js$data)
        api_rows[[gsym]] <- edf[, .(tissue = as.character(tissueSiteDetailId),
                                    gene   = gsym,
                                    median_tpm = as.numeric(median))]
      }
    }
    if (length(api_rows) > 0) tpm_long <- rbindlist(api_rows)
  }

  if (!is.null(tpm_long) && nrow(tpm_long) > 0) {
    tpm_wide <- dcast(tpm_long, tissue ~ gene, value.var = "median_tpm", fun.aggregate = mean)
    # Mark pre-specified biological compartments
    tpm_wide[, Compartment_Role := fifelse(
      tissue == "Colon_Transverse", "1_Target_Organ_Primary (Full-thickness incl. mucosa)",
      fifelse(tissue == "Colon_Sigmoid", "2_Target_Organ_Secondary (Muscularis)",
        fifelse(tissue == "Liver", "3_Systemic_Lipid_Synthesis (PUFA/Phospholipid)",
          fifelse(tissue == "Whole_Blood", "4_Circulating_Specificity_Control", "Other_GTEx_Tissue")))
    )]
    if ("FADS1" %in% names(tpm_wide)) {
      setorder(tpm_wide, -FADS1)
      tpm_wide[, FADS1_Rank := seq_len(.N)]
    }
    col_order <- intersect(c("FADS1_Rank", "tissue", "Compartment_Role", genes_6), names(tpm_wide))
    setcolorder(tpm_wide, col_order)
    fwrite(tpm_wide, file.path(CFG$out_dir, "RevAudit_08_GTEx_v8_MultiTissue_MedianTPM_6Genes.csv"))

    cat("\n=== Pre-Specified Biological Compartment Tissues (GTEx v8 Median TPM) ===\n")
    print(tpm_wide[Compartment_Role != "Other_GTEx_Tissue"])
    cat("\n=== Top 15 GTEx v8 Tissues Ranked by FADS1 Median TPM ===\n")
    print(head(tpm_wide, 15))
  } else {
    cat("Warning: Could not retrieve GTEx v8 TPM (check internet access or install 'jsonlite'/'xQTLbiolinks').\n")
  }
}

# ==============================================================================
# EXPORT CONSOLIDATED EXCEL BUNDLE
# ==============================================================================
audit_files <- list(
  PostFADS_R2_MDE    = file.path(CFG$out_dir, "RevAudit_01_PostFADS_R2_F_MDE_Power.csv"),
  FG_DiffPower_35    = file.path(CFG$out_dir, "RevAudit_02_FinnGen_DiffPower_35CRCdiff.csv"),
  AA_SNP_Dissect     = file.path(CFG$out_dir, "RevAudit_03a_Arachidonate_SNP_Dissection.csv"),
  FADS_vs_NonFADS    = file.path(CFG$out_dir, "RevAudit_03b_FADS_vs_NonFADS_Summary.csv"),
  Ratio_Constit_3C   = file.path(CFG$out_dir, "RevAudit_04_Ratio_Constituents_ThreeCohort.csv"),
  DiffRep_3Traits    = file.path(CFG$out_dir, "RevAudit_05a_Three_DiffReplicated_Traits.csv"),
  MVP_Rho0143_Sens   = file.path(CFG$out_dir, "RevAudit_05b_MVP_Diff_Rho0143_Sensitivity.csv"),
  Subsite_PairRho    = file.path(CFG$out_dir, "RevAudit_06a_Subsite_Pairwise_Rho.csv"),
  Subsite_CovAdjHet  = file.path(CFG$out_dir, "RevAudit_06b_Subsite_CovAdjusted_Heterogeneity.csv"),
  Direction_Chain    = file.path(CFG$out_dir, "RevAudit_07_Effect_Direction_Chain_rs1535_rs174546.csv"),
  GTEx_v8_TPM_6Genes = file.path(CFG$out_dir, "RevAudit_08_GTEx_v8_MultiTissue_MedianTPM_6Genes.csv")
)
tabs_4c <- lapply(audit_files[file.exists(unlist(audit_files))], fread)
xlsx_4c <- file.path(CFG$out_dir, "FinnGen_R13_Revision_Audits_and_GTEx_TPM.xlsx")
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(tabs_4c, path = xlsx_4c)
  cat("\n✅ Saved consolidated Excel bundle:", xlsx_4c, "\n")
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tabs_4c, file = xlsx_4c)
  cat("\n✅ Saved consolidated Excel bundle:", xlsx_4c, "\n")
}

cat(sprintf("=== [Step 04c] Completed in %.1f seconds ===\n", (proc.time() - t0)[["elapsed"]]))
