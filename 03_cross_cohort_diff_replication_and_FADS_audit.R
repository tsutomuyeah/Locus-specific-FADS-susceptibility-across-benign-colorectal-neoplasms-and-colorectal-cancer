# ==============================================================================
# 03_cross_cohort_diff_replication_and_FADS_audit.R
# Step 3:
#   (1) Cross-cohort replication of the CRC-Polyp EFFECT DIFFERENCE itself
#       (Delta_beta_MVP vs Delta_beta_FinnGen R13) across all traits & key strata
#   (2) External validation of the Benign/Polyp endpoint (MVP Polyp vs FinnGen R13 Benign)
#   (3) With-FADS vs Post-FADS replication asymmetry, regression slopes & Storey pi_1
#   (4) Ratio numerator / denominator decomposition across MVP, GCST90255675 & FinnGen R13
#   (5) Chr 5 (SLC36A2/3) & Chr 11 (rs1535) sentinel variant lookup in FinnGen R13
# ==============================================================================

source("00_config_and_helpers.R")
cat("=== [Step 03] Starting Cross-Cohort Difference Replication & FADS Audit ===\n")

# 1. Load FinnGen R13 outputs
fg_5e6   <- fread(file.path(CFG$out_dir, "FG_01_Primary_DualOutcome_MR_5e6.csv"))
fg_5e8   <- fread(file.path(CFG$out_dir, "FG_02_Primary_DualOutcome_MR_5e8.csv"))
fg_col   <- fread(file.path(CFG$out_dir, "FG_03_Colon_Sensitivity_MR_5e6.csv"))
fg_adeno <- fread(file.path(CFG$out_dir, "FG_05_Adeno_Sensitivity_MR_5e6.csv"))
iv_list  <- readRDS(file.path(CFG$cache_dir, "finngen_extracted_iv_snps.rds"))

# 2. Load MVP + GCST90255675 tables from Supplementary_Tables_JTM_Final_v3.xlsx
if (!file.exists(CFG$supp_v3_xlsx)) {
  stop("Cannot find ", CFG$supp_v3_xlsx, ". Please place it in working directory or update CFG$supp_v3_xlsx.")
}
s2a <- as.data.table(read_excel(CFG$supp_v3_xlsx, sheet = "Table S2A", skip = 3))
s2a <- s2a[grepl("^GCST", id.exposure)]
s3  <- as.data.table(read_excel(CFG$supp_v3_xlsx, sheet = "Table S3",  skip = 3))
s3  <- s3[grepl("^GCST", id.exposure)]

num_cols_s2a <- c("nsnp_shared", "total_R2", "min_F", "b_crc", "se_crc", "p_crc",
                  "b_polyp", "se_polyp", "p_polyp", "diff_b_summary", "diff_b_snp_ivw",
                  "diff_se_snp_ivw", "diff_p_snp_ivw", "fdr_crc", "fdr_polyp")
for (cc in intersect(num_cols_s2a, names(s2a))) s2a[, (cc) := as.numeric(get(cc))]

num_cols_s3 <- c("diff_fdr_within_crc_nom", "b_ext", "se_ext", "or_ext", "p_ext",
                 "fdr_ext_96", "nsnp_5e8", "or_5e8", "p_5e8", "nsnp_in_FADS",
                 "nsnp_noFADS", "or_noFADS", "p_noFADS", "p_het")
for (cc in intersect(num_cols_s3, names(s3))) s3[, (cc) := as.numeric(get(cc))]

# Rename FinnGen columns cleanly with fg_ prefix before merging
fg_keep <- fg_5e6[, .(
  id.exposure,
  fg_nsnp_5e6      = nsnp_shared,
  fg_R2_5e6        = total_R2,
  fg_minF_5e6      = min_F,
  fg_b_crc         = b_crc,      fg_se_crc    = se_crc,    fg_or_crc    = or_crc,    fg_p_crc    = p_crc,    fg_fdr_crc    = fdr_crc,
  fg_q_p_crc       = q_p_crc,    fg_egger_p_crc = egger_int_p_crc, fg_wm_p_crc = wm_p_crc, fg_steiger_crc = steiger_dir_crc,
  fg_b_benign      = b_benign,   fg_se_benign = se_benign, fg_or_benign = or_benign, fg_p_benign = p_benign, fg_fdr_benign = fdr_benign,
  fg_q_p_benign    = q_p_benign, fg_egger_p_benign = egger_int_p_benign, fg_wm_p_benign = wm_p_benign, fg_steiger_benign = steiger_dir_benign,
  fg_diff_b        = diff_b_snp_ivw, fg_diff_se = diff_se_snp_ivw, fg_diff_p = diff_p_snp_ivw, fg_diff_fdr = fdr_diff,
  fg_nsnp_in_FADS  = nsnp_in_FADS,
  fg_b_crc_noFADS  = b_crc_noFADS,   fg_p_crc_noFADS    = p_crc_noFADS,
  fg_b_benign_noFADS = b_benign_noFADS, fg_p_benign_noFADS = p_benign_noFADS,
  fg_diff_b_noFADS = diff_b_noFADS,  fg_diff_p_noFADS   = diff_p_noFADS
)]

fg8_keep <- fg_5e8[, .(
  id.exposure,
  fg5e8_nsnp     = nsnp_shared,
  fg5e8_b_crc    = b_crc,    fg5e8_or_crc    = or_crc,    fg5e8_p_crc    = p_crc,
  fg5e8_b_benign = b_benign, fg5e8_or_benign = or_benign, fg5e8_p_benign = p_benign,
  fg5e8_diff_b   = diff_b_snp_ivw, fg5e8_diff_p = diff_p_snp_ivw
)]

fg_col_keep <- fg_col[, .(
  id.exposure,
  fg_colon_b_crc    = b_crc,    fg_colon_p_crc    = p_crc,
  fg_colon_b_benign = b_benign, fg_colon_p_benign = p_benign,
  fg_colon_diff_b   = diff_b_snp_ivw, fg_colon_diff_p = diff_p_snp_ivw
)]

fg_adeno_keep <- fg_adeno[, .(
  id.exposure,
  fg_adeno_b_crc = b_crc, fg_adeno_p_crc = p_crc,
  fg_adeno_diff_b = diff_b_snp_ivw, fg_adeno_diff_p = diff_p_snp_ivw
)]

# Master merged dataset across all ~1,352 traits
master <- merge(s2a, fg_keep, by = "id.exposure", all.x = TRUE)
master <- merge(master, fg8_keep, by = "id.exposure", all.x = TRUE)
master <- merge(master, fg_col_keep, by = "id.exposure", all.x = TRUE)
master <- merge(master, fg_adeno_keep, by = "id.exposure", all.x = TRUE)
master <- merge(
  master,
  s3[, .(id.exposure, diff_fdr_within_crc_nom, b_ext, se_ext, or_ext, p_ext, fdr_ext_96,
         nsnp_5e8, or_5e8, p_5e8, mvp_nsnp_in_FADS = nsnp_in_FADS, or_noFADS, p_noFADS, p_het)],
  by = "id.exposure", all.x = TRUE
)

# Simplify stratum label
master[, stratum := fifelse(
  grepl("Shared", Dual_Category), "Shared",
  fifelse(grepl("differentiated", Dual_Category), "CRC_diff",
    fifelse(grepl("Exploratory|exploratory", Dual_Category), "Exploratory", "Not_CRC_nominal"))
)]

# Fixed-effect meta-analysis of the EFFECT DIFFERENCE (Delta_beta_MVP + Delta_beta_FinnGen)
w_m <- 1 / (master$diff_se_snp_ivw^2)
w_f <- 1 / (master$fg_diff_se^2)
master[, diff_b_meta  := (w_m * diff_b_snp_ivw + w_f * fg_diff_b) / (w_m + w_f)]
master[, diff_se_meta := sqrt(1 / (w_m + w_f))]
master[, diff_p_meta  := 2 * pnorm(-abs(diff_b_meta / diff_se_meta))]
master[, diff_q_het   := w_m * (diff_b_snp_ivw - diff_b_meta)^2 + w_f * (fg_diff_b - diff_b_meta)^2]
master[, diff_p_het   := pchisq(diff_q_het, df = 1, lower.tail = FALSE)]
master[, diff_rep_in_FG := (sign(diff_b_snp_ivw) == sign(fg_diff_b)) & (fg_diff_p < 0.05)]

fwrite(master, file.path(CFG$out_dir, "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv"))

# ------------------------------------------------------------------------------
# TEST 1: CROSS-COHORT REPLICATION SUMMARY (CRC, BENIGN/POLYP, AND DELTA_BETA!)
# ------------------------------------------------------------------------------
sub_96  <- master[stratum != "Not_CRC_nominal"]
sub_sh  <- master[stratum == "Shared"]
sub_df  <- master[stratum == "CRC_diff"]
sub_ex  <- master[stratum == "Exploratory"]
sub_pol <- master[p_polyp < 0.05]
sub_pol_fdr <- master[fdr_polyp < 0.05]

summary_rows <- list(
  cbind(Analysis = "CRC effect: All 1,352 (MVP -> FinnGen R13 5e-6)",
        calc_slope_stats(master$b_crc, master$fg_b_crc, master$fg_p_crc)),
  cbind(Analysis = "CRC effect: 96 MVP CRC-nom (MVP -> FinnGen R13 5e-6)",
        calc_slope_stats(sub_96$b_crc, sub_96$fg_b_crc, sub_96$fg_p_crc)),
  cbind(Analysis = "CRC effect: 96 MVP CRC-nom POST-FADS (MVP -> FinnGen R13)",
        calc_slope_stats(sub_96$b_crc, sub_96$fg_b_crc_noFADS, sub_96$fg_p_crc_noFADS)),
  cbind(Analysis = "CRC effect: 36 Shared (MVP -> FinnGen R13 5e-6)",
        calc_slope_stats(sub_sh$b_crc, sub_sh$fg_b_crc, sub_sh$fg_p_crc)),
  cbind(Analysis = "CRC effect: 36 Shared POST-FADS (MVP -> FinnGen R13)",
        calc_slope_stats(sub_sh$b_crc, sub_sh$fg_b_crc_noFADS, sub_sh$fg_p_crc_noFADS)),
  cbind(Analysis = "CRC effect: 35 CRC-diff (MVP -> FinnGen R13 5e-6)",
        calc_slope_stats(sub_df$b_crc, sub_df$fg_b_crc, sub_df$fg_p_crc)),
  cbind(Analysis = "Benign/Polyp effect: All 1,352 (MVP Polyp -> FinnGen Benign 5e-6)",
        calc_slope_stats(master$b_polyp, master$fg_b_benign, master$fg_p_benign)),
  cbind(Analysis = "Benign/Polyp effect: 136 MVP Polyp-nom -> FinnGen Benign 5e-6",
        calc_slope_stats(sub_pol$b_polyp, sub_pol$fg_b_benign, sub_pol$fg_p_benign)),
  cbind(Analysis = "Benign/Polyp effect: 33 MVP Polyp-FDR<0.05 -> FinnGen Benign 5e-6",
        calc_slope_stats(sub_pol_fdr$b_polyp, sub_pol_fdr$fg_b_benign, sub_pol_fdr$fg_p_benign)),
  cbind(Analysis = "Benign/Polyp effect: 33 MVP Polyp-FDR<0.05 POST-FADS -> FinnGen Benign",
        calc_slope_stats(sub_pol_fdr$b_polyp, sub_pol_fdr$fg_b_benign_noFADS, sub_pol_fdr$fg_p_benign_noFADS)),
  cbind(Analysis = "EFFECT DIFFERENCE (Delta_beta): All 1,352 (MVP -> FinnGen R13 5e-6)",
        calc_slope_stats(master$diff_b_snp_ivw, master$fg_diff_b, master$fg_diff_p)),
  cbind(Analysis = "EFFECT DIFFERENCE (Delta_beta): 96 MVP CRC-nom (MVP -> FinnGen R13)",
        calc_slope_stats(sub_96$diff_b_snp_ivw, sub_96$fg_diff_b, sub_96$fg_diff_p)),
  cbind(Analysis = "EFFECT DIFFERENCE (Delta_beta): 35 CRC-diff (MVP -> FinnGen R13)",
        calc_slope_stats(sub_df$diff_b_snp_ivw, sub_df$fg_diff_b, sub_df$fg_diff_p)),
  cbind(Analysis = "EFFECT DIFFERENCE (Delta_beta): 35 CRC-diff (MVP -> FinnGen Pure-Colon)",
        calc_slope_stats(sub_df$diff_b_snp_ivw, sub_df$fg_colon_diff_b, sub_df$fg_colon_diff_p)),
  cbind(Analysis = "EFFECT DIFFERENCE (Delta_beta): 35 CRC-diff (MVP -> FinnGen 5e-8)",
        calc_slope_stats(sub_df$diff_b_snp_ivw, sub_df$fg5e8_diff_b, sub_df$fg5e8_diff_p))
)
summary_dt <- rbindlist(summary_rows, fill = TRUE)
fwrite(summary_dt, file.path(CFG$out_dir, "CrossCohort_02_Slopes_Pi1_and_DiffReplication.csv"))

cat("\n=== Cross-Cohort Slopes, Correlations & Storey pi_1 ===\n")
print(summary_dt)

# ------------------------------------------------------------------------------
# TEST 2: KEY TRAITS SPOTLIGHT (4 MVP FDR-diff + 4 GCST-replicated CRC-diff + Top Shared/FADS-indep)
# ------------------------------------------------------------------------------
spotlight_ids <- c(
  # Top Shared & FADS-independent ether-GPCs
  "GCST90200740", "GCST90200979", "GCST90200692", "GCST90199995",
  "GCST90200052", "GCST90199899",
  # 4 GCST-replicated CRC-diff
  "GCST90200232", "GCST90200899", "GCST90200529", "GCST90200423",
  # 4 MVP FDR-significant diff traits
  "GCST90199782", "GCST90200825", "GCST90199987", "GCST90200218"
)
spot_dt <- master[id.exposure %chin% spotlight_ids, .(
  id.exposure, Metabolite_Trait, stratum,
  mvp_b_crc = b_crc, mvp_p_crc = p_crc, mvp_b_polyp = b_polyp, mvp_p_polyp = p_polyp,
  mvp_diff_b = diff_b_snp_ivw, mvp_diff_p = diff_p_snp_ivw, mvp_diff_fdr = diff_fdr_within_crc_nom,
  gcst_b_ext = b_ext, gcst_p_ext = p_ext,
  fg_b_crc, fg_p_crc, fg_b_benign, fg_p_benign,
  fg_diff_b, fg_diff_p, diff_rep_in_FG, diff_b_meta, diff_p_meta, diff_p_het,
  fg5e8_nsnp, fg5e8_b_crc, fg5e8_p_crc, fg5e8_b_benign, fg5e8_p_benign, fg5e8_diff_p,
  fg_colon_diff_b, fg_colon_diff_p, fg_adeno_p_crc
)]
spot_dt <- spot_dt[match(spotlight_ids, id.exposure)]
fwrite(spot_dt, file.path(CFG$out_dir, "CrossCohort_03_KeyTraits_DiffReplication_Spotlight.csv"))

cat("\n=== Spotlight: Do MVP CRC-diff & FDR-diff Traits Replicate Their Difference in FinnGen R13? ===\n")
print(spot_dt[, .(id.exposure, stratum, mvp_diff_b = round(mvp_diff_b, 3), mvp_diff_p = signif(mvp_diff_p, 2),
                  fg_b_crc = round(fg_b_crc, 3), fg_p_crc = signif(fg_p_crc, 2),
                  fg_b_benign = round(fg_b_benign, 3), fg_p_benign = signif(fg_p_benign, 2),
                  fg_diff_b = round(fg_diff_b, 3), fg_diff_p = signif(fg_diff_p, 2), diff_rep_in_FG)])

# ------------------------------------------------------------------------------
# TEST 3: WITH-FADS vs POST-FADS REPLICATION TABLE (IN FINNGEN R13)
# ------------------------------------------------------------------------------
sub_96[, fg_crc_rep_withFADS := (sign(b_crc) == sign(fg_b_crc)) & (fg_p_crc < 0.05)]
sub_96[, fg_crc_rep_postFADS := (sign(b_crc) == sign(fg_b_crc_noFADS)) & (fg_p_crc_noFADS < 0.05)]
sub_96[, fg_ben_rep_withFADS := (sign(b_polyp) == sign(fg_b_benign)) & (fg_p_benign < 0.05)]
sub_96[, fg_ben_rep_postFADS := (sign(b_polyp) == sign(fg_b_benign_noFADS)) & (fg_p_benign_noFADS < 0.05)]

fads_audit <- sub_96[, .(
  n_traits          = .N,
  n_with_FADS_IV    = sum(fg_nsnp_in_FADS > 0, na.rm = TRUE),
  FG_CRC_rep_all    = sum(fg_crc_rep_withFADS, na.rm = TRUE),
  FG_CRC_rep_noFADS = sum(fg_crc_rep_postFADS, na.rm = TRUE),
  FG_Ben_rep_all    = sum(fg_ben_rep_withFADS, na.rm = TRUE),
  FG_Ben_rep_noFADS = sum(fg_ben_rep_postFADS, na.rm = TRUE),
  FG_Diff_rep_all   = sum(diff_rep_in_FG, na.rm = TRUE)
), by = stratum]
fwrite(fads_audit, file.path(CFG$out_dir, "CrossCohort_04_FADS_vs_PostFADS_Audit.csv"))
cat("\n=== FinnGen R13 Replication Audit: With-FADS vs Post-FADS ===\n")
print(fads_audit)

# ------------------------------------------------------------------------------
# TEST 4: RATIO NUMERATOR / DENOMINATOR DECOMPOSITION
# ------------------------------------------------------------------------------
decomp_rows <- list()
for (i in seq_len(nrow(RATIO_DECOMP_MAP))) {
  rm_i <- RATIO_DECOMP_MAP[i]
  roles <- list(
    list(role = "Ratio",       id = rm_i$ratio_id, lbl = rm_i$ratio_label),
    list(role = "Numerator",   id = rm_i$num_id,   lbl = rm_i$num_label),
    list(role = "Denominator", id = rm_i$den_id,   lbl = rm_i$den_label)
  )
  for (rl in roles) {
    m_row <- master[id.exposure == rl$id]
    if (nrow(m_row) == 1L) {
      decomp_rows[[length(decomp_rows) + 1L]] <- data.table(
        Ratio_Group = rm_i$ratio_label,
        Component   = rl$role,
        id.exposure = rl$id,
        Trait_Name  = m_row$Metabolite_Trait,
        MVP_nsnp    = m_row$nsnp_shared,
        MVP_CRC_OR  = exp(m_row$b_crc),   MVP_CRC_P   = m_row$p_crc,
        MVP_Polyp_OR = exp(m_row$b_polyp), MVP_Polyp_P = m_row$p_polyp,
        MVP_Diff_P  = m_row$diff_p_snp_ivw,
        GCST_CRC_OR = m_row$or_ext,       GCST_CRC_P  = m_row$p_ext,
        FG_CRC_OR   = m_row$fg_or_crc,    FG_CRC_P    = m_row$fg_p_crc,
        FG_Ben_OR   = m_row$fg_or_benign, FG_Ben_P    = m_row$fg_p_benign,
        FG_Diff_P   = m_row$fg_diff_p,
        FG_nsnp_FADS = m_row$fg_nsnp_in_FADS
      )
    }
  }
}
decomp_dt <- rbindlist(decomp_rows)
fwrite(decomp_dt, file.path(CFG$out_dir, "CrossCohort_05_Ratio_Numerator_Denominator_Decomposition.csv"))
cat("\n=== Ratio Numerator / Denominator Decomposition ===\n")
print(decomp_dt[, .(Ratio_Group, Component, id.exposure,
                    MVP_CRC_OR = round(MVP_CRC_OR, 3), MVP_CRC_P = signif(MVP_CRC_P, 2),
                    MVP_Pol_OR = round(MVP_Polyp_OR, 3), MVP_Pol_P = signif(MVP_Polyp_P, 2),
                    FG_CRC_OR  = round(FG_CRC_OR, 3),  FG_CRC_P  = signif(FG_CRC_P, 2),
                    FG_Ben_OR  = round(FG_Ben_OR, 3),  FG_Ben_P  = signif(FG_Ben_P, 2))])

# ------------------------------------------------------------------------------
# TEST 5: SENTINEL SNP LOOKUP (Chr 11 rs1535 & Chr 5 SLC36A2/3) IN FINNGEN R13
# ------------------------------------------------------------------------------
sent_rows <- list()
for (ep_code in names(iv_list)) {
  sub_s <- iv_list[[ep_code]][SNP %chin% SENTINEL_SNPS]
  if (nrow(sub_s) > 0) {
    sub_s[, endpoint := ep_code]
    sent_rows[[ep_code]] <- sub_s[, .(endpoint, SNP, chrom, pos, ref, alt, af_alt, beta, sebeta, pval, nearest_genes)]
  }
}
sent_dt <- rbindlist(sent_rows, use.names = TRUE)
sent_dt[, OR := exp(beta)]
sent_dt[, OR_LCI := exp(beta - 1.959964 * sebeta)]
sent_dt[, OR_UCI := exp(beta + 1.959964 * sebeta)]
fwrite(sent_dt, file.path(CFG$out_dir, "CrossCohort_06_Sentinel_SNPs_FinnGenR13_Lookup.csv"))

cat("\n=== Sentinel Variant Lookup (rs1535 & Chr 5 SLC36A2/3) in FinnGen R13 Primary Endpoints ===\n")
print(sent_dt[endpoint %chin% c("C3_COLORECTAL", "C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON"),
              .(endpoint, SNP, ref, alt, af_alt = round(af_alt, 4), OR = round(OR, 4), pval = signif(pval, 3))])

cat("=== [Step 03] Completed ===\n")
