# ==============================================================================
# 02_finngen_dual_outcome_MR.R
# Step 2:
#   Run full metabolome-wide harmonized dual-outcome MR in FinnGen R13:
#   (1) Primary pair: C3_COLORECTAL vs CD2_BENIGN_COLORECANI at P < 5e-6 AND P < 5e-8
#   (2) Pure-Colon sensitivity: C3_COLON_WIDE vs CD2_BENIGN_COLON (5e-6 & 5e-8)
#   (3) Pure-Adenocarcinoma sensitivity: C3_COLORECTAL_ADENO vs CD2_BENIGN_COLORECANI (5e-6 & 5e-8)
#   Includes full MR diagnostics: R2, min/mean F, Cochran's Q, Weighted Median,
#   MR-Egger intercept, Steiger directionality, optional MR-PRESSO, overlap-adjusted
#   SNP-level difference test, and Chr 11 FADS leave-region-out sensitivity.
# ==============================================================================

source("00_config_and_helpers.R")
t_start <- proc.time()
cat("=== [Step 02] Starting FinnGen R13 Dual-Outcome MR (5e-6 & 5e-8) ===\n")

cache_exp <- readRDS(file.path(CFG$cache_dir, "exposure_annotated_grch38.rds"))
iv_list   <- readRDS(file.path(CFG$cache_dir, "finngen_extracted_iv_snps.rds"))
rho_dt    <- fread(file.path(CFG$cache_dir, "finngen_rho_summary.csv"))

exp_annot <- cache_exp$exp_annot
id_dt     <- cache_exp$id_dt
fads_snps <- cache_exp$fads_snps

# Identify the 96 MVP CRC-nominal discovery IDs (so MR-PRESSO runs focused on discovery + top FG traits)
mvp_96_ids <- character(0)
if (file.exists(CFG$supp_v3_xlsx)) {
  s2b_tmp <- as.data.table(read_excel(CFG$supp_v3_xlsx, sheet = "Table S2B", skip = 3))
  mvp_96_ids <- unique(s2b_tmp[grepl("^GCST", id.exposure), id.exposure])
  cat(sprintf("Loaded %d MVP CRC-nominal discovery IDs for targeted MR-PRESSO.\n", length(mvp_96_ids)))
}

# Helper to run dual-outcome MR across all traits for one endpoint pair & p-value cutoff
run_pair_mr <- function(pair_name, crc_code, benign_code, p_cut, trait_subset = NULL,
                        presso_ids = character(0)) {
  target_pair <- pair_name
  rho_val <- rho_dt[pair_name == target_pair, rho_hat][1]
  if (is.na(rho_val)) rho_val <- rho_dt[outcome_crc == crc_code & outcome_benign == benign_code, rho_hat][1]

  ep1 <- FG_ENDPOINTS[code == crc_code]
  ep2 <- FG_ENDPOINTS[code == benign_code]

  out1_df <- format_fg_as_outcome(iv_list[[crc_code]],    crc_code,    ep1$ncase, ep1$ncontrol)
  out2_df <- format_fg_as_outcome(iv_list[[benign_code]], benign_code, ep2$ncase, ep2$ncontrol)

  exp_use <- exp_annot[pval.exposure < p_cut]
  if (!is.null(trait_subset)) exp_use <- exp_use[id.exposure %chin% trait_subset]

  exp_df_all <- as.data.frame(exp_use)
  split_exp  <- split(exp_df_all, exp_df_all$id.exposure)
  ids        <- names(split_exp)

  cat(sprintf("  Running %s (%s vs %s) at P < %.0e across %d traits (rho_hat = %.4f)...\n",
              pair_name, crc_code, benign_code, p_cut, length(ids), rho_val))

  res_list <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    tid <- ids[k]
    do_pr <- CFG$run_mrpresso && (tid %chin% presso_ids)
    res_list[[k]] <- run_dual_trait_mr(
      exp_sub   = split_exp[[k]],
      out1_df   = out1_df,
      out2_df   = out2_df,
      rho_hat   = rho_val,
      ncase1    = ep1$ncase, nctrl1 = ep1$ncontrol, prev1 = ep1$prev,
      ncase2    = ep2$ncase, nctrl2 = ep2$ncontrol, prev2 = ep2$prev,
      fads_snps = fads_snps,
      do_presso = do_pr,
      presso_nb = CFG$mrpresso_nb
    )
    if (k %% 250 == 0 || k == length(ids)) {
      cat(sprintf("    Progress: %d / %d traits\n", k, length(ids)))
    }
  }

  out_dt <- rbindlist(res_list, use.names = TRUE, fill = TRUE)
  out_dt <- merge(id_dt, out_dt, by = "id.exposure", all.y = TRUE)

  # Multiple testing (BH-FDR across all harmonized traits)
  out_dt[, fdr_crc    := p.adjust(p_crc, method = "BH")]
  out_dt[, fdr_benign := p.adjust(p_benign, method = "BH")]
  out_dt[, fdr_diff   := p.adjust(diff_p_snp_ivw, method = "BH")]
  out_dt[, direction_concordant := (sign(b_crc) == sign(b_benign))]

  # Stratify in FinnGen using exact same sequential criteria (for transparent comparison)
  out_dt[, FG_Category := fifelse(
    p_crc >= 0.05, "Not_CRC_nominal",
    fifelse(p_benign < 0.05 & direction_concordant, "Shared (CRC & Benign)",
      fifelse(p_benign >= 0.05 & diff_p_snp_ivw < 0.05, "CRC-differentiated (P_diff < 0.05)",
              "CRC-nominal exploratory (P_diff >= 0.05)"))
  )]

  setorder(out_dt, p_crc)
  out_dt
}

# 1. Primary FinnGen R13 Pair: C3_COLORECTAL vs CD2_BENIGN_COLORECANI (ALL ~1,352 traits)
fg_prim_5e6 <- run_pair_mr("Primary_CRC_vs_Benign", "C3_COLORECTAL", "CD2_BENIGN_COLORECANI",
                           p_cut = 5e-6, presso_ids = mvp_96_ids)
fwrite(fg_prim_5e6, file.path(CFG$out_dir, "FG_01_Primary_DualOutcome_MR_5e6.csv"))

fg_prim_5e8 <- run_pair_mr("Primary_CRC_vs_Benign", "C3_COLORECTAL", "CD2_BENIGN_COLORECANI",
                           p_cut = 5e-8, presso_ids = mvp_96_ids)
fwrite(fg_prim_5e8, file.path(CFG$out_dir, "FG_02_Primary_DualOutcome_MR_5e8.csv"))

# Also run MR-PRESSO on any NEW FinnGen-primary FDR<0.05 traits not in mvp_96_ids (already fast)
# 2. Pure-Colon Sensitivity Pair: C3_COLON_WIDE vs CD2_BENIGN_COLON
fg_colon_5e6 <- run_pair_mr("Colon_CRC_vs_BenignColon", "C3_COLON_WIDE", "CD2_BENIGN_COLON",
                            p_cut = 5e-6, presso_ids = character(0))
fwrite(fg_colon_5e6, file.path(CFG$out_dir, "FG_03_Colon_Sensitivity_MR_5e6.csv"))

fg_colon_5e8 <- run_pair_mr("Colon_CRC_vs_BenignColon", "C3_COLON_WIDE", "CD2_BENIGN_COLON",
                            p_cut = 5e-8, presso_ids = character(0))
fwrite(fg_colon_5e8, file.path(CFG$out_dir, "FG_04_Colon_Sensitivity_MR_5e8.csv"))

# 3. Pure-Adenocarcinoma Sensitivity Pair: C3_COLORECTAL_ADENO vs CD2_BENIGN_COLORECANI
fg_adeno_5e6 <- run_pair_mr("Adeno_CRC_vs_Benign", "C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI",
                            p_cut = 5e-6, presso_ids = character(0))
fwrite(fg_adeno_5e6, file.path(CFG$out_dir, "FG_05_Adeno_Sensitivity_MR_5e6.csv"))

fg_adeno_5e8 <- run_pair_mr("Adeno_CRC_vs_Benign", "C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI",
                            p_cut = 5e-8, presso_ids = character(0))
fwrite(fg_adeno_5e8, file.path(CFG$out_dir, "FG_06_Adeno_Sensitivity_MR_5e8.csv"))

# Print quick overview
cat("\n--- Quick Summary: FinnGen R13 Primary (C3_COLORECTAL vs CD2_BENIGN_COLORECANI) ---\n")
cat(sprintf("  5e-6: %d traits harmonized | CRC P<0.05: %d (FDR<0.05: %d) | Benign P<0.05: %d (FDR<0.05: %d) | Diff P<0.05: %d (FDR<0.05: %d)\n",
            nrow(fg_prim_5e6), sum(fg_prim_5e6$p_crc < 0.05), sum(fg_prim_5e6$fdr_crc < 0.05),
            sum(fg_prim_5e6$p_benign < 0.05), sum(fg_prim_5e6$fdr_benign < 0.05),
            sum(fg_prim_5e6$diff_p_snp_ivw < 0.05), sum(fg_prim_5e6$fdr_diff < 0.05)))
cat(sprintf("  5e-8: %d traits harmonized | CRC P<0.05: %d (FDR<0.05: %d) | Benign P<0.05: %d (FDR<0.05: %d) | Diff P<0.05: %d (FDR<0.05: %d)\n",
            nrow(fg_prim_5e8), sum(fg_prim_5e8$p_crc < 0.05), sum(fg_prim_5e8$fdr_crc < 0.05),
            sum(fg_prim_5e8$p_benign < 0.05), sum(fg_prim_5e8$fdr_benign < 0.05),
            sum(fg_prim_5e8$diff_p_snp_ivw < 0.05), sum(fg_prim_5e8$fdr_diff < 0.05)))

elapsed <- (proc.time() - t_start)[["elapsed"]]
cat(sprintf("=== [Step 02] Completed in %.1f seconds ===\n", elapsed))
