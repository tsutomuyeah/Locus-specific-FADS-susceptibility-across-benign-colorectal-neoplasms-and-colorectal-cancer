# ==============================================================================
# 08b_ST000284_upgraded_bootstrap_stage_TOST.R
# Reproduces upgraded ST000284 clinical serum analyses (Tables S9-S12) from 08a:
#   - Table S9  (Direct_Contrast_and_TOST): Direct contrast (C - 2P + H) & P-H TOST
#   - Table S10 (Global_Bootstrap_Perm): Subject-level stratified bootstrap (B = 2,000)
#                and fixed-Polyp H <-> C permutation (B = 2,000) on unbiased signal
#                energy E[beta^2 - SE^2] (All CRC and non-metastatic Stage I-III)
#   - Table S11 (Stage_Stratified_113): Stage I/II, III, I-III, IV vs Polyp & trend
#   - Table S12 (Modules_and_Ratios): 4 pathway modules + Cit/Orn & Glu/Gln ratios
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

set.seed(20260401)
B_BOOT <- 2000L
B_PERM <- 2000L

find_first <- function(cands) { hit <- cands[file.exists(cands)]; if (length(hit) > 0) hit[1] else NA_character_ }
p_log2 <- find_first(c("ST000284_outputs/ST000284_subject_level_log2_data.csv", "ST000284_subject_level_log2_data.csv"))
p_mod  <- find_first(c("ST000284_outputs/ST000284_subject_module_scores.csv",  "ST000284_subject_module_scores.csv"))
if (is.na(p_log2) || is.na(p_mod)) stop("Run 08a_ST000284_preprocess_and_primary.R first.")

dat_all <- fread(p_log2, check.names = FALSE)
mod_all <- fread(p_mod,  check.names = FALSE)

# Primary complete-case cohort (N = 222: excludes 2 smoking-discordant CRC IDs)
dat <- dat_all[!is.na(age) & !is.na(sex) & !is.na(smoking) & !is.na(alcohol)]
dat[, group   := factor(group,   levels = c("H", "P", "C"))]
dat[, sex     := factor(sex,     levels = c("F", "M"))]
dat[, smoking := factor(smoking, levels = c("Non-smoker", "Some days", "Everyday"))]
dat[, alcohol := factor(alcohol, levels = c("No alcohol", "Sometimes", "At least 1 drink/day"))]

bmi_idx  <- which(names(dat) == "bmi")
met_cols <- names(dat)[(bmi_idx + 1L):ncol(dat)]
stopifnot(length(met_cols) == 113L)

dat[, stage_grp := fifelse(
  group != "C", as.character(group),
  fifelse(grepl("IV|4", stage, ignore.case = TRUE), "S4",
    fifelse(grepl("III|3", stage, ignore.case = TRUE), "S3", "S12"))
)]
dat[, stage_num := fifelse(stage_grp == "S12", 1, fifelse(stage_grp == "S3", 2, fifelse(stage_grp == "S4", 3, NA_real_)))]

fit_contrast_ols <- function(y, X, c_vec) {
  ok <- is.finite(y)
  y_ok <- y[ok]; X_ok <- X[ok, , drop = FALSE]
  fit <- lm.fit(X_ok, y_ok)
  rk <- fit$rank; df <- length(y_ok) - rk
  s2 <- sum(fit$residuals^2) / df
  cov_b <- s2 * chol2inv(qr.R(fit$qr)[1:rk, 1:rk, drop = FALSE])
  est   <- sum(c_vec * fit$coefficients[1:rk])
  se    <- sqrt(as.numeric(t(c_vec) %*% cov_b %*% c_vec))
  pval  <- 2 * pt(-abs(est / se), df = df)
  tcrit <- qt(0.975, df = df)
  list(n = length(y_ok), df = df, est = est, se = se, lci = est - tcrit * se, uci = est + tcrit * se, p = pval)
}

X_main <- model.matrix(~ group + age + sex + smoking + alcohol, data = dat)
k_p <- ncol(X_main)
c_PH   <- rep(0, k_p); c_PH[which(colnames(X_main) == "groupP")] <- 1
c_CH   <- rep(0, k_p); c_CH[which(colnames(X_main) == "groupC")] <- 1
c_CP   <- rep(0, k_p); c_CP[which(colnames(X_main) == "groupC")] <- 1; c_CP[which(colnames(X_main) == "groupP")] <- -1
c_DIFF <- rep(0, k_p); c_DIFF[which(colnames(X_main) == "groupC")] <- 1; c_DIFF[which(colnames(X_main) == "groupP")] <- -2

# 1. Table S9: Direct Contrast & TOST
res_s9 <- rbindlist(lapply(met_cols, function(m) {
  y <- as.numeric(dat[[m]])
  r_cp <- fit_contrast_ols(y, X_main, c_CP)
  r_ph <- fit_contrast_ols(y, X_main, c_PH)
  r_ch <- fit_contrast_ols(y, X_main, c_CH)
  r_df <- fit_contrast_ols(y, X_main, c_DIFF)
  tost_p <- function(delta) {
    p1 <- pt((r_ph$est + delta) / r_ph$se, df = r_ph$df, lower.tail = FALSE)
    p2 <- pt((r_ph$est - delta) / r_ph$se, df = r_ph$df, lower.tail = TRUE)
    max(p1, p2)
  }
  data.table(
    Metabolite = m, n_used = r_cp$n, df = r_cp$df,
    Beta_CP = r_cp$est, SE_CP = r_cp$se, CI_low_CP = r_cp$lci, CI_high_CP = r_cp$uci, P_CP = r_cp$p,
    Beta_PH = r_ph$est, SE_PH = r_ph$se, CI_low_PH = r_ph$lci, CI_high_PH = r_ph$uci, P_PH = r_ph$p,
    Beta_CH = r_ch$est, SE_CH = r_ch$se, P_CH = r_ch$p,
    Diff_CP_minus_PH = r_df$est, SE_Diff = r_df$se, CI_low_Diff = r_df$lci, CI_high_Diff = r_df$uci, P_Diff = r_df$p,
    PH_TOST_P_0.20 = tost_p(0.20), PH_TOST_P_0.25 = tost_p(0.25),
    PH_TOST_P_0.30 = tost_p(0.30), PH_TOST_P_0.50 = tost_p(0.50)
  )
}))
res_s9[, `:=`(
  FDR_CP = p.adjust(P_CP, "BH"), FDR_PH = p.adjust(P_PH, "BH"),
  FDR_CH = p.adjust(P_CH, "BH"), FDR_Diff = p.adjust(P_Diff, "BH"),
  PH_TOST_FDR_0.20 = p.adjust(PH_TOST_P_0.20, "BH"),
  PH_TOST_FDR_0.25 = p.adjust(PH_TOST_P_0.25, "BH"),
  PH_TOST_FDR_0.30 = p.adjust(PH_TOST_P_0.30, "BH"),
  PH_TOST_FDR_0.50 = p.adjust(PH_TOST_P_0.50, "BH")
)]

# 2. Table S10: Subject-Level Stratified Bootstrap & Fixed-Polyp Permutation
Y_mat <- as.matrix(dat[, ..met_cols])

compute_global_metrics <- function(df_sub, Y_sub) {
  Xm <- model.matrix(~ group + age + sex + smoking + alcohol, data = df_sub)
  iP <- which(colnames(Xm) == "groupP"); iC <- which(colnames(Xm) == "groupC")
  b_cp <- se_cp <- b_ph <- se_ph <- numeric(ncol(Y_sub))
  for (j in seq_len(ncol(Y_sub))) {
    y <- Y_sub[, j]; ok <- is.finite(y)
    Xo <- Xm[ok, , drop = FALSE]; yo <- y[ok]
    ft <- lm.fit(Xo, yo); rk <- ft$rank; df <- length(yo) - rk
    s2 <- sum(ft$residuals^2) / df
    cb <- s2 * chol2inv(qr.R(ft$qr)[1:rk, 1:rk, drop = FALSE])
    cf <- ft$coefficients[1:rk]
    b_cp[j]  <- cf[iC] - cf[iP]; se_cp[j] <- sqrt(cb[iC, iC] + cb[iP, iP] - 2 * cb[iC, iP])
    b_ph[j]  <- cf[iP];          se_ph[j] <- sqrt(cb[iP, iP])
  }
  e_cp <- mean(b_cp^2 - se_cp^2); e_ph <- mean(b_ph^2 - se_ph^2)
  c(med_diff = median(abs(b_cp)) - median(abs(b_ph)),
    mean_diff = mean(abs(b_cp)) - mean(abs(b_ph)),
    ene_diff = e_cp - e_ph, ene_cp = e_cp, ene_ph = e_ph,
    prop_gt = mean(abs(b_cp) > abs(b_ph)))
}

run_boot_perm <- function(df_sub, Y_sub, label) {
  obs <- compute_global_metrics(df_sub, Y_sub)
  idx_H <- which(df_sub$group == "H"); idx_P <- which(df_sub$group == "P"); idx_C <- which(df_sub$group == "C")
  boot_m <- matrix(NA_real_, nrow = B_BOOT, ncol = length(obs))
  for (b in seq_len(B_BOOT)) {
    ii <- c(sample(idx_H, length(idx_H), TRUE), sample(idx_P, length(idx_P), TRUE), sample(idx_C, length(idx_C), TRUE))
    boot_m[b, ] <- compute_global_metrics(df_sub[ii], Y_sub[ii, , drop = FALSE])
  }
  perm_m <- matrix(NA_real_, nrow = B_PERM, ncol = 3L)
  idx_HC <- c(idx_H, idx_C); nH <- length(idx_H)
  for (b in seq_len(B_PERM)) {
    df_p <- copy(df_sub); shuf <- sample(idx_HC)
    df_p$group[shuf[1:nH]] <- "H"; df_p$group[shuf[(nH + 1):length(idx_HC)]] <- "C"
    perm_m[b, ] <- compute_global_metrics(df_p, Y_sub)[1:3]
  }
  m_names <- c("Median |Beta_CP| - Median |Beta_PH|", "Mean |Beta_CP| - Mean |Beta_PH|",
               "Unbiased Signal Energy Diff: mean(b_CP^2 - SE_CP^2) - mean(b_PH^2 - SE_PH^2)",
               "Unbiased Signal Energy (C-P): mean(b_CP^2 - SE_CP^2)",
               "Unbiased Signal Energy (P-H): mean(b_PH^2 - SE_PH^2)",
               "Proportion with |Beta_CP| > |Beta_PH|")
  data.table(
    Analysis_Set = label, Metric = m_names, Observed = as.numeric(obs),
    Boot_CI_low  = apply(boot_m, 2, quantile, probs = 0.025, na.rm = TRUE),
    Boot_CI_high = apply(boot_m, 2, quantile, probs = 0.975, na.rm = TRUE),
    Boot_2sided_P = c(sapply(1:3, function(k) 2 * min(mean(boot_m[, k] <= 0), mean(boot_m[, k] >= 0))), rep(NA_real_, 3)),
    Perm_HC_2sided_P = c(sapply(1:3, function(k) (sum(abs(perm_m[, k]) >= abs(obs[k])) + 1) / (B_PERM + 1)), rep(NA_real_, 3))
  )
}

res_s10 <- rbindlist(list(
  run_boot_perm(dat, Y_mat, "All CRC (n=62) vs Polyp (n=76) vs Healthy (n=84)"),
  run_boot_perm(dat[stage_grp != "S4"], Y_mat[dat$stage_grp != "S4", , drop = FALSE],
                "Non-metastatic Stage I-III CRC (n=34) vs Polyp (n=76) vs Healthy (n=84)")
))

# 3. Table S11: Stage-Stratified Models & Within-CRC Linear Trend
dat[, stage_fac := factor(stage_grp, levels = c("P", "H", "S12", "S3", "S4"))]
X_st   <- model.matrix(~ stage_fac + age + sex + smoking + alcohol, data = dat)
dat[, s123_fac := factor(fifelse(stage_grp %chin% c("S12", "S3"), "S123", stage_grp), levels = c("P", "H", "S123", "S4"))]
X_s123 <- model.matrix(~ s123_fac + age + sex + smoking + alcohol, data = dat)
dat_crc <- dat[group == "C"]
X_tr    <- model.matrix(~ stage_num + age + sex + smoking + alcohol, data = dat_crc)

mk_c <- function(X, nm) { v <- rep(0, ncol(X)); v[which(colnames(X) == nm)] <- 1; v }
c_S12 <- mk_c(X_st, "stage_facS12"); c_S3 <- mk_c(X_st, "stage_facS3"); c_S4 <- mk_c(X_st, "stage_facS4")
c_S123 <- mk_c(X_s123, "s123_facS123"); c_TR <- mk_c(X_tr, "stage_num")

res_s11 <- rbindlist(lapply(met_cols, function(m) {
  y <- as.numeric(dat[[m]]); yc <- as.numeric(dat_crc[[m]])
  r12 <- fit_contrast_ols(y, X_st, c_S12); r3 <- fit_contrast_ols(y, X_st, c_S3)
  r123 <- fit_contrast_ols(y, X_s123, c_S123); r4 <- fit_contrast_ols(y, X_st, c_S4)
  rtr <- fit_contrast_ols(yc, X_tr, c_TR)
  data.table(Metabolite = m,
             Beta_S12_vs_P = r12$est, SE_S12 = r12$se, P_S12 = r12$p,
             Beta_S3_vs_P  = r3$est,  SE_S3  = r3$se,  P_S3  = r3$p,
             Beta_S123_vs_P = r123$est, SE_S123 = r123$se, P_S123 = r123$p,
             Beta_S4_vs_P  = r4$est,  SE_S4  = r4$se,  P_S4  = r4$p,
             Beta_CRC_StageTrend = rtr$est, SE_CRC_StageTrend = rtr$se, P_CRC_StageTrend = rtr$p)
}))
res_s11[, `:=`(FDR_S12 = p.adjust(P_S12, "BH"), FDR_S3 = p.adjust(P_S3, "BH"),
               FDR_S123 = p.adjust(P_S123, "BH"), FDR_S4 = p.adjust(P_S4, "BH"),
               FDR_CRC_StageTrend = p.adjust(P_CRC_StageTrend, "BH"))]

# 4. Table S12: Pathway Modules + Cit/Orn & Glu/Gln Ratios
dat_m <- merge(dat, mod_all[, .(patient_id, FADS1_PUFA_score, Gln_handling_score, PAT2_score, TCA_context_score)],
               by = "patient_id", all.x = TRUE, sort = FALSE)
dat_m[, Cit_Orn_log2_ratio := get(grep("^Citrulline", names(dat_m), value = TRUE)[1]) - get(grep("^Ornithine", names(dat_m), value = TRUE)[1])]
dat_m[, Glu_Gln_log2_ratio := get(grep("^Glutamic",   names(dat_m), value = TRUE)[1]) - get(grep("^Glutamine", names(dat_m), value = TRUE)[1])]
dat_m_crc <- dat_m[group == "C"]

feat_info <- data.table(
  Feature_ID  = c("FADS1_PUFA_score", "Gln_handling_score", "PAT2_score", "TCA_context_score", "Cit_Orn_log2_ratio", "Glu_Gln_log2_ratio"),
  Description = c("PUFA precursors module (Linoleic + Linolenic acid)", "Glutamine-handling module (5 metabolites)",
                  "PAT2 substrate module (4 metabolites)", "TCA-context module (7 metabolites)",
                  "Citrulline / Ornithine log2 ratio (MR-matched)", "Glutamic acid / Glutamine log2 ratio")
)
res_s12 <- rbindlist(lapply(seq_len(nrow(feat_info)), function(i) {
  fid <- feat_info$Feature_ID[i]; y <- as.numeric(dat_m[[fid]]); yc <- as.numeric(dat_m_crc[[fid]])
  r_cp <- fit_contrast_ols(y, X_main, c_CP); r_ph <- fit_contrast_ols(y, X_main, c_PH); r_df <- fit_contrast_ols(y, X_main, c_DIFF)
  r_s12 <- fit_contrast_ols(y, X_st, c_S12); r_s3 <- fit_contrast_ols(y, X_st, c_S3)
  r_s123 <- fit_contrast_ols(y, X_s123, c_S123); r_s4 <- fit_contrast_ols(y, X_st, c_S4); r_tr <- fit_contrast_ols(yc, X_tr, c_TR)
  data.table(Feature_ID = fid, Description = feat_info$Description[i],
             Beta_CP = r_cp$est, P_CP = r_cp$p, Beta_PH = r_ph$est, P_PH = r_ph$p,
             Diff_CP_minus_PH = r_df$est, SE_Diff = r_df$se, P_Diff = r_df$p,
             Beta_S12_vs_P = r_s12$est, P_S12 = r_s12$p, Beta_S3_vs_P = r_s3$est, P_S3 = r_s3$p,
             Beta_S123_vs_P = r_s123$est, P_S123 = r_s123$p, Beta_S4_vs_P = r_s4$est, P_S4 = r_s4$p,
             Beta_StageTrend = r_tr$est, P_StageTrend = r_tr$p)
}))

out_dir <- "ST000284_outputs"; dir.create(out_dir, showWarnings = FALSE)
fwrite(res_s9,  file.path(out_dir, "Table_S9_Direct_Contrast_and_TOST.csv"))
fwrite(res_s10, file.path(out_dir, "Table_S10_Global_Bootstrap_Perm.csv"))
fwrite(res_s11, file.path(out_dir, "Table_S11_Stage_Stratified_113.csv"))
fwrite(res_s12, file.path(out_dir, "Table_S12_Modules_and_Ratios.csv"))
cat("Saved upgraded ST000284 tables (S9-S12) to ST000284_outputs/\n")
