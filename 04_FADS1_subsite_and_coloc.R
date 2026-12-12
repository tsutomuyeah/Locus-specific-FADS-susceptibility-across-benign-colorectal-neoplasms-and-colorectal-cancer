# ==============================================================================
# 04_FADS1_subsite_and_coloc.R
# Step 4:
#   (1) Anatomical Subsite Analysis for Chr 11 FADS1 (rs1535) & key FADS1 lipids
#       across FinnGen R13 Benign subsites (Ascending, Transverse, Descending, Sigmoid)
#       and Malignant subsites (Colon vs Rectum), with formal Cochran's Q heterogeneity
#       tests comparing Proximal vs Distal colon!
#   (2) Chr 11 FADS1/2 regional Bayesian colocalization (coloc.abf) directly between
#       FinnGen R13 C3_COLORECTAL and CD2_BENIGN_COLORECANI / CD2_BENIGN_COLON
#       (+ optional coloc.susie if local NYGC LD RDS is provided in CFG$nygc_ld_rds)
# ==============================================================================

source("00_config_and_helpers.R")
cat("=== [Step 04] Starting FADS1 Anatomical Subsite Analysis & Chr 11 Colocalization ===\n")

cache_exp  <- readRDS(file.path(CFG$cache_dir, "exposure_annotated_grch38.rds"))
iv_list    <- readRDS(file.path(CFG$cache_dir, "finngen_extracted_iv_snps.rds"))
chr11_list <- readRDS(file.path(CFG$cache_dir, "finngen_chr11_coloc_regions.rds"))
exp_annot  <- cache_exp$exp_annot
id_dt      <- cache_exp$id_dt

# ------------------------------------------------------------------------------
# 1. SINGLE-VARIANT rs1535 ANATOMICAL SUBSITE COMPARISON (PROXIMAL vs DISTAL)
# ------------------------------------------------------------------------------
subsite_meta <- data.table(
  endpoint = c(
    "CD2_BENIGN_ASCENDING_COLON",
    "CD2_BENIGN_TRANSVERSE_COLON",
    "CD2_BENIGN_DESCENDING_COLON",
    "CD2_BENIGN_SIGMOID_COLON",
    "CD2_BENIGN_COLON",
    "CD2_BENIGN_COLORECANI",
    "C3_COLON_WIDE",
    "C3_RECTUM_WIDE",
    "C3_COLORECTAL_ADENO",
    "C3_COLORECTAL"
  ),
  layer = c(
    "Benign_Subsite", "Benign_Subsite", "Benign_Subsite", "Benign_Subsite",
    "Benign_Overall", "Benign_Overall",
    "Cancer_Subsite", "Cancer_Subsite", "Cancer_Overall", "Cancer_Overall"
  ),
  region = c(
    "Proximal", "Proximal", "Distal", "Distal",
    "All_Colon", "All_Colorectal",
    "Colon", "Rectum", "Colorectal_Adeno", "Colorectal_All"
  )
)

rs1535_rows <- list()
for (i in seq_len(nrow(subsite_meta))) {
  ep <- subsite_meta[i]
  hit <- iv_list[[ep$endpoint]][SNP == "rs1535"]
  if (nrow(hit) == 1L) {
    ep_n <- FG_ENDPOINTS[code == ep$endpoint]
    rs1535_rows[[i]] <- data.table(
      endpoint = ep$endpoint, layer = ep$layer, region = ep$region,
      ncase = ep_n$ncase, ncontrol = ep_n$ncontrol,
      SNP = hit$SNP, ref = hit$ref, alt = hit$alt, af_alt = hit$af_alt,
      beta = hit$beta, se = hit$sebeta,
      OR = exp(hit$beta), OR_LCI = exp(hit$beta - 1.959964 * hit$sebeta),
      OR_UCI = exp(hit$beta + 1.959964 * hit$sebeta),
      pval = hit$pval
    )
  }
}
rs1535_dt <- rbindlist(rs1535_rows)

# Helper: fixed-effect Cochran's Q heterogeneity across a set of betas/SEs
cochran_q_test <- function(b, se) {
  w <- 1 / (se^2)
  b_fe <- sum(w * b) / sum(w)
  se_fe <- sqrt(1 / sum(w))
  Q <- sum(w * (b - b_fe)^2)
  df <- length(b) - 1L
  p_q <- pchisq(Q, df = df, lower.tail = FALSE)
  list(b_fe = b_fe, se_fe = se_fe, Q = Q, df = df, p_het = p_q)
}

# Formal subsite heterogeneity tests for rs1535
ben_4   <- rs1535_dt[layer == "Benign_Subsite"]
ben_prx <- rs1535_dt[layer == "Benign_Subsite" & region == "Proximal"]
ben_dst <- rs1535_dt[layer == "Benign_Subsite" & region == "Distal"]
can_2   <- rs1535_dt[layer == "Cancer_Subsite"]

q_ben4 <- cochran_q_test(ben_4$beta, ben_4$se)
fe_prx <- cochran_q_test(ben_prx$beta, ben_prx$se)
fe_dst <- cochran_q_test(ben_dst$beta, ben_dst$se)
q_prx_vs_dst <- cochran_q_test(c(fe_prx$b_fe, fe_dst$b_fe), c(fe_prx$se_fe, fe_dst$se_fe))
q_can2 <- cochran_q_test(can_2$beta, can_2$se)

het_rs1535 <- data.table(
  Test = c(
    "rs1535 across 4 Benign subsites (Asc/Trans/Desc/Sig)",
    "rs1535 Proximal (Asc+Trans) vs Distal (Desc+Sig) Benign",
    "rs1535 Colon vs Rectum Cancer"
  ),
  Group1_OR = c(exp(q_ben4$b_fe), exp(fe_prx$b_fe), exp(can_2[region == "Colon", beta])),
  Group2_OR = c(NA_real_,         exp(fe_dst$b_fe), exp(can_2[region == "Rectum", beta])),
  Cochran_Q = c(q_ben4$Q,         q_prx_vs_dst$Q,   q_can2$Q),
  df        = c(q_ben4$df,        q_prx_vs_dst$df,  q_can2$df),
  P_het     = c(q_ben4$p_het,     q_prx_vs_dst$p_het, q_can2$p_het)
)

fwrite(rs1535_dt,  file.path(CFG$out_dir, "Subsite_01_rs1535_Across_All_FinnGenR13_Endpoints.csv"))
fwrite(het_rs1535, file.path(CFG$out_dir, "Subsite_02_rs1535_Proximal_vs_Distal_Heterogeneity.csv"))

cat("\n=== rs1535 Effects Across FinnGen R13 Anatomical Subsites ===\n")
print(rs1535_dt[, .(endpoint, region, ncase, OR = round(OR, 4), OR_LCI = round(OR_LCI, 4),
                    OR_UCI = round(OR_UCI, 4), pval = signif(pval, 3))])
cat("\n=== rs1535 Proximal vs Distal Heterogeneity Tests ===\n")
print(het_rs1535)

# ------------------------------------------------------------------------------
# 2. MR OF REPRESENTATIVE FADS1 LIPIDS ACROSS ALL 6 SUBSITES (5e-6 & 5e-8)
# ------------------------------------------------------------------------------
rep_traits <- c("GCST90200740", "GCST90200979", "GCST90200692", "GCST90199995", "GCST90200052")
sub_eps    <- c("CD2_BENIGN_ASCENDING_COLON", "CD2_BENIGN_TRANSVERSE_COLON",
                "CD2_BENIGN_DESCENDING_COLON", "CD2_BENIGN_SIGMOID_COLON",
                "C3_COLON_WIDE", "C3_RECTUM_WIDE")

mr_sub_rows <- list()
for (pcut in c(5e-6, 5e-8)) {
  for (tid in rep_traits) {
    exp_s <- as.data.frame(exp_annot[id.exposure == tid & pval.exposure < pcut])
    if (nrow(exp_s) == 0L) next
    tname <- id_dt[id.exposure == tid, Metabolite_Trait][1]
    for (epc in sub_eps) {
      ep_n <- FG_ENDPOINTS[code == epc]
      out_df <- format_fg_as_outcome(iv_list[[epc]], epc, ep_n$ncase, ep_n$ncontrol)
      h <- suppressMessages(TwoSampleMR::harmonise_data(exp_s, out_df, action = 2))
      h <- h[h$mr_keep, , drop = FALSE]
      if (nrow(h) == 0L) next
      ivw <- run_ivw_or_wald(h$beta.exposure, h$beta.outcome, h$se.exposure, h$se.outcome)
      mr_sub_rows[[length(mr_sub_rows) + 1L]] <- data.table(
        p_threshold = sprintf("%.0e", pcut),
        id.exposure = tid,
        Metabolite_Trait = tname,
        endpoint = epc,
        region = subsite_meta[endpoint == epc, region],
        nsnp = ivw$nsnp,
        b = ivw$b, se = ivw$se,
        OR = exp(ivw$b), OR_LCI = exp(ivw$b - 1.959964 * ivw$se), OR_UCI = exp(ivw$b + 1.959964 * ivw$se),
        pval = ivw$p
      )
    }
  }
}
mr_sub_dt <- rbindlist(mr_sub_rows)
fwrite(mr_sub_dt, file.path(CFG$out_dir, "Subsite_03_FADS1_Lipids_MR_Across_Subsites.csv"))

# Cochran's Q across Proximal vs Distal benign subsites & Colon vs Rectum per trait (at 5e-6)
het_mr_rows <- list()
for (tid in rep_traits) {
  s5 <- mr_sub_dt[p_threshold == "5e-06" & id.exposure == tid]
  if (nrow(s5) < 6L) next
  prx <- s5[region == "Proximal"]; dst <- s5[region == "Distal"]
  c_s <- s5[region == "Colon"];    r_s <- s5[region == "Rectum"]
  fe_p <- cochran_q_test(prx$b, prx$se)
  fe_d <- cochran_q_test(dst$b, dst$se)
  q_pd <- cochran_q_test(c(fe_p$b_fe, fe_d$b_fe), c(fe_p$se_fe, fe_d$se_fe))
  q_cr <- cochran_q_test(c(c_s$b, r_s$b), c(c_s$se, r_s$se))
  het_mr_rows[[length(het_mr_rows) + 1L]] <- data.table(
    id.exposure = tid, Metabolite_Trait = s5$Metabolite_Trait[1],
    Proximal_Benign_OR = exp(fe_p$b_fe), Distal_Benign_OR = exp(fe_d$b_fe),
    Benign_Prox_vs_Dist_Phet = q_pd$p_het,
    Colon_CRC_OR = exp(c_s$b), Rectum_CRC_OR = exp(r_s$b),
    Cancer_Colon_vs_Rectum_Phet = q_cr$p_het
  )
}
het_mr_dt <- rbindlist(het_mr_rows)
fwrite(het_mr_dt, file.path(CFG$out_dir, "Subsite_04_FADS1_Lipids_Subsite_Heterogeneity.csv"))
cat("\n=== Representative FADS1 Lipids: Proximal vs Distal Benign & Colon vs Rectum Cancer ===\n")
print(het_mr_dt)

# ------------------------------------------------------------------------------
# 3. CHR 11 FADS1/2 COLOCALIZATION DIRECTLY WITHIN FINNGEN R13 (coloc.abf)
# ------------------------------------------------------------------------------
if (requireNamespace("coloc", quietly = TRUE)) {
  run_cc_coloc_abf <- function(dt1, ep1_code, dt2, ep2_code) {
    ep1 <- FG_ENDPOINTS[code == ep1_code]
    ep2 <- FG_ENDPOINTS[code == ep2_code]
    d1 <- dt1[is.finite(beta) & is.finite(sebeta) & sebeta > 0 & is.finite(af_alt) & af_alt > 0.005 & af_alt < 0.995]
    d2 <- dt2[is.finite(beta) & is.finite(sebeta) & sebeta > 0 & is.finite(af_alt) & af_alt > 0.005 & af_alt < 0.995]
    d1[, snp_key := paste(chrom, pos, ref, alt, sep = ":")]
    d2[, snp_key := paste(chrom, pos, ref, alt, sep = ":")]
    d1 <- d1[!duplicated(snp_key)]; d2 <- d2[!duplicated(snp_key)]
    m <- merge(d1[, .(snp_key, beta1 = beta, var1 = sebeta^2, maf1 = pmin(af_alt, 1 - af_alt))],
               d2[, .(snp_key, beta2 = beta, var2 = sebeta^2, maf2 = pmin(af_alt, 1 - af_alt))],
               by = "snp_key")
    res_p <- list()
    for (p12v in c(1e-6, 1e-5, 1e-4)) {
      ca <- suppressWarnings(suppressMessages(coloc::coloc.abf(
        dataset1 = list(beta = m$beta1, varbeta = m$var1, snp = m$snp_key, type = "cc",
                        s = ep1$ncase / ep1$n_total, N = ep1$n_total, MAF = m$maf1),
        dataset2 = list(beta = m$beta2, varbeta = m$var2, snp = m$snp_key, type = "cc",
                        s = ep2$ncase / ep2$n_total, N = ep2$n_total, MAF = m$maf2),
        p1 = 1e-4, p2 = 1e-4, p12 = p12v
      )))
      res_p[[as.character(p12v)]] <- ca$summary
    }
    data.table(
      Trait1 = ep1_code, Trait2 = ep2_code, n_snps = nrow(m),
      PP_H3_1e5 = res_p[["1e-05"]]["PP.H3.abf"],
      PP_H4_1e6 = res_p[["1e-06"]]["PP.H4.abf"],
      PP_H4_1e5 = res_p[["1e-05"]]["PP.H4.abf"],
      PP_H4_1e4 = res_p[["1e-04"]]["PP.H4.abf"]
    )
  }

  coloc_fg <- rbindlist(list(
    run_cc_coloc_abf(chr11_list[["C3_COLORECTAL"]],       "C3_COLORECTAL",       chr11_list[["CD2_BENIGN_COLORECANI"]], "CD2_BENIGN_COLORECANI"),
    run_cc_coloc_abf(chr11_list[["C3_COLORECTAL"]],       "C3_COLORECTAL",       chr11_list[["CD2_BENIGN_COLON"]],      "CD2_BENIGN_COLON"),
    run_cc_coloc_abf(chr11_list[["C3_COLORECTAL_ADENO"]], "C3_COLORECTAL_ADENO", chr11_list[["CD2_BENIGN_COLORECANI"]], "CD2_BENIGN_COLORECANI")
  ))
  fwrite(coloc_fg, file.path(CFG$out_dir, "Subsite_05_Chr11_Disease_ColocABF_FinnGenR13.csv"))
  cat("\n=== Chr 11 Disease-vs-Disease Colocalization (coloc.abf) in FinnGen R13 ===\n")
  print(coloc_fg)
} else {
  cat("Package 'coloc' not installed; skipping Chr 11 coloc.abf block.\n")
}

cat("=== [Step 04] Completed ===\n")
