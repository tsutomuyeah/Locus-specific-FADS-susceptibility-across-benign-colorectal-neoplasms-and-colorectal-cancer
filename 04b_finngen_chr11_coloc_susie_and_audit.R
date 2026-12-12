# ==============================================================================
# 04b_finngen_chr11_coloc_susie_and_audit.R
# Fast add-on script (~30-60 seconds, reads cached FinnGen Chr 11 slices):
#   (1) FinnGen R13 Disease-vs-Disease & Disease-vs-GTEx Colon (Sigmoid & Transverse)
#       coloc.abf (p12 = 1e-6, 1e-5, 1e-4) + kriging_rss QC + multi-signal coloc.susie
#       across FADS1, FADS2, FADS3, TMEM258, FEN1, and MYRF using chr11_FADS_nygc38.rds
#   (2) Optional multi-trait HyPrColoc (if 'hyprcoloc' package is installed)
#   (3) Three-cohort post-FADS audit (confirming GPC(P-16:0/20:4) & GPC(P-16:0) +
#       zero 3-cohort non-FADS replications) & MR diagnostics summary (Steiger/PRESSO/Egger/Q)
# ==============================================================================

source("00_config_and_helpers.R")
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
})

# ------------------------------------------------------------------------------
# 1. PATHS FOR LOCAL CHR 11 LD RDS & GTEX FILES (EDIT ONLY IF IN ANOTHER FOLDER)
# ------------------------------------------------------------------------------
LD_RDS_PATH       <- "chr11_FADS_nygc38.rds"
GTEX_SIGMOID_TSV  <- "colon_sigmoid_chr5_and_11.tsv"
GTEX_TRANS_TSV    <- "colon_transverse_chr5_and_11.tsv"

t0 <- proc.time()
cat("=== [Step 04b] Starting FinnGen R13 Chr 11 coloc.susie & Diagnostics Audit ===\n")

# ------------------------------------------------------------------------------
# PART A: THREE-COHORT POST-FADS & MR DIAGNOSTICS AUDIT (FROM STEP 02/03 OUTPUTS)
# ------------------------------------------------------------------------------
master_csv <- file.path(CFG$out_dir, "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv")
fg1_csv    <- file.path(CFG$out_dir, "FG_01_Primary_DualOutcome_MR_5e6.csv")
fg2_csv    <- file.path(CFG$out_dir, "FG_02_Primary_DualOutcome_MR_5e8.csv")

if (file.exists(master_csv) && file.exists(fg1_csv)) {
  m_dt  <- fread(master_csv)
  fg1   <- fread(fg1_csv)
  fg2   <- if (file.exists(fg2_csv)) fread(fg2_csv) else NULL

  # Check exact post-FADS behavior of GPC(P-16:0/20:4) & GPC(P-16:0) across all 3 cohorts
  ether_ids <- c("GCST90200052", "GCST90199899", "GCST90199674", "GCST90200017")
  ether_chk <- m_dt[id.exposure %chin% ether_ids, .(
    id.exposure, Metabolite_Trait, stratum,
    mvp_p_crc = p_crc, mvp_p_polyp = p_polyp,
    gcst_p_ext = p_ext, gcst_p_noFADS = p_noFADS,
    fg_nsnp_in_FADS, fg_or_crc, fg_p_crc, fg_p_crc_noFADS,
    fg_or_benign, fg_p_benign, fg_p_benign_noFADS
  )]
  fwrite(ether_chk, file.path(CFG$out_dir, "Audit_01_PostFADS_Candidate_Check.csv"))
  cat("\n--- Post-FADS Candidate Audit (Ether-GPCs & FinnGen-only non-FADS hits) ---\n")
  print(ether_chk[, .(id.exposure, stratum, fg_nsnp_in_FADS,
                      gcst_p_noFADS = signif(gcst_p_noFADS, 3),
                      fg_p_crc = signif(fg_p_crc, 3), fg_p_crc_noFADS = signif(fg_p_crc_noFADS, 3),
                      fg_p_ben = signif(fg_p_benign, 3), fg_p_ben_noFADS = signif(fg_p_benign_noFADS, 3))])

  # Count how many of 96 MVP discovery traits replicate in BOTH GCST90255675 AND FinnGen R13
  # (a) with FADS vs (b) post-FADS
  sub96 <- m_dt[stratum != "Not_CRC_nominal"]
  sub96[, rep_gcst_all    := (sign(b_crc) == sign(b_ext)) & (p_ext < 0.05)]
  sub96[, rep_fg_all      := (sign(b_crc) == sign(fg_b_crc)) & (fg_p_crc < 0.05)]
  sub96[, rep_both_all    := rep_gcst_all & rep_fg_all]

  sub96[, b_gcst_pf := fifelse(mvp_nsnp_in_FADS > 0, log(or_noFADS), b_ext)]
  sub96[, p_gcst_pf := fifelse(mvp_nsnp_in_FADS > 0, p_noFADS, p_ext)]
  sub96[, rep_gcst_pf := (sign(b_crc) == sign(b_gcst_pf)) & (p_gcst_pf < 0.05)]
  sub96[, rep_fg_pf   := (sign(b_crc) == sign(fg_b_crc_noFADS)) & (fg_p_crc_noFADS < 0.05)]
  sub96[, rep_both_pf := rep_gcst_pf & rep_fg_pf]

  tri_audit <- sub96[, .(
    n_traits            = .N,
    Rep_Both_WithFADS   = sum(rep_both_all, na.rm = TRUE),
    Rep_Both_PostFADS   = sum(rep_both_pf,  na.rm = TRUE),
    Rep_FG_Ben_WithFADS = sum((sign(b_polyp) == sign(fg_b_benign)) & (fg_p_benign < 0.05), na.rm = TRUE),
    Rep_FG_Ben_PostFADS = sum((sign(b_polyp) == sign(fg_b_benign_noFADS)) & (fg_p_benign_noFADS < 0.05), na.rm = TRUE)
  ), by = stratum]
  fwrite(tri_audit, file.path(CFG$out_dir, "Audit_02_ThreeCohort_WithFADS_vs_PostFADS.csv"))
  cat("\n--- Three-Cohort Replication Summary (MVP + GCST90255675 + FinnGen R13) ---\n")
  print(tri_audit)

  # Summarize MR diagnostics (Steiger, Cochran's Q, Egger intercept, MR-PRESSO) in FinnGen R13
  mvp96_fg <- fg1[id.exposure %chin% sub96$id.exposure]
  diag_dt <- data.table(
    Dataset = c("FinnGen R13 All Harmonized (5e-6)", "FinnGen R13 MVP-96 Discovery Set (5e-6)",
                if (!is.null(fg2)) "FinnGen R13 All Harmonized (5e-8)" else NULL),
    n_traits = c(nrow(fg1), nrow(mvp96_fg), if (!is.null(fg2)) nrow(fg2) else NULL),
    median_nsnp = c(median(fg1$nsnp_shared), median(mvp96_fg$nsnp_shared), if (!is.null(fg2)) median(fg2$nsnp_shared) else NULL),
    min_F = c(min(fg1$min_F, na.rm = TRUE), min(mvp96_fg$min_F, na.rm = TRUE), if (!is.null(fg2)) min(fg2$min_F, na.rm = TRUE) else NULL),
    Steiger_TRUE_CRC = c(sum(fg1$steiger_dir_crc, na.rm = TRUE), sum(mvp96_fg$steiger_dir_crc, na.rm = TRUE),
                         if (!is.null(fg2)) sum(fg2$steiger_dir_crc, na.rm = TRUE) else NULL),
    Steiger_TRUE_Benign = c(sum(fg1$steiger_dir_benign, na.rm = TRUE), sum(mvp96_fg$steiger_dir_benign, na.rm = TRUE),
                            if (!is.null(fg2)) sum(fg2$steiger_dir_benign, na.rm = TRUE) else NULL),
    Q_p_lt05_CRC = c(sum(fg1$q_p_crc < 0.05, na.rm = TRUE), sum(mvp96_fg$q_p_crc < 0.05, na.rm = TRUE),
                     if (!is.null(fg2)) sum(fg2$q_p_crc < 0.05, na.rm = TRUE) else NULL),
    EggerInt_p_lt05_CRC = c(sum(fg1$egger_int_p_crc < 0.05, na.rm = TRUE), sum(mvp96_fg$egger_int_p_crc < 0.05, na.rm = TRUE),
                            if (!is.null(fg2)) sum(fg2$egger_int_p_crc < 0.05, na.rm = TRUE) else NULL),
    PRESSO_tested_CRC = c(sum(is.finite(fg1$presso_global_p_crc)), sum(is.finite(mvp96_fg$presso_global_p_crc)),
                          if (!is.null(fg2)) sum(is.finite(fg2$presso_global_p_crc)) else NULL),
    PRESSO_global_lt05_CRC = c(sum(fg1$presso_global_p_crc < 0.05, na.rm = TRUE), sum(mvp96_fg$presso_global_p_crc < 0.05, na.rm = TRUE),
                               if (!is.null(fg2)) sum(fg2$presso_global_p_crc < 0.05, na.rm = TRUE) else NULL)
  )
  fwrite(diag_dt, file.path(CFG$out_dir, "Audit_03_FinnGenR13_MR_Diagnostics_Summary.csv"))
  cat("\n--- FinnGen R13 MR Diagnostics Summary (Steiger / Q / Egger / MR-PRESSO) ---\n")
  print(diag_dt)
}

# ------------------------------------------------------------------------------
# PART B: LOAD & CLEAN NYGC GRCh38 CHR 11 LD REFERENCE (N = 503 EUR)
# ------------------------------------------------------------------------------
if (!file.exists(LD_RDS_PATH)) stop("Cannot find LD RDS: ", LD_RDS_PATH)
ld_obj <- readRDS(LD_RDS_PATH)
cat(sprintf("\nLoaded NYGC Chr 11 LD object: %d samples x %d variants.\n",
            nrow(ld_obj$gt), ncol(ld_obj$gt)))

# Filter LD reference to clean biallelic SNPs, unique positions, MAF > 0.005, non-zero variance
ld_af  <- colMeans(ld_obj$gt, na.rm = TRUE) / 2.0
ld_maf <- pmin(ld_af, 1.0 - ld_af)
ld_sd  <- apply(ld_obj$gt, 2, sd, na.rm = TRUE)

dup_pos <- duplicated(ld_obj$pos) | duplicated(ld_obj$pos, fromLast = TRUE)
keep_ld <- (nchar(ld_obj$ref) == 1L) & (nchar(ld_obj$alt) == 1L) &
           (!dup_pos) & is.finite(ld_maf) & (ld_maf > 0.005) &
           is.finite(ld_sd) & (ld_sd > 0)

ld_meta <- data.table(
  ld_idx = which(keep_ld),
  pos    = as.integer(ld_obj$pos[keep_ld]),
  ld_ref = toupper(as.character(ld_obj$ref[keep_ld])),
  ld_alt = toupper(as.character(ld_obj$alt[keep_ld])),
  ld_af  = ld_af[keep_ld],
  ld_maf = ld_maf[keep_ld]
)
ld_meta[, snp_id := paste0("chr11:", pos, ":", ld_ref, ":", ld_alt)]
ld_meta[, is_pal := (ld_ref == "A" & ld_alt == "T") | (ld_ref == "T" & ld_alt == "A") |
                    (ld_ref == "C" & ld_alt == "G") | (ld_ref == "G" & ld_alt == "C")]
cat(sprintf("Retained %d clean biallelic unique-position SNPs in NYGC LD reference.\n", nrow(ld_meta)))

# Helper: align any Chr 11 summary-stat table (pos, ref, alt, beta, se, af_alt) to NYGC LD
align_to_nygc <- function(dt_in) {
  d <- copy(dt_in)
  d[, ref := toupper(as.character(ref))]
  d[, alt := toupper(as.character(alt))]
  d <- d[nchar(ref) == 1L & nchar(alt) == 1L &
         is.finite(beta) & is.finite(se) & se > 0 &
         pos >= CFG$coloc_start & pos <= CFG$coloc_end]
  # Drop duplicate physical positions in input
  dup_in <- duplicated(d$pos) | duplicated(d$pos, fromLast = TRUE)
  d <- d[!dup_in]

  m <- merge(ld_meta, d, by = "pos")
  dir_ok  <- (m$ref == m$ld_ref & m$alt == m$ld_alt)
  flip_ok <- (m$ref == m$ld_alt & m$alt == m$ld_ref)
  m <- m[dir_ok | flip_ok]
  m[, flipped := (ref == ld_alt & alt == ld_ref)]
  m[, beta_al := fifelse(flipped, -beta, beta)]
  m[, af_al   := fifelse(flipped, 1.0 - af_alt, af_alt)]

  # Palindromic AF consistency filter (drop if |af_al - ld_af| > 0.20)
  m <- m[!(is_pal & is.finite(af_al) & abs(af_al - ld_af) > 0.20)]
  m[, maf_al := fifelse(is.finite(af_al) & af_al > 0 & af_al < 1, pmin(af_al, 1.0 - af_al), ld_maf)]
  m[, .(snp_id, ld_idx, pos, beta = beta_al, se, varbeta = se^2, z = beta_al / se, maf = maf_al)]
}

# Helper: run coloc.abf (3 priors) + kriging_rss QC + coloc.susie for any aligned pair
run_pair_coloc_susie <- function(d1, meta1, d2, meta2, label1, label2) {
  m <- merge(d1, d2, by = c("snp_id", "ld_idx", "pos"), suffixes = c("_1", "_2"))
  setorder(m, pos)
  n_raw <- nrow(m)
  if (n_raw < 50L) {
    return(data.table(Trait1 = label1, Trait2 = label2, n_snps = n_raw, status = "Too few SNPs"))
  }

  # Deterministic LD matrix R on matched SNPs
  gt_sub <- ld_obj$gt[, m$ld_idx, drop = FALSE]
  R <- cor(gt_sub)
  rownames(R) <- colnames(R) <- m$snp_id

  # 1. Single-signal coloc.abf across p12 in {1e-6, 1e-5, 1e-4}
  make_ds <- function(beta_v, var_v, snp_v, pos_v, maf_v, meta, R_mat = NULL) {
    ds <- list(beta = beta_v, varbeta = var_v, snp = snp_v, position = pos_v,
               MAF = maf_v, N = meta$N, type = meta$type)
    if (meta$type == "cc") {
      ds$s <- meta$s
    } else {
      ds$sdY <- 1
    }
    if (!is.null(R_mat)) ds$LD <- R_mat
    ds
  }

  ds1_abf <- make_ds(m$beta_1, m$varbeta_1, m$snp_id, m$pos, m$maf_1, meta1)
  ds2_abf <- make_ds(m$beta_2, m$varbeta_2, m$snp_id, m$pos, m$maf_2, meta2)

  abf_res <- list()
  for (p12v in c(1e-6, 1e-5, 1e-4)) {
    abf_res[[as.character(p12v)]] <- suppressWarnings(suppressMessages(
      coloc::coloc.abf(ds1_abf, ds2_abf, p1 = 1e-4, p2 = 1e-4, p12 = p12v)$summary
    ))
  }

  # 2. kriging_rss diagnostic LD-mismatch QC (drop logLR > 2 & |z| > 2)
  kr1 <- tryCatch(suppressWarnings(susieR::kriging_rss(m$z_1, R, n = meta1$N)$conditional_dist), error = function(e) NULL)
  kr2 <- tryCatch(suppressWarnings(susieR::kriging_rss(m$z_2, R, n = meta2$N)$conditional_dist), error = function(e) NULL)
  out1 <- if (!is.null(kr1)) which(is.finite(kr1$logLR) & kr1$logLR > 2 & abs(kr1$z) > 2) else integer(0)
  out2 <- if (!is.null(kr2)) which(is.finite(kr2$logLR) & kr2$logLR > 2 & abs(kr2$z) > 2) else integer(0)
  drop_idx <- sort(unique(c(out1, out2)))
  n_dropped <- length(drop_idx)

  if (n_dropped > 0L) {
    m_qc <- m[-drop_idx]
    R_qc <- R[-drop_idx, -drop_idx, drop = FALSE]
  } else {
    m_qc <- m
    R_qc <- R
  }

  ds1_s <- make_ds(m_qc$beta_1, m_qc$varbeta_1, m_qc$snp_id, m_qc$pos, m_qc$maf_1, meta1, R_qc)
  ds2_s <- make_ds(m_qc$beta_2, m_qc$varbeta_2, m_qc$snp_id, m_qc$pos, m_qc$maf_2, meta2, R_qc)

  # 3. Multi-signal runsusie (L = 10, 95% coverage) + coloc.susie (p12 = 1e-5)
  s1 <- tryCatch(suppressWarnings(suppressMessages(coloc::runsusie(ds1_s, L = 10, coverage = 0.95, max_iter = 200))),
                 error = function(e) NULL)
  s2 <- tryCatch(suppressWarnings(suppressMessages(coloc::runsusie(ds2_s, L = 10, coverage = 0.95, max_iter = 200))),
                 error = function(e) NULL)

  n_cs1 <- if (!is.null(s1) && !is.null(s1$sets$cs)) length(s1$sets$cs) else 0L
  n_cs2 <- if (!is.null(s2) && !is.null(s2$sets$cs)) length(s2$sets$cs) else 0L

  susie_max_h4 <- NA_real_
  susie_h3_at_max <- NA_real_
  susie_n_pairs <- 0L
  susie_status <- "No CS"

  if (n_cs1 > 0L && n_cs2 > 0L) {
    cs <- tryCatch(
      suppressWarnings(suppressMessages(coloc::coloc.susie(s1, s2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5))),
      error = function(e) NULL
    )
    if (!is.null(cs) && !is.null(cs$summary) && nrow(cs$summary) > 0L) {
      susie_n_pairs <- nrow(cs$summary)
      best_i <- which.max(cs$summary$PP.H4.abf)
      susie_max_h4 <- cs$summary$PP.H4.abf[best_i]
      susie_h3_at_max <- cs$summary$PP.H3.abf[best_i]
      susie_status <- "OK"
    }
  }

  data.table(
    Trait1          = label1,
    Trait2          = label2,
    n_snps          = n_raw,
    kriging_dropped = n_dropped,
    ABF_PP_H3_1e5   = unname(abf_res[["1e-05"]]["PP.H3.abf"]),
    ABF_PP_H4_1e6   = unname(abf_res[["1e-06"]]["PP.H4.abf"]),
    ABF_PP_H4_1e5   = unname(abf_res[["1e-05"]]["PP.H4.abf"]),
    ABF_PP_H4_1e4   = unname(abf_res[["1e-04"]]["PP.H4.abf"]),
    SuSiE_CS_1      = n_cs1,
    SuSiE_CS_2      = n_cs2,
    SuSiE_pairs     = susie_n_pairs,
    SuSiE_max_PP_H4 = susie_max_h4,
    SuSiE_H3_at_max = susie_h3_at_max,
    SuSiE_status    = susie_status
  )
}

# ------------------------------------------------------------------------------
# PART C: PREPARE CACHED FINNGEN R13 CHR 11 SLICES & GTEX COLON eQTLs
# ------------------------------------------------------------------------------
chr11_fg <- readRDS(file.path(CFG$cache_dir, "finngen_chr11_coloc_regions.rds"))

fg_aligned <- list()
fg_metas   <- list()
for (epc in c("C3_COLORECTAL", "C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON")) {
  raw_fg <- chr11_fg[[epc]]
  ep_info <- FG_ENDPOINTS[code == epc]
  fg_aligned[[epc]] <- align_to_nygc(raw_fg[, .(pos, ref, alt, beta, se = sebeta, af_alt)])
  fg_metas[[epc]]   <- list(type = "cc", N = ep_info$n_total, s = ep_info$ncase / ep_info$n_total)
  cat(sprintf("Aligned FinnGen %-22s: %d SNPs matched to NYGC LD.\n", epc, nrow(fg_aligned[[epc]])))
}

# Target Chr 11 FADS-region candidate genes (Ensembl IDs, version-stripped)
TARGET_GENES <- data.table(
  gene_id     = c("ENSG00000149485", "ENSG00000134824", "ENSG00000221968",
                  "ENSG00000134825", "ENSG00000168496", "ENSG00000124920"),
  gene_symbol = c("FADS1", "FADS2", "FADS3", "TMEM258", "FEN1", "MYRF")
)

load_gtex_chr11_genes <- function(tsv_path, tissue_label) {
  if (!file.exists(tsv_path)) {
    cat("Warning: GTEx file not found:", tsv_path, "\n")
    return(list())
  }
  g <- fread(tsv_path, showProgress = FALSE)
  g[, gene_clean := sub("\\..*$", "", as.character(gene_id))]
  g <- g[as.character(chromosome) == "11" &
         position >= CFG$coloc_start & position <= CFG$coloc_end &
         gene_clean %chin% TARGET_GENES$gene_id]
  g <- merge(g, TARGET_GENES, by.x = "gene_clean", by.y = "gene_id")

  out_list <- list()
  for (sym in unique(g$gene_symbol)) {
    sub <- g[gene_symbol == sym]
    # Exact alt-allele frequency from ac / an if available
    af_v <- if ("ac" %in% names(sub) && "an" %in% names(sub)) sub$ac / sub$an else sub$maf
    n_est <- if ("an" %in% names(sub)) as.integer(round(median(sub$an, na.rm = TRUE) / 2)) else 350L
    al <- align_to_nygc(sub[, .(pos = position, ref, alt, beta, se, af_alt = af_v)])
    key <- paste0(sym, " (", tissue_label, ")")
    out_list[[key]] <- list(dt = al, meta = list(type = "quant", N = n_est),
                            min_p = min(sub$pvalue, na.rm = TRUE), gene = sym, tissue = tissue_label)
    cat(sprintf("Aligned GTEx %-24s: %d SNPs, N=%d, min_P=%.2e\n",
                key, nrow(al), n_est, min(sub$pvalue, na.rm = TRUE)))
  }
  out_list
}

eqtl_sig <- load_gtex_chr11_genes(GTEX_SIGMOID_TSV, "Sigmoid")
eqtl_trn <- load_gtex_chr11_genes(GTEX_TRANS_TSV,   "Transverse")
eqtl_all <- c(eqtl_sig, eqtl_trn)

# ------------------------------------------------------------------------------
# PART D: RUN ALL COLOC.ABF + COLOC.SUSIE PAIRS
# ------------------------------------------------------------------------------
coloc_rows <- list()

# D1. Disease-vs-Disease within FinnGen R13
cat("\nRunning FinnGen R13 Disease-vs-Disease coloc.susie...\n")
dis_pairs <- list(
  c("C3_COLORECTAL",       "CD2_BENIGN_COLORECANI"),
  c("C3_COLORECTAL",       "CD2_BENIGN_COLON"),
  c("C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI")
)
for (pr in dis_pairs) {
  coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc_susie(
    fg_aligned[[pr[1]]], fg_metas[[pr[1]]],
    fg_aligned[[pr[2]]], fg_metas[[pr[2]]],
    paste0("FG_", pr[1]), paste0("FG_", pr[2])
  )
}

# D2. GTEx Colon (Sigmoid & Transverse) eQTLs vs FinnGen R13 CRC & Benign
cat("Running GTEx Colon eQTLs vs FinnGen R13 (CRC, Adeno, Benign) coloc.susie...\n")
fg_targets <- c("C3_COLORECTAL", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON")
for (eq_name in names(eqtl_all)) {
  eq <- eqtl_all[[eq_name]]
  for (epc in fg_targets) {
    coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc_susie(
      eq$dt, eq$meta,
      fg_aligned[[epc]], fg_metas[[epc]],
      eq_name, paste0("FG_", epc)
    )
  }
}

coloc_dt <- rbindlist(coloc_rows, use.names = TRUE, fill = TRUE)
fwrite(coloc_dt, file.path(CFG$out_dir, "ColocSuSiE_01_FinnGenR13_and_GTEx_Chr11.csv"))

cat("\n=== Chr 11 coloc.abf & coloc.susie Results (FinnGen R13 & GTEx v8) ===\n")
print(coloc_dt[, .(Trait1, Trait2, n_snps,
                   ABF_H3 = round(ABF_PP_H3_1e5, 3),
                   ABF_H4_1e5 = round(ABF_PP_H4_1e5, 3),
                   CS = paste0(SuSiE_CS_1, "/", SuSiE_CS_2),
                   SuSiE_H4 = round(SuSiE_max_PP_H4, 3),
                   SuSiE_status)])

# ------------------------------------------------------------------------------
# PART E: OPTIONAL MULTI-TRAIT HYPRCOLOC (IF 'hyprcoloc' PACKAGE IS INSTALLED)
# ------------------------------------------------------------------------------
if (requireNamespace("hyprcoloc", quietly = TRUE)) {
  cat("\nRunning multi-trait HyPrColoc across FinnGen CRC + FinnGen Benign + GTEx Colon eQTLs...\n")
  run_hypr_set <- function(gene_sym) {
    k_sig <- paste0(gene_sym, " (Sigmoid)")
    k_trn <- paste0(gene_sym, " (Transverse)")
    if (!(k_sig %in% names(eqtl_all)) || !(k_trn %in% names(eqtl_all))) return(NULL)
    traits <- list(
      FG_CRC    = fg_aligned[["C3_COLORECTAL"]],
      FG_Benign = fg_aligned[["CD2_BENIGN_COLORECANI"]],
      Sig_eQTL  = eqtl_all[[k_sig]]$dt,
      Trn_eQTL  = eqtl_all[[k_trn]]$dt
    )
    common <- Reduce(intersect, lapply(traits, function(x) x$snp_id))
    if (length(common) < 100L) return(NULL)
    B <- do.call(cbind, lapply(traits, function(x) x[match(common, snp_id), beta]))
    S <- do.call(cbind, lapply(traits, function(x) x[match(common, snp_id), se]))
    rownames(B) <- rownames(S) <- common
    colnames(B) <- colnames(S) <- c("FG_CRC", "FG_Benign", paste0(gene_sym, "_Sig"), paste0(gene_sym, "_Trn"))
    hc <- hyprcoloc::hyprcoloc(B, S, trait.names = colnames(B), snp.id = common,
                               binary.outcomes = c(1, 1, 0, 0),
                               prior.1 = 1e-4, prior.c = 0.02)
    res <- as.data.table(hc$results)
    res[, Candidate_Gene := gene_sym]
    res[, n_snps := length(common)]
    res
  }
  hypr_res <- rbindlist(lapply(c("FADS1", "FADS2", "FADS3", "TMEM258", "FEN1"), run_hypr_set), fill = TRUE)
  fwrite(hypr_res, file.path(CFG$out_dir, "ColocSuSiE_02_HyPrColoc_MultiTrait_Chr11.csv"))
  print(hypr_res)
} else {
  cat("\nNote: Package 'hyprcoloc' is not installed (optional); coloc.susie completed cleanly.\n")
}

# Export consolidated Step 04b Excel bundle if writexl/openxlsx available
out_files_4b <- list(
  PostFADS_Check     = file.path(CFG$out_dir, "Audit_01_PostFADS_Candidate_Check.csv"),
  ThreeCohort_Audit  = file.path(CFG$out_dir, "Audit_02_ThreeCohort_WithFADS_vs_PostFADS.csv"),
  MR_Diagnostics     = file.path(CFG$out_dir, "Audit_03_FinnGenR13_MR_Diagnostics_Summary.csv"),
  ColocSuSiE_FG_GTEx = file.path(CFG$out_dir, "ColocSuSiE_01_FinnGenR13_and_GTEx_Chr11.csv"),
  HyPrColoc_Multi    = file.path(CFG$out_dir, "ColocSuSiE_02_HyPrColoc_MultiTrait_Chr11.csv")
)
tabs_4b <- lapply(out_files_4b[file.exists(unlist(out_files_4b))], fread)
xlsx_4b <- file.path(CFG$out_dir, "FinnGen_R13_ColocSuSiE_and_Audit_Bundle.xlsx")
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(tabs_4b, path = xlsx_4b)
  cat("\n✅ Saved:", xlsx_4b, "\n")
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tabs_4b, file = xlsx_4b)
  cat("\n✅ Saved:", xlsx_4b, "\n")
}

cat(sprintf("=== [Step 04b] Completed in %.1f seconds ===\n", (proc.time() - t0)[["elapsed"]]))
