# ==============================================================================
# 04d_multitissue_and_lipid_coloc_susie.R
# Final Multi-Tissue & Lipid Multi-Signal Colocalization (coloc.abf + coloc.susie)
#
# Inputs (all in working directory by default; edit Section 1 if elsewhere):
#   - chr11_FADS_nygc38.rds (NYGC 1kGP EUR GRCh38 Chr 11 genotypes, N = 503)
#   - finngen_R13_cache/finngen_chr11_coloc_regions.rds (from Step 01)
#   - Liver.tsv.gz (GTEx v8 eQTL Catalogue, GRCh38)
#   - Whole_Blood_chr5_11.tsv (GTEx v8 eQTL Catalogue, GRCh38)
#   - colon_sigmoid_chr5_and_11.tsv & colon_transverse_chr5_and_11.tsv (GTEx v8)
#   - 5 CLSA lipid full GWAS files: GCST90200{358,979,740,692,052}_buildGRCh38.tsv.gz
#   - GCST90255675_buildGRCh37.tsv (independent European CRC meta-analysis, 78,473 cases)
#   - 2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
#       (eQTLGen: used ONLY for single-SNP rs1535/rs174546 directional verification,
#        NOT for coloc, because this file is FDR-filtered and lacks null SNPs!)
#
# Outputs (written to finngen_R13_results/ and bundled into one Excel workbook):
#   1. Coloc04d_01_MultiTissue_eQTL_vs_Outcomes.csv
#        (Liver & Whole Blood 6 genes vs FG_CRC, FG_Benign, FG_Benign_Colon, GCST_CRC;
#         plus Colon Sigmoid & Transverse 6 genes vs GCST_CRC)
#   2. Coloc04d_02_CLSA_Lipids_vs_Outcomes_and_FADS1.csv
#        (5 CLSA lipids vs FG_CRC, FG_Benign, FG_Benign_Colon, GCST_CRC & 4-tissue FADS1)
#   3. Coloc04d_03_Independent_Disease_vs_Disease.csv
#        (GCST90255675 CRC vs FinnGen Benign & CRC — zero/negligible sample overlap!)
#   4. Coloc04d_04_Complete_Direction_Chain_4Tissues_eQTLGen_5Lipids.csv
#        (Exact rs1535-G and rs174546-T direction chain across all 4 GTEx tissues,
#         eQTLGen N~31,684, all 5 CLSA lipids, GCST CRC, and FinnGen R13 outcomes)
# ==============================================================================

source("00_config_and_helpers.R")
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
})

# ------------------------------------------------------------------------------
# 1. FILE PATHS (EDIT ONLY IF FILES ARE NOT IN CURRENT WORKING DIRECTORY)
# ------------------------------------------------------------------------------
LD_RDS_PATH        <- "chr11_FADS_nygc38.rds"
GTEX_LIVER_GZ      <- "Liver.tsv.gz"
GTEX_BLOOD_TSV     <- "Whole_Blood_chr5_11.tsv"
GTEX_SIGMOID_TSV   <- "colon_sigmoid_chr5_and_11.tsv"
GTEX_TRANS_TSV     <- "colon_transverse_chr5_and_11.tsv"
GCST_CRC_TSV       <- "GCST90255675_buildGRCh37.tsv"
EQTLGEN_FDR_GZ     <- "2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"

CLSA_LIPIDS <- data.table(
  id    = c("GCST90200358", "GCST90200979", "GCST90200740", "GCST90200692", "GCST90200052"),
  label = c("Arachidonate (20:4n6)",
            "AA/LA ratio",
            "AA/OV ratio",
            "GPC (16:0/20:4n6)",
            "GPC (P-16:0/20:4)"),
  file  = c("GCST90200358_buildGRCh38.tsv.gz",
            "GCST90200979_buildGRCh38.tsv.gz",
            "GCST90200740_buildGRCh38.tsv.gz",
            "GCST90200692_buildGRCh38.tsv.gz",
            "GCST90200052_buildGRCh38.tsv.gz")
)

# Exact sample size for GCST90255675 European meta-analysis (Fernandez-Rozadilla et al., Nat Genet 2023)
GCST_CRC_NCASE <- 78473L
GCST_CRC_NCTRL <- 107143L

# Chr 11 FADS-region 6 candidate genes
TARGET_GENES <- data.table(
  gene_id     = c("ENSG00000149485", "ENSG00000134824", "ENSG00000221968",
                  "ENSG00000134825", "ENSG00000168496", "ENSG00000124920"),
  gene_symbol = c("FADS1", "FADS2", "FADS3", "TMEM258", "FEN1", "MYRF")
)

t0 <- proc.time()
cat("=== [Step 04d] Multi-Tissue (Liver/Blood/Colon) & 5-Lipid coloc.susie Pipeline ===\n")

# ------------------------------------------------------------------------------
# 2. LOAD NYGC GRCh38 CHR 11 LD REFERENCE & DEFINE ALIGNMENT / COLOC ENGINE
# ------------------------------------------------------------------------------
if (!file.exists(LD_RDS_PATH)) stop("Cannot find LD RDS: ", LD_RDS_PATH)
ld_obj <- readRDS(LD_RDS_PATH)
cat(sprintf("Loaded NYGC Chr 11 LD: %d EUR samples x %d variants.\n",
            nrow(ld_obj$gt), ncol(ld_obj$gt)))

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
cat(sprintf("Clean biallelic unique-position SNPs in NYGC LD: %d\n", nrow(ld_meta)))

# Align any GRCh38 summary table (pos, ref=other_allele, alt=effect_allele, beta, se, af_alt) to NYGC LD
align_to_nygc <- function(dt_in) {
  d <- copy(dt_in)
  d[, ref := toupper(as.character(ref))]
  d[, alt := toupper(as.character(alt))]
  d <- d[nchar(ref) == 1L & nchar(alt) == 1L &
         is.finite(beta) & is.finite(se) & se > 0 &
         pos >= CFG$coloc_start & pos <= CFG$coloc_end]
  dup_in <- duplicated(d$pos) | duplicated(d$pos, fromLast = TRUE)
  d <- d[!dup_in]

  m <- merge(ld_meta, d, by = "pos")
  dir_ok  <- (m$ref == m$ld_ref & m$alt == m$ld_alt)
  flip_ok <- (m$ref == m$ld_alt & m$alt == m$ld_ref)
  m <- m[dir_ok | flip_ok]
  m[, flipped := (ref == ld_alt & alt == ld_ref)]
  m[, beta_al := fifelse(flipped, -beta, beta)]
  m[, af_al   := fifelse(flipped, 1.0 - af_alt, af_alt)]

  # Palindromic AF consistency filter
  m <- m[!(is_pal & is.finite(af_al) & abs(af_al - ld_af) > 0.20)]
  m[, maf_al := fifelse(is.finite(af_al) & af_al > 0 & af_al < 1, pmin(af_al, 1.0 - af_al), ld_maf)]
  m[, .(snp_id, ld_idx, pos, beta = beta_al, se, varbeta = se^2, z = beta_al / se, maf = maf_al)]
}

# Run coloc.abf (3 priors) + kriging_rss QC + coloc.susie (L=10, coverage=0.95)
run_pair_coloc_susie <- function(d1, meta1, d2, meta2, label1, label2) {
  m <- merge(d1, d2, by = c("snp_id", "ld_idx", "pos"), suffixes = c("_1", "_2"))
  setorder(m, pos)
  n_raw <- nrow(m)
  if (n_raw < 50L) {
    return(data.table(Trait1 = label1, Trait2 = label2, n_snps = n_raw, SuSiE_status = "Too few SNPs"))
  }

  gt_sub <- ld_obj$gt[, m$ld_idx, drop = FALSE]
  R <- cor(gt_sub)
  rownames(R) <- colnames(R) <- m$snp_id

  make_ds <- function(beta_v, var_v, snp_v, pos_v, maf_v, meta, R_mat = NULL) {
    ds <- list(beta = beta_v, varbeta = var_v, snp = snp_v, position = pos_v,
               MAF = maf_v, N = meta$N, type = meta$type)
    if (meta$type == "cc") ds$s <- meta$s else ds$sdY <- 1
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

  # kriging_rss LD-mismatch outlier filter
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
    m_qc <- m; R_qc <- R
  }

  ds1_s <- make_ds(m_qc$beta_1, m_qc$varbeta_1, m_qc$snp_id, m_qc$pos, m_qc$maf_1, meta1, R_qc)
  ds2_s <- make_ds(m_qc$beta_2, m_qc$varbeta_2, m_qc$snp_id, m_qc$pos, m_qc$maf_2, meta2, R_qc)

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
# 3. LOAD OUTCOMES: FINNGEN R13 (CACHED) + GCST90255675 (MAPPED VIA RSID TO GRCh38)
# ------------------------------------------------------------------------------
chr11_fg <- readRDS(file.path(CFG$cache_dir, "finngen_chr11_coloc_regions.rds"))

outcomes <- list()
for (epc in c("C3_COLORECTAL", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON")) {
  raw_fg <- chr11_fg[[epc]]
  ep_info <- FG_ENDPOINTS[code == epc]
  outcomes[[paste0("FG_", epc)]] <- list(
    dt   = align_to_nygc(raw_fg[, .(pos, ref, alt, beta, se = sebeta, af_alt)]),
    meta = list(type = "cc", N = ep_info$n_total, s = ep_info$ncase / ep_info$n_total)
  )
  cat(sprintf("Aligned Outcome %-25s: %d SNPs\n", paste0("FG_", epc), nrow(outcomes[[paste0("FG_", epc)]]$dt)))
}

# Build exact rsid -> GRCh38 pos map from FinnGen Chr 11 slice to lift GCST90255675 without external tools
fg_ref_c11 <- chr11_fg[["C3_COLORECTAL"]][!is.na(rsids) & rsids != "", .(pos = as.integer(pos), rsids)]
sp_rs <- strsplit(fg_ref_c11$rsids, ",", fixed = TRUE)
rs_to_pos38 <- data.table(
  rsid = unlist(sp_rs, use.names = FALSE),
  pos  = rep(fg_ref_c11$pos, lengths(sp_rs))
)
rs_to_pos38 <- rs_to_pos38[!duplicated(rsid)]

gcst_raw_chr11 <- NULL
if (file.exists(GCST_CRC_TSV)) {
  cat("\nReading GCST90255675_buildGRCh37.tsv and mapping Chr 11 ±500 kb to GRCh38 via rsID...\n")
  g_hdr <- names(fread(GCST_CRC_TSV, nrows = 1))
  nms_l <- tolower(g_hdr)
  pick_orig <- function(cands) { idx <- which(nms_l %chin% cands); if (length(idx) > 0) g_hdr[idx[1]] else NA_character_ }
  c_snp <- pick_orig(c("rsid", "rs_id", "snp", "variant_id", "hm_rsid"))
  c_ea  <- pick_orig(c("effect_allele", "hm_effect_allele", "a1", "alt"))
  c_oa  <- pick_orig(c("other_allele", "hm_other_allele", "a2", "ref"))
  c_b   <- pick_orig(c("beta", "hm_beta", "b", "effect"))
  c_se  <- pick_orig(c("standard_error", "se", "sebeta"))
  c_p   <- pick_orig(c("p_value", "pval", "p"))
  c_eaf <- pick_orig(c("effect_allele_frequency", "hm_effect_allele_frequency", "eaf", "af"))

  sel_cols <- na.omit(c(c_snp, c_ea, c_oa, c_b, c_se, c_p, c_eaf))
  g_all <- fread(GCST_CRC_TSV, select = as.character(sel_cols), showProgress = FALSE)
  setnames(g_all, old = c_snp, new = "rsid")
  g_c11 <- merge(g_all[rsid %chin% rs_to_pos38$rsid], rs_to_pos38, by = "rsid")
  rm(g_all); gc(FALSE)

  gcst_raw_chr11 <- data.table(
    rsid   = g_c11$rsid,
    pos    = as.integer(g_c11$pos),
    ref    = toupper(as.character(g_c11[[c_oa]])),
    alt    = toupper(as.character(g_c11[[c_ea]])),
    beta   = as.numeric(g_c11[[c_b]]),
    se     = as.numeric(g_c11[[c_se]]),
    pval   = as.numeric(g_c11[[c_p]]),
    af_alt = if (!is.na(c_eaf)) as.numeric(g_c11[[c_eaf]]) else NA_real_
  )
  outcomes[["GCST90255675_CRC"]] <- list(
    dt   = align_to_nygc(gcst_raw_chr11),
    meta = list(type = "cc", N = GCST_CRC_NCASE + GCST_CRC_NCTRL,
                s = GCST_CRC_NCASE / (GCST_CRC_NCASE + GCST_CRC_NCTRL))
  )
  cat(sprintf("Aligned Outcome %-25s: %d SNPs (min P = %.2e)\n",
              "GCST90255675_CRC", nrow(outcomes[["GCST90255675_CRC"]]$dt),
              min(gcst_raw_chr11$pval, na.rm = TRUE)))
} else {
  cat("Note: GCST90255675_buildGRCh37.tsv not found; skipping GCST90255675 colocalization.\n")
}

# ------------------------------------------------------------------------------
# 4. LOAD GTEX v8 MULTI-TISSUE eQTLs (LIVER, WHOLE BLOOD, SIGMOID, TRANSVERSE)
# ------------------------------------------------------------------------------
load_gtex_tissue <- function(path, tissue_label) {
  if (!file.exists(path)) {
    cat("Warning: GTEx file not found:", path, "\n")
    return(list(aligned = list(), raw = NULL))
  }
  cat(sprintf("\nLoading GTEx v8 %s (%s)...\n", tissue_label, path))
  cols_need <- c("gene_id", "chromosome", "position", "ref", "alt", "beta", "se", "pvalue", "ac", "an", "maf", "rsid")
  g <- fread(path, select = cols_need, showProgress = FALSE)
  g[, gene_clean := sub("\\..*$", "", as.character(gene_id))]
  g <- g[as.character(chromosome) == "11" &
         position >= CFG$coloc_start & position <= CFG$coloc_end &
         gene_clean %chin% TARGET_GENES$gene_id]
  g <- merge(g, TARGET_GENES, by.x = "gene_clean", by.y = "gene_id")

  aligned_list <- list()
  for (sym in unique(g$gene_symbol)) {
    sub <- g[gene_symbol == sym]
    af_v  <- ifelse(is.finite(sub$an) & sub$an > 0, sub$ac / sub$an, sub$maf)
    n_est <- as.integer(round(median(sub$an, na.rm = TRUE) / 2))
    al    <- align_to_nygc(sub[, .(pos = position, ref, alt, beta, se, af_alt = af_v)])
    key   <- paste0(sym, " (", tissue_label, ")")
    aligned_list[[key]] <- list(
      dt = al, meta = list(type = "quant", N = n_est),
      gene = sym, tissue = tissue_label, min_p = min(sub$pvalue, na.rm = TRUE)
    )
    cat(sprintf("  %-26s: %4d SNPs | N=%3d | min_P=%.2e\n", key, nrow(al), n_est, min(sub$pvalue, na.rm = TRUE)))
  }
  list(aligned = aligned_list, raw = g)
}

eq_liver <- load_gtex_tissue(GTEX_LIVER_GZ,    "Liver")
eq_blood <- load_gtex_tissue(GTEX_BLOOD_TSV,   "Whole_Blood")
eq_sig   <- load_gtex_tissue(GTEX_SIGMOID_TSV, "Sigmoid")
eq_trn   <- load_gtex_tissue(GTEX_TRANS_TSV,   "Transverse")

eqtl_all <- c(eq_liver$aligned, eq_blood$aligned, eq_sig$aligned, eq_trn$aligned)

# ------------------------------------------------------------------------------
# 5. LOAD 5 CLSA LIPID FULL GRCh38 SUMMARY STATS (CHR 11 ±500 KB)
# ------------------------------------------------------------------------------
cat("\nLoading 5 CLSA Lipid Chr 11 regional GWAS slices (GRCh38)...\n")
cache_exp <- readRDS(file.path(CFG$cache_dir, "exposure_annotated_grch38.rds"))
exp_annot <- cache_exp$exp_annot

lipids <- list()
lipid_raw_c11 <- list()
for (i in seq_len(nrow(CLSA_LIPIDS))) {
  lr <- CLSA_LIPIDS[i]
  if (!file.exists(lr$file)) {
    cat("  Warning: missing CLSA lipid file:", lr$file, "\n")
    next
  }
  dt_l <- fread(lr$file,
                select = c("chromosome", "base_pair_location", "effect_allele",
                           "other_allele", "effect_allele_frequency", "beta", "standard_error", "p_value"),
                showProgress = FALSE)
  dt_l <- dt_l[as.character(chromosome) == "11" &
               base_pair_location >= CFG$coloc_start & base_pair_location <= CFG$coloc_end]
  n_lip <- as.integer(round(median(exp_annot[id.exposure == lr$id, samplesize.exposure], na.rm = TRUE)))
  if (!is.finite(n_lip) || n_lip < 1000L) n_lip <- 8299L

  # IMPORTANT: CLSA beta is for effect_allele relative to other_allele -> alt = effect_allele, ref = other_allele
  al_l <- align_to_nygc(dt_l[, .(
    pos    = as.integer(base_pair_location),
    ref    = other_allele,
    alt    = effect_allele,
    beta   = as.numeric(beta),
    se     = as.numeric(standard_error),
    af_alt = as.numeric(effect_allele_frequency)
  )])
  lkey <- paste0(lr$id, " (", lr$label, ")")
  lipids[[lkey]] <- list(dt = al_l, meta = list(type = "quant", N = n_lip), id = lr$id, label = lr$label)
  lipid_raw_c11[[lkey]] <- dt_l
  cat(sprintf("  %-34s: %4d SNPs | N=%4d | min_P=%.2e\n", lkey, nrow(al_l), n_lip, min(dt_l$p_value, na.rm = TRUE)))
}

# ------------------------------------------------------------------------------
# 6. RUN COLOC BLOCK 1: MULTI-TISSUE eQTLs vs OUTCOMES
#    - Liver & Whole Blood (all 6 genes) vs ALL outcomes (FG_CRC, FG_Benign, FG_Benign_Colon, GCST_CRC)
#    - Colon Sigmoid & Transverse (all 6 genes) vs GCST_CRC (FG pairs already completed in 04b!)
# ------------------------------------------------------------------------------
cat("\n=== [Block 1] Running Multi-Tissue eQTLs (Liver/Whole Blood/Colon) vs Outcomes ===\n")
res_eqtl <- list()
for (eq_name in names(eqtl_all)) {
  eq <- eqtl_all[[eq_name]]
  if (eq$tissue %chin% c("Liver", "Whole_Blood")) {
    target_outs <- names(outcomes)
  } else {
    # Sigmoid & Transverse vs FinnGen already run in Step 04b; run vs GCST90255675_CRC here
    target_outs <- intersect("GCST90255675_CRC", names(outcomes))
  }
  for (out_name in target_outs) {
    res_eqtl[[length(res_eqtl) + 1L]] <- run_pair_coloc_susie(
      eq$dt, eq$meta,
      outcomes[[out_name]]$dt, outcomes[[out_name]]$meta,
      eq_name, out_name
    )
  }
}
dt_eqtl_coloc <- rbindlist(res_eqtl, use.names = TRUE, fill = TRUE)
fwrite(dt_eqtl_coloc, file.path(CFG$out_dir, "Coloc04d_01_MultiTissue_eQTL_vs_Outcomes.csv"))

cat("\n--- Highlight: FADS1, FADS2, TMEM258 across Liver, Whole Blood & Colon ---\n")
print(dt_eqtl_coloc[grepl("^(FADS1|FADS2|TMEM258) ", Trait1),
                    .(Trait1, Trait2, n_snps,
                      ABF_H3 = round(ABF_PP_H3_1e5, 3),
                      ABF_H4_1e6 = round(ABF_PP_H4_1e6, 3),
                      ABF_H4_1e5 = round(ABF_PP_H4_1e5, 3),
                      CS = paste0(SuSiE_CS_1, "/", SuSiE_CS_2),
                      SuSiE_H4 = round(SuSiE_max_PP_H4, 3),
                      SuSiE_H3 = round(SuSiE_H3_at_max, 3))])

# ------------------------------------------------------------------------------
# 7. RUN COLOC BLOCK 2: 5 CLSA LIPIDS vs OUTCOMES & 4-TISSUE FADS1 eQTLs
# ------------------------------------------------------------------------------
cat("\n=== [Block 2] Running 5 CLSA Lipids vs Outcomes & 4-Tissue FADS1 eQTLs ===\n")
res_lip <- list()
fads1_keys <- grep("^FADS1 ", names(eqtl_all), value = TRUE)

for (lkey in names(lipids)) {
  lp <- lipids[[lkey]]
  # 7a. Lipid vs Outcomes
  for (out_name in names(outcomes)) {
    res_lip[[length(res_lip) + 1L]] <- run_pair_coloc_susie(
      lp$dt, lp$meta,
      outcomes[[out_name]]$dt, outcomes[[out_name]]$meta,
      lkey, out_name
    )
  }
  # 7b. Lipid vs 4-tissue FADS1 eQTLs
  for (fk in fads1_keys) {
    res_lip[[length(res_lip) + 1L]] <- run_pair_coloc_susie(
      lp$dt, lp$meta,
      eqtl_all[[fk]]$dt, eqtl_all[[fk]]$meta,
      lkey, fk
    )
  }
}
dt_lip_coloc <- rbindlist(res_lip, use.names = TRUE, fill = TRUE)
fwrite(dt_lip_coloc, file.path(CFG$out_dir, "Coloc04d_02_CLSA_Lipids_vs_Outcomes_and_FADS1.csv"))

cat("\n--- Highlight: 5 CLSA Lipids vs Outcomes & 4-Tissue FADS1 ---\n")
print(dt_lip_coloc[, .(Trait1 = substr(Trait1, 1, 32), Trait2,
                       ABF_H4_1e5 = round(ABF_PP_H4_1e5, 3),
                       CS = paste0(SuSiE_CS_1, "/", SuSiE_CS_2),
                       SuSiE_H4 = round(SuSiE_max_PP_H4, 3),
                       SuSiE_H3 = round(SuSiE_H3_at_max, 3))])

# ------------------------------------------------------------------------------
# 8. RUN COLOC BLOCK 3: INDEPENDENT-SAMPLE DISEASE-vs-DISEASE (GCST CRC vs FINNGEN)
# ------------------------------------------------------------------------------
cat("\n=== [Block 3] Independent Cross-Cohort Disease-vs-Disease Colocalization ===\n")
res_dis <- list()
if ("GCST90255675_CRC" %in% names(outcomes)) {
  for (fg_k in c("FG_CD2_BENIGN_COLORECANI", "FG_CD2_BENIGN_COLON", "FG_C3_COLORECTAL")) {
    res_dis[[length(res_dis) + 1L]] <- run_pair_coloc_susie(
      outcomes[["GCST90255675_CRC"]]$dt, outcomes[["GCST90255675_CRC"]]$meta,
      outcomes[[fg_k]]$dt, outcomes[[fg_k]]$meta,
      "GCST90255675_CRC", fg_k
    )
  }
}
dt_dis_coloc <- rbindlist(res_dis, use.names = TRUE, fill = TRUE)
fwrite(dt_dis_coloc, file.path(CFG$out_dir, "Coloc04d_03_Independent_Disease_vs_Disease.csv"))
if (nrow(dt_dis_coloc) > 0) print(dt_dis_coloc)

# ------------------------------------------------------------------------------
# 9. COMPLETE EFFECT-DIRECTION CHAIN: 4 GTEx TISSUES + eQTLGen + 5 LIPIDS + OUTCOMES
# ------------------------------------------------------------------------------
cat("\n=== [Block 4] Verifying Complete Effect-Direction Chain (rs1535-G & rs174546-T) ===\n")

CHAIN_SNPS <- data.table(
  SNP = c("rs1535", "rs174546"),
  pos = c(61830500L, 61802358L),
  ref_al = c("A", "C"),
  eff_al = c("G", "T")
)
align_val <- function(ea_obs, oa_obs, val_obs, tgt_ea, tgt_oa) {
  ea_obs <- toupper(ea_obs); oa_obs <- toupper(oa_obs)
  if (ea_obs == tgt_ea && oa_obs == tgt_oa) return(val_obs)
  if (ea_obs == tgt_oa && oa_obs == tgt_ea) return(-val_obs)
  NA_real_
}

dir_rows <- list()

# 9A. All 4 GTEx v8 tissues (FADS1, FADS2, TMEM258)
raw_gtex_list <- list(Liver = eq_liver$raw, Whole_Blood = eq_blood$raw,
                      Sigmoid = eq_sig$raw, Transverse = eq_trn$raw)
for (t_nm in names(raw_gtex_list)) {
  gr <- raw_gtex_list[[t_nm]]
  if (is.null(gr)) next
  sub <- gr[position %in% CHAIN_SNPS$pos & gene_symbol %chin% c("FADS1", "FADS2", "TMEM258")]
  sub <- merge(sub, CHAIN_SNPS, by.x = "position", by.y = "pos")
  for (i in seq_len(nrow(sub))) {
    r <- sub[i]
    b_al <- align_val(r$alt, r$ref, r$beta, r$eff_al, r$ref_al)
    dir_rows[[length(dir_rows) + 1L]] <- data.table(
      SNP = r$SNP, Effect_Allele = r$eff_al, Layer = paste0("GTEx_v8_", t_nm),
      Trait = r$gene_symbol, Metric = "Beta", Aligned_Value = b_al, SE = r$se,
      P = r$pvalue, N = as.integer(round(r$an / 2))
    )
  }
}

# 9B. eQTLGen Whole Blood (N ~ 31,684) — Single-SNP directional check ONLY (NOT for coloc!)
if (file.exists(EQTLGEN_FDR_GZ)) {
  cat("Checking rs1535 & rs174546 direction in eQTLGen Whole Blood (single-SNP lookup only)...\n")
  eqg <- fread(EQTLGEN_FDR_GZ,
               select = c("SNP", "AssessedAllele", "OtherAllele", "Zscore", "GeneSymbol", "Pvalue", "NrSamples"),
               showProgress = FALSE)
  eqg <- eqg[SNP %chin% CHAIN_SNPS$SNP & GeneSymbol %chin% TARGET_GENES$gene_symbol]
  eqg <- merge(eqg, CHAIN_SNPS, by = "SNP")
  for (i in seq_len(nrow(eqg))) {
    r <- eqg[i]
    z_al <- align_val(r$AssessedAllele, r$OtherAllele, r$Zscore, r$eff_al, r$ref_al)
    dir_rows[[length(dir_rows) + 1L]] <- data.table(
      SNP = r$SNP, Effect_Allele = r$eff_al, Layer = "eQTLGen_Whole_Blood",
      Trait = r$GeneSymbol, Metric = "Zscore", Aligned_Value = z_al, SE = NA_real_,
      P = r$Pvalue, N = as.integer(r$NrSamples)
    )
  }
}

# 9C. All 5 CLSA Lipids (exact rs1535 & rs174546 from full GRCh38 GWAS slices)
for (lkey in names(lipid_raw_c11)) {
  dl <- lipid_raw_c11[[lkey]]
  sub <- dl[base_pair_location %in% CHAIN_SNPS$pos]
  sub <- merge(sub, CHAIN_SNPS, by.x = "base_pair_location", by.y = "pos")
  for (i in seq_len(nrow(sub))) {
    r <- sub[i]
    b_al <- align_val(r$effect_allele, r$other_allele, r$beta, r$eff_al, r$ref_al)
    dir_rows[[length(dir_rows) + 1L]] <- data.table(
      SNP = r$SNP, Effect_Allele = r$eff_al, Layer = "CLSA_Lipid_GWAS",
      Trait = lkey, Metric = "Beta", Aligned_Value = b_al, SE = r$standard_error,
      P = r$p_value, N = lipids[[lkey]]$meta$N
    )
  }
}

# 9D. GCST90255675 CRC & FinnGen R13 Outcomes
if (!is.null(gcst_raw_chr11)) {
  sub <- gcst_raw_chr11[pos %in% CHAIN_SNPS$pos]
  sub <- merge(sub, CHAIN_SNPS, by = "pos")
  for (i in seq_len(nrow(sub))) {
    r <- sub[i]
    b_al <- align_val(r$alt, r$ref, r$beta, r$eff_al, r$ref_al)
    dir_rows[[length(dir_rows) + 1L]] <- data.table(
      SNP = r$SNP, Effect_Allele = r$eff_al, Layer = "GCST90255675_Outcome",
      Trait = "European_CRC_Meta", Metric = "logOR", Aligned_Value = b_al, SE = r$se,
      P = r$pval, N = GCST_CRC_NCASE + GCST_CRC_NCTRL
    )
  }
}
for (epc in c("C3_COLORECTAL", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON")) {
  ep_info <- FG_ENDPOINTS[code == epc]
  sub <- chr11_fg[[epc]][pos %in% CHAIN_SNPS$pos]
  sub <- merge(sub, CHAIN_SNPS, by = "pos")
  for (i in seq_len(nrow(sub))) {
    r <- sub[i]
    b_al <- align_val(r$alt, r$ref, r$beta, r$eff_al, r$ref_al)
    dir_rows[[length(dir_rows) + 1L]] <- data.table(
      SNP = r$SNP, Effect_Allele = r$eff_al, Layer = "FinnGen_R13_Outcome",
      Trait = epc, Metric = "logOR", Aligned_Value = b_al, SE = r$sebeta,
      P = r$pval, N = ep_info$n_total
    )
  }
}

dt_dir <- rbindlist(dir_rows)
fwrite(dt_dir, file.path(CFG$out_dir, "Coloc04d_04_Complete_Direction_Chain_4Tissues_eQTLGen_5Lipids.csv"))
cat("\n--- Complete Direction Chain for rs174546-T (AF ~0.41) ---\n")
print(dt_dir[SNP == "rs174546", .(Layer, Trait = substr(Trait, 1, 34), Metric,
                                  Val = round(Aligned_Value, 4), P = signif(P, 3), N)])

# ------------------------------------------------------------------------------
# 10. EXPORT CONSOLIDATED EXCEL BUNDLE
# ------------------------------------------------------------------------------
out_files_4d <- list(
  MultiTissue_eQTL_Coloc = file.path(CFG$out_dir, "Coloc04d_01_MultiTissue_eQTL_vs_Outcomes.csv"),
  CLSA_5Lipids_Coloc     = file.path(CFG$out_dir, "Coloc04d_02_CLSA_Lipids_vs_Outcomes_and_FADS1.csv"),
  Indep_Disease_Coloc    = file.path(CFG$out_dir, "Coloc04d_03_Independent_Disease_vs_Disease.csv"),
  Direction_Chain_Full   = file.path(CFG$out_dir, "Coloc04d_04_Complete_Direction_Chain_4Tissues_eQTLGen_5Lipids.csv")
)
tabs_4d <- lapply(out_files_4d[file.exists(unlist(out_files_4d))], fread)
xlsx_4d <- file.path(CFG$out_dir, "FinnGen_R13_MultiTissue_and_Lipid_ColocSuSiE.xlsx")
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(tabs_4d, path = xlsx_4d)
  cat("\n✅ Saved consolidated Excel bundle:", xlsx_4d, "\n")
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tabs_4d, file = xlsx_4d)
  cat("\n✅ Saved consolidated Excel bundle:", xlsx_4d, "\n")
}

cat(sprintf("=== [Step 04d] Completed in %.1f seconds ===\n", (proc.time() - t0)[["elapsed"]]))
