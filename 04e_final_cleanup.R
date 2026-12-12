# ==============================================================================
# 04e_final_cleanup.R
# Final Pre-Submission Cleanup & Verification Script (~1-2 minutes)
#
# Resolves the final 3 data-consistency items before manuscript rewriting:
#   Part 1: GCST90255675 Unified Clean Re-Extraction & SNP Availability Log
#           - Re-runs ALL 96 MVP discovery traits + 6 ratio constituents against
#             GCST90255675_buildGRCh37.tsv under a single strict no-proxy
#             harmonise_data(..., action = 2) pipeline (5e-6, post-FADS, and 5e-8).
#           - Outputs a SNP-level exclusion log explaining exact discrepancies
#             (e.g., Citrulline/ornithine 18 vs 13 SNPs, Phosphate/sulfate, AA)
#             and recomputes unified BH-FDR across all 96 discovery traits.
#   Part 2: Liver FADS1 vs FADS3 95% SuSiE Credible Set Overlap & Direct Coloc
#           - Extracts full 95% SuSiE CS variant lists & PIPs for Liver FADS1,
#             Liver FADS3, Sigmoid FADS1, and all 4 disease outcomes.
#           - Computes CS Jaccard index, Overlap coefficient, pairwise LD r2
#             with rs174546 / rs1535, and direct coloc.susie(FADS1_Liver, FADS3_Liver).
#   Part 3: Updates Direction_Chain_Full with FADS3 across all 4 GTEx v8 tissues
#           (formally recording Liver FADS3 beta = -0.3435 / -0.3680 in the table).
# ==============================================================================

source("00_config_and_helpers.R")
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
})

# ------------------------------------------------------------------------------
# 1. FILE PATHS (EDIT ONLY IF FILES ARE NOT IN WORKING DIRECTORY)
# ------------------------------------------------------------------------------
LD_RDS_PATH      <- "chr11_FADS_nygc38.rds"
GCST_CRC_TSV     <- "GCST90255675_buildGRCh37.tsv"
GTEX_LIVER_GZ    <- "Liver.tsv.gz"
GTEX_BLOOD_TSV   <- "Whole_Blood_chr5_11.tsv"
GTEX_SIGMOID_TSV <- "colon_sigmoid_chr5_and_11.tsv"
GTEX_TRANS_TSV   <- "colon_transverse_chr5_and_11.tsv"

GCST_CRC_NCASE   <- 78473L
GCST_CRC_NCTRL   <- 107143L

t0 <- proc.time()
cat("=== [Step 04e] Starting Final Pre-Submission Cleanup & Verification ===\n")

# Load cached Step 01-03 objects
cache_exp <- readRDS(file.path(CFG$cache_dir, "exposure_annotated_grch38.rds"))
chr11_fg  <- readRDS(file.path(CFG$cache_dir, "finngen_chr11_coloc_regions.rds"))
master_dt <- fread(file.path(CFG$out_dir, "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv"))

exp_annot <- cache_exp$exp_annot
id_dt     <- cache_exp$id_dt
fads_snps <- cache_exp$fads_snps

# ==============================================================================
# PART 1: GCST90255675 UNIFIED CLEAN RE-EXTRACTION & SNP AVAILABILITY LOG
# ==============================================================================
cat("\n--- [Part 1] Unified Clean GCST90255675 Re-Extraction & SNP Availability Audit ---\n")

if (!file.exists(GCST_CRC_TSV)) stop("Missing file: ", GCST_CRC_TSV)

sub96_dt  <- master_dt[stratum != "Not_CRC_nominal"]
sub96_ids <- unique(sub96_dt$id.exposure)
const_ids <- unique(c(RATIO_DECOMP_MAP$ratio_id, RATIO_DECOMP_MAP$num_id, RATIO_DECOMP_MAP$den_id))
all_tgt_ids <- unique(c(sub96_ids, const_ids))

# Also load old nsnp_ext from Supplementary_Tables_JTM_Final_v3.xlsx if available
old_s3_nsnp <- NULL
if (file.exists(CFG$supp_v3_xlsx)) {
  s3_raw <- as.data.table(read_excel(CFG$supp_v3_xlsx, sheet = "Table S3", skip = 3))
  s3_raw <- s3_raw[grepl("^GCST", id.exposure)]
  old_s3_nsnp <- s3_raw[, .(
    id.exposure,
    old_nsnp_ext = as.numeric(nsnp_ext),
    old_or_ext   = as.numeric(or_ext),
    old_p_ext    = as.numeric(p_ext),
    old_fdr_96   = as.numeric(fdr_ext_96)
  )]
}

# Target SNPs across all 96 discovery traits + ratio constituents
tgt_snps <- unique(exp_annot[id.exposure %chin% all_tgt_ids & pval.exposure < 5e-6, SNP])

# Read GCST90255675 once for both Part 1 (rsID match) and Part 2 (Chr 11 coloc)
fg_ref_c11 <- chr11_fg[["C3_COLORECTAL"]][!is.na(rsids) & rsids != "", .(pos = as.integer(pos), rsids)]
sp_rs <- strsplit(fg_ref_c11$rsids, ",", fixed = TRUE)
rs_to_pos38 <- data.table(
  rsid = unlist(sp_rs, use.names = FALSE),
  pos  = rep(fg_ref_c11$pos, lengths(sp_rs))
)[!duplicated(rsid)]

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

sel_cols <- as.character(na.omit(c(c_snp, c_ea, c_oa, c_b, c_se, c_p, c_eaf)))
cat(sprintf("Reading %s (columns: %s)...\n", GCST_CRC_TSV, paste(sel_cols, collapse = ", ")))
g_all <- fread(GCST_CRC_TSV, select = sel_cols, showProgress = FALSE)
setnames(g_all, old = c_snp, new = "rsid")

g_mr_sub <- g_all[rsid %chin% tgt_snps]
g_c11    <- merge(g_all[rsid %chin% rs_to_pos38$rsid], rs_to_pos38, by = "rsid")
rm(g_all); gc(FALSE)

# Deduplicate outcome rows by rsid keeping smallest p-value
setorderv(g_mr_sub, c("rsid", c_p))
g_mr_sub <- g_mr_sub[!duplicated(rsid)]

out_gcst_df <- data.frame(
  SNP                   = as.character(g_mr_sub$rsid),
  effect_allele.outcome = toupper(as.character(g_mr_sub[[c_ea]])),
  other_allele.outcome  = toupper(as.character(g_mr_sub[[c_oa]])),
  beta.outcome          = as.numeric(g_mr_sub[[c_b]]),
  se.outcome            = as.numeric(g_mr_sub[[c_se]]),
  pval.outcome          = as.numeric(g_mr_sub[[c_p]]),
  eaf.outcome           = if (!is.na(c_eaf)) as.numeric(g_mr_sub[[c_eaf]]) else NA_real_,
  outcome               = "GCST90255675_CRC",
  id.outcome            = "GCST90255675_CRC",
  mr_keep.outcome       = TRUE,
  stringsAsFactors      = FALSE
)

mr_rows  <- vector("list", length(all_tgt_ids))
log_rows <- list()

for (k in seq_along(all_tgt_ids)) {
  tid <- all_tgt_ids[k]
  es_dt <- exp_annot[id.exposure == tid & pval.exposure < 5e-6]
  if (nrow(es_dt) == 0L) next
  es_df <- as.data.frame(es_dt)

  # Harmonize under strict action = 2 (no LD proxies)
  h_all <- suppressMessages(TwoSampleMR::harmonise_data(es_df, out_gcst_df, action = 2))
  h_keep <- h_all[h_all$mr_keep, , drop = FALSE]

  # Build exact SNP-level availability & exclusion audit for every IV of this trait
  present_vec <- es_dt$SNP %chin% out_gcst_df$SNP
  h_match_idx <- match(es_dt$SNP, h_all$SNP)
  mr_keep_vec <- ifelse(is.na(h_match_idx), FALSE, as.logical(h_all$mr_keep[h_match_idx]))
  pal_vec     <- ifelse(is.na(h_match_idx), FALSE, as.logical(h_all$palindromic[h_match_idx]))
  amb_vec     <- ifelse(is.na(h_match_idx), FALSE, as.logical(h_all$ambiguous[h_match_idx]))
  rem_vec     <- ifelse(is.na(h_match_idx), FALSE, as.logical(h_all$remove[h_match_idx]))

  reason_vec <- fifelse(
    !present_vec, "Missing_in_GCST90255675_file",
    fifelse(mr_keep_vec, "Kept_in_action2",
      fifelse(pal_vec & amb_vec, "Dropped_palindromic_ambiguous_EAF_action2",
        fifelse(rem_vec, "Dropped_incompatible_alleles_or_action2", "Dropped_other")))
  )

  log_rows[[k]] <- data.table(
    id.exposure       = tid,
    Metabolite_Trait  = id_dt[id.exposure == tid, Metabolite_Trait][1],
    SNP               = es_dt$SNP,
    chrom_grch38      = es_dt$chrom_grch38,
    pos_grch38        = es_dt$pos_grch38,
    in_FADS           = es_dt$in_FADS_region,
    ea_exp            = es_dt$effect_allele.exposure,
    oa_exp            = es_dt$other_allele.exposure,
    eaf_exp           = es_dt$eaf.exposure,
    pval_exp          = es_dt$pval.exposure,
    present_in_GCST   = present_vec,
    ea_out            = ifelse(is.na(h_match_idx), NA_character_, as.character(h_all$effect_allele.outcome[h_match_idx])),
    oa_out            = ifelse(is.na(h_match_idx), NA_character_, as.character(h_all$other_allele.outcome[h_match_idx])),
    eaf_out           = ifelse(is.na(h_match_idx), NA_real_, as.numeric(h_all$eaf.outcome[h_match_idx])),
    palindromic       = pal_vec,
    ambiguous         = amb_vec,
    mr_keep           = mr_keep_vec,
    status_reason     = reason_vec
  )

  # Compute unified IVW (all kept, post-FADS, and 5e-8)
  ivw_all <- run_ivw_or_wald(h_keep$beta.exposure, h_keep$beta.outcome, h_keep$se.exposure, h_keep$se.outcome)
  in_f    <- h_keep$SNP %chin% fads_snps
  ivw_nf  <- run_ivw_or_wald(h_keep$beta.exposure[!in_f], h_keep$beta.outcome[!in_f],
                             h_keep$se.exposure[!in_f],   h_keep$se.outcome[!in_f])
  k58     <- h_keep$pval.exposure < 5e-8
  ivw_58  <- run_ivw_or_wald(h_keep$beta.exposure[k58], h_keep$beta.outcome[k58],
                             h_keep$se.exposure[k58],   h_keep$se.outcome[k58])

  m_row <- master_dt[id.exposure == tid]
  mr_rows[[k]] <- data.table(
    id.exposure        = tid,
    Metabolite_Trait   = id_dt[id.exposure == tid, Metabolite_Trait][1],
    stratum            = if (nrow(m_row) == 1L) m_row$stratum else "Constituent",
    mvp_nsnp           = if (nrow(m_row) == 1L) m_row$nsnp_shared else NA_integer_,
    mvp_b_crc          = if (nrow(m_row) == 1L) m_row$b_crc else NA_real_,
    n_iv_exposure_5e6  = nrow(es_dt),
    n_present_in_GCST  = sum(present_vec),
    n_dropped_pal_amb  = sum(reason_vec == "Dropped_palindromic_ambiguous_EAF_action2"),
    n_dropped_incomp   = sum(reason_vec == "Dropped_incompatible_alleles_or_action2"),
    nsnp_clean         = ivw_all$nsnp,
    b_clean            = ivw_all$b,
    se_clean           = ivw_all$se,
    or_clean           = exp(ivw_all$b),
    or_clean_lci       = exp(ivw_all$b - 1.959964 * ivw_all$se),
    or_clean_uci       = exp(ivw_all$b + 1.959964 * ivw_all$se),
    p_clean            = ivw_all$p,
    q_p_clean          = ivw_all$q_p,
    nsnp_in_FADS_clean = sum(in_f),
    nsnp_noFADS_clean  = ivw_nf$nsnp,
    or_noFADS_clean    = exp(ivw_nf$b),
    p_noFADS_clean     = ivw_nf$p,
    nsnp_5e8_clean     = ivw_58$nsnp,
    or_5e8_clean       = exp(ivw_58$b),
    p_5e8_clean        = ivw_58$p
  )
}

snp_log_dt <- rbindlist(log_rows, use.names = TRUE, fill = TRUE)
mr_clean_dt <- rbindlist(mr_rows, use.names = TRUE, fill = TRUE)

# Recompute unified BH-FDR strictly within the 96 MVP discovery traits
mr_clean_dt[, fdr_clean_96 := NA_real_]
idx_96 <- which(mr_clean_dt$id.exposure %chin% sub96_ids)
mr_clean_dt$fdr_clean_96[idx_96] <- p.adjust(mr_clean_dt$p_clean[idx_96], method = "BH")
mr_clean_dt[, dir_match_mvp := (sign(mvp_b_crc) == sign(b_clean))]

if (!is.null(old_s3_nsnp)) {
  mr_clean_dt <- merge(mr_clean_dt, old_s3_nsnp, by = "id.exposure", all.x = TRUE)
  mr_clean_dt[, nsnp_diff_old_vs_clean := old_nsnp_ext - nsnp_clean]
}

fwrite(snp_log_dt,  file.path(CFG$out_dir, "Cleanup04e_01_GCST90255675_SNP_Availability_Log.csv"))
fwrite(mr_clean_dt, file.path(CFG$out_dir, "Cleanup04e_02_GCST90255675_Unified_MR_96plusConstituents.csv"))

# Print audit summary for key traits & discrepancies
focus_ids <- c("GCST90200899", "GCST90200825", "GCST90200358", "GCST90200979", "GCST90200740",
               "GCST90200232", "GCST90200529", "GCST90200423", "GCST90199782", "GCST90199987", "GCST90200218")
cat("\n--- Comparison: Old Table S3 vs Unified Strict action=2 Clean Extraction ---\n")
cols_disp <- intersect(c("id.exposure", "stratum", "old_nsnp_ext", "nsnp_clean", "n_present_in_GCST",
                         "n_dropped_pal_amb", "old_p_ext", "p_clean", "old_fdr_96", "fdr_clean_96"),
                       names(mr_clean_dt))
print(mr_clean_dt[id.exposure %chin% focus_ids, ..cols_disp])

cat("\n--- Exact Dropped SNPs for GCST90200899 (Citrulline/ornithine), GCST90200825 (Phos/Sulf) & GCST90200358 (AA) ---\n")
print(snp_log_dt[id.exposure %chin% c("GCST90200899", "GCST90200825", "GCST90200358") & !mr_keep,
                 .(id.exposure, SNP, ea_exp, oa_exp, eaf_exp = round(eaf_exp, 3),
                   present_in_GCST, palindromic, status_reason)])

cat(sprintf("\nUnified 96-trait GCST90255675 summary: dir-concordant P<0.05 = %d/96 (FDR<0.05 = %d/96)\n",
            sum(mr_clean_dt[idx_96]$dir_match_mvp & mr_clean_dt[idx_96]$p_clean < 0.05, na.rm = TRUE),
            sum(mr_clean_dt[idx_96]$dir_match_mvp & mr_clean_dt[idx_96]$fdr_clean_96 < 0.05, na.rm = TRUE)))
print(mr_clean_dt[idx_96, .(
  n = .N,
  Rep_nom_clean     = sum(dir_match_mvp & p_clean < 0.05, na.rm = TRUE),
  Rep_FDR_clean     = sum(dir_match_mvp & fdr_clean_96 < 0.05, na.rm = TRUE),
  Rep_noFADS_clean  = sum(dir_match_mvp & p_noFADS_clean < 0.05, na.rm = TRUE)
), by = stratum])

# ==============================================================================
# PART 2: LIVER FADS1 vs FADS3 95% SuSiE CREDIBLE SET OVERLAP & PAIRWISE LD
# ==============================================================================
cat("\n--- [Part 2] Liver FADS1 vs FADS3 95% SuSiE Credible Set Overlap & Direct Coloc ---\n")

if (!file.exists(LD_RDS_PATH)) stop("Missing LD RDS: ", LD_RDS_PATH)
ld_obj <- readRDS(LD_RDS_PATH)

ld_af   <- colMeans(ld_obj$gt, na.rm = TRUE) / 2.0
ld_maf  <- pmin(ld_af, 1.0 - ld_af)
ld_sd   <- apply(ld_obj$gt, 2, sd, na.rm = TRUE)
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

# Attach rsIDs from FinnGen Chr 11 slice for human-readable CS tables
pos_to_rs <- chr11_fg[["C3_COLORECTAL"]][!is.na(rsids) & rsids != "", .(pos = as.integer(pos), rsid_fg = rsids)][!duplicated(pos)]
ld_meta <- merge(ld_meta, pos_to_rs, by = "pos", all.x = TRUE)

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
  m <- m[!(is_pal & is.finite(af_al) & abs(af_al - ld_af) > 0.20)]
  m[, maf_al := fifelse(is.finite(af_al) & af_al > 0 & af_al < 1, pmin(af_al, 1.0 - af_al), ld_maf)]
  m[, .(snp_id, ld_idx, pos, rsid_fg, beta = beta_al, se, varbeta = se^2, z = beta_al / se, maf = maf_al)]
}

# Load Liver FADS1 & FADS3, Sigmoid FADS1, and 4 disease outcomes
load_one_gene <- function(tsv_path, ensg_id) {
  g <- fread(tsv_path,
             select = c("gene_id", "chromosome", "position", "ref", "alt", "beta", "se", "pvalue", "ac", "an", "maf"),
             showProgress = FALSE)
  g[, gene_clean := sub("\\..*$", "", as.character(gene_id))]
  sub <- g[as.character(chromosome) == "11" & position >= CFG$coloc_start & position <= CFG$coloc_end & gene_clean == ensg_id]
  af_v  <- ifelse(is.finite(sub$an) & sub$an > 0, sub$ac / sub$an, sub$maf)
  n_est <- as.integer(round(median(sub$an, na.rm = TRUE) / 2))
  list(dt = align_to_nygc(sub[, .(pos = position, ref, alt, beta, se, af_alt = af_v)]),
       meta = list(type = "quant", N = n_est))
}

tr_list <- list()
tr_list[["FADS1_Liver"]]   <- load_one_gene(GTEX_LIVER_GZ,    "ENSG00000149485")
tr_list[["FADS3_Liver"]]   <- load_one_gene(GTEX_LIVER_GZ,    "ENSG00000221968")
tr_list[["FADS1_Sigmoid"]] <- load_one_gene(GTEX_SIGMOID_TSV, "ENSG00000149485")

for (epc in c("C3_COLORECTAL", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON")) {
  raw_fg <- chr11_fg[[epc]]
  ep_info <- FG_ENDPOINTS[code == epc]
  tr_list[[paste0("FG_", epc)]] <- list(
    dt   = align_to_nygc(raw_fg[, .(pos, ref, alt, beta, se = sebeta, af_alt)]),
    meta = list(type = "cc", N = ep_info$n_total, s = ep_info$ncase / ep_info$n_total)
  )
}

gcst_raw_c11 <- data.table(
  pos    = as.integer(g_c11$pos),
  ref    = toupper(as.character(g_c11[[c_oa]])),
  alt    = toupper(as.character(g_c11[[c_ea]])),
  beta   = as.numeric(g_c11[[c_b]]),
  se     = as.numeric(g_c11[[c_se]]),
  af_alt = if (!is.na(c_eaf)) as.numeric(g_c11[[c_eaf]]) else NA_real_
)
tr_list[["GCST90255675_CRC"]] <- list(
  dt   = align_to_nygc(gcst_raw_c11),
  meta = list(type = "cc", N = GCST_CRC_NCASE + GCST_CRC_NCTRL,
              s = GCST_CRC_NCASE / (GCST_CRC_NCASE + GCST_CRC_NCTRL))
)

# Restrict to exact common SNP set across all 7 traits so 95% CS variant lists are 100% directly comparable
common_snps <- Reduce(intersect, lapply(tr_list, function(x) x$dt$snp_id))
ref_common  <- tr_list[["FADS1_Liver"]]$dt[snp_id %chin% common_snps][order(pos)]
cat(sprintf("Common aligned Chr 11 SNP set across all 7 traits for CS comparison: %d SNPs.\n", nrow(ref_common)))

gt_common <- ld_obj$gt[, ref_common$ld_idx, drop = FALSE]
R_common  <- cor(gt_common)
rownames(R_common) <- colnames(R_common) <- ref_common$snp_id

# Identify rs174546 (61802358) and rs1535 (61830500) columns in R_common
idx_174546 <- which(ref_common$pos == 61802358L)[1]
idx_1535   <- which(ref_common$pos == 61830500L)[1]

# Run kriging_rss QC + runsusie(L=10, coverage=0.95) for each of the 7 traits
susie_fits <- list()
cs_variant_rows <- list()

for (tnm in names(tr_list)) {
  d_sub <- tr_list[[tnm]]$dt[match(ref_common$snp_id, snp_id)]
  meta  <- tr_list[[tnm]]$meta

  kr <- tryCatch(suppressWarnings(susieR::kriging_rss(d_sub$z, R_common, n = meta$N)$conditional_dist), error = function(e) NULL)
  bad <- if (!is.null(kr)) which(is.finite(kr$logLR) & kr$logLR > 2 & abs(kr$z) > 2) else integer(0)
  keep_i <- if (length(bad) > 0L) setdiff(seq_len(nrow(d_sub)), bad) else seq_len(nrow(d_sub))

  d_qc <- d_sub[keep_i]
  R_qc <- R_common[keep_i, keep_i, drop = FALSE]

  ds <- list(beta = d_qc$beta, varbeta = d_qc$varbeta, snp = d_qc$snp_id,
             position = d_qc$pos, MAF = d_qc$maf, N = meta$N, type = meta$type, LD = R_qc)
  if (meta$type == "cc") ds$s <- meta$s else ds$sdY <- 1

  sf <- suppressWarnings(suppressMessages(coloc::runsusie(ds, L = 10, coverage = 0.95, max_iter = 200)))
  susie_fits[[tnm]] <- list(fit = sf, d_qc = d_qc, kriging_dropped = length(bad))

  n_cs <- if (!is.null(sf$sets$cs)) length(sf$sets$cs) else 0L
  cat(sprintf("  %-24s: kriging_dropped=%d | n_CS=%d", tnm, length(bad), n_cs))
  if (n_cs > 0L) {
    for (cs_nm in names(sf$sets$cs)) {
      v_idx  <- sf$sets$cs[[cs_nm]]
      v_snps <- d_qc$snp_id[v_idx]
      v_pips <- as.numeric(sf$pip[v_idx])
      ord    <- order(-v_pips)
      v_idx  <- v_idx[ord]; v_snps <- v_snps[ord]; v_pips <- v_pips[ord]

      r2_174 <- if (!is.na(idx_174546)) (R_common[v_snps, ref_common$snp_id[idx_174546]])^2 else NA_real_
      r2_153 <- if (!is.na(idx_1535))   (R_common[v_snps, ref_common$snp_id[idx_1535]])^2   else NA_real_

      cs_variant_rows[[length(cs_variant_rows) + 1L]] <- data.table(
        Trait            = tnm,
        CS_ID            = cs_nm,
        CS_Size          = length(v_snps),
        Rank_in_CS       = seq_along(v_snps),
        snp_id           = v_snps,
        pos              = d_qc$pos[v_idx],
        rsid             = d_qc$rsid_fg[v_idx],
        PIP              = v_pips,
        z_stat           = d_qc$z[v_idx],
        r2_with_rs174546 = as.numeric(r2_174),
        r2_with_rs1535   = as.numeric(r2_153)
      )
      cat(sprintf(" | %s size=%d (top=%s [%s], PIP=%.3f, r2_rs174546=%.3f)",
                  cs_nm, length(v_snps), d_qc$rsid_fg[v_idx[1]], v_snps[1], v_pips[1], as.numeric(r2_174[1])))
    }
  }
  cat("\n")
}

cs_var_dt <- rbindlist(cs_variant_rows, use.names = TRUE, fill = TRUE)
fwrite(cs_var_dt, file.path(CFG$out_dir, "Cleanup04e_03a_SuSiE_95CS_Variant_Lists.csv"))

# Compute pairwise CS overlap metrics (Jaccard, Overlap Coeff, top-PIP LD r2, direct coloc.susie PP.H4)
pairs_cs <- list(
  c("FADS1_Liver",   "FADS3_Liver"),
  c("FADS1_Liver",   "FADS1_Sigmoid"),
  c("FADS3_Liver",   "FADS1_Sigmoid"),
  c("FADS1_Liver",   "GCST90255675_CRC"),
  c("FADS3_Liver",   "GCST90255675_CRC"),
  c("FADS1_Liver",   "FG_C3_COLORECTAL"),
  c("FADS3_Liver",   "FG_C3_COLORECTAL"),
  c("FADS1_Liver",   "FG_CD2_BENIGN_COLORECANI"),
  c("FADS3_Liver",   "FG_CD2_BENIGN_COLORECANI"),
  c("FADS1_Liver",   "FG_CD2_BENIGN_COLON"),
  c("FADS3_Liver",   "FG_CD2_BENIGN_COLON"),
  c("FADS1_Sigmoid", "GCST90255675_CRC")
)

overlap_rows <- list()
for (pr in pairs_cs) {
  t1 <- pr[1]; t2 <- pr[2]
  s1 <- cs_var_dt[Trait == t1 & CS_ID == "L1"]
  s2 <- cs_var_dt[Trait == t2 & CS_ID == "L1"]
  if (nrow(s1) == 0L || nrow(s2) == 0L) next

  set1 <- s1$snp_id; set2 <- s2$snp_id
  inter <- intersect(set1, set2)
  uni   <- union(set1, set2)
  top1  <- s1$snp_id[1]; top2 <- s2$snp_id[1]
  r2_top <- (R_common[top1, top2])^2

  # Direct coloc.susie on the shared common-SNP fits
  cs_col <- tryCatch(
    suppressWarnings(suppressMessages(
      coloc::coloc.susie(susie_fits[[t1]]$fit, susie_fits[[t2]]$fit, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
    )),
    error = function(e) NULL
  )
  h4_dir <- if (!is.null(cs_col) && !is.null(cs_col$summary) && nrow(cs_col$summary) > 0L) max(cs_col$summary$PP.H4.abf) else NA_real_
  h3_dir <- if (!is.null(cs_col) && !is.null(cs_col$summary) && nrow(cs_col$summary) > 0L) cs_col$summary$PP.H3.abf[which.max(cs_col$summary$PP.H4.abf)] else NA_real_

  overlap_rows[[length(overlap_rows) + 1L]] <- data.table(
    Trait1              = t1,
    Trait2              = t2,
    CS1_size            = length(set1),
    CS2_size            = length(set2),
    Intersection_n      = length(inter),
    Union_n             = length(uni),
    Jaccard_index       = length(inter) / length(uni),
    Overlap_coeff       = length(inter) / min(length(set1), length(set2)),
    Pct_CS1_in_CS2      = 100 * length(inter) / length(set1),
    Pct_CS2_in_CS1      = 100 * length(inter) / length(set2),
    Top1_rsid           = s1$rsid[1],
    Top1_PIP            = s1$PIP[1],
    Top2_rsid           = s2$rsid[1],
    Top2_PIP            = s2$PIP[1],
    Top1_Top2_LD_r2     = as.numeric(r2_top),
    Top1_r2_rs174546    = s1$r2_with_rs174546[1],
    Top2_r2_rs174546    = s2$r2_with_rs174546[1],
    Direct_SuSiE_PP_H4  = h4_dir,
    Direct_SuSiE_PP_H3  = h3_dir
  )
}
overlap_dt <- rbindlist(overlap_rows)
fwrite(overlap_dt, file.path(CFG$out_dir, "Cleanup04e_03b_Liver_FADS1_vs_FADS3_CS_Overlap.csv"))

cat("\n=== Pairwise 95% SuSiE Credible Set Overlap (Liver FADS1 vs Liver FADS3 vs Sigmoid & Diseases) ===\n")
print(overlap_dt[, .(Trait1, Trait2, CS1 = CS1_size, CS2 = CS2_size, Inter = Intersection_n,
                     Jaccard = round(Jaccard_index, 3), OvCoef = round(Overlap_coeff, 3),
                     Top1 = Top1_rsid, Top2 = Top2_rsid, r2_tops = round(Top1_Top2_LD_r2, 3),
                     SuSiE_H4 = round(Direct_SuSiE_PP_H4, 3))])

# ==============================================================================
# PART 3: UPDATE DIRECTION_CHAIN_FULL WITH FADS3 ACROSS ALL 4 GTEx v8 TISSUES
# ==============================================================================
cat("\n--- [Part 3] Appending FADS3 Across All 4 GTEx v8 Tissues to Direction_Chain_Full ---\n")

dir_in_path <- file.path(CFG$out_dir, "Coloc04d_04_Complete_Direction_Chain_4Tissues_eQTLGen_5Lipids.csv")
dir_old <- if (file.exists(dir_in_path)) fread(dir_in_path) else data.table()

CHAIN_SNPS <- data.table(
  SNP    = c("rs1535", "rs174546"),
  pos    = c(61830500L, 61802358L),
  ref_al = c("A", "C"),
  eff_al = c("G", "T")
)
align_val <- function(ea_obs, oa_obs, val_obs, tgt_ea, tgt_oa) {
  ea_obs <- toupper(ea_obs); oa_obs <- toupper(oa_obs)
  if (ea_obs == tgt_ea && oa_obs == tgt_oa) return(val_obs)
  if (ea_obs == tgt_oa && oa_obs == tgt_ea) return(-val_obs)
  NA_real_
}

fads3_rows <- list()
gtex_paths <- list(
  Liver       = GTEX_LIVER_GZ,
  Whole_Blood = GTEX_BLOOD_TSV,
  Sigmoid     = GTEX_SIGMOID_TSV,
  Transverse  = GTEX_TRANS_TSV
)
for (t_nm in names(gtex_paths)) {
  fp <- gtex_paths[[t_nm]]
  if (!file.exists(fp)) next
  g <- fread(fp, select = c("gene_id", "chromosome", "position", "ref", "alt", "beta", "se", "pvalue", "an"),
             showProgress = FALSE)
  g[, gene_clean := sub("\\..*$", "", as.character(gene_id))]
  sub <- g[as.character(chromosome) == "11" & position %in% CHAIN_SNPS$pos & gene_clean == "ENSG00000221968"]
  sub <- merge(sub, CHAIN_SNPS, by.x = "position", by.y = "pos")
  for (i in seq_len(nrow(sub))) {
    r <- sub[i]
    b_al <- align_val(r$alt, r$ref, r$beta, r$eff_al, r$ref_al)
    fads3_rows[[length(fads3_rows) + 1L]] <- data.table(
      SNP           = r$SNP,
      Effect_Allele = r$eff_al,
      Layer         = paste0("GTEx_v8_", t_nm),
      Trait         = "FADS3",
      Metric        = "Beta",
      Aligned_Value = b_al,
      SE            = r$se,
      P             = r$pvalue,
      N             = as.integer(round(r$an / 2))
    )
  }
}
fads3_dt <- rbindlist(fads3_rows)
cat("Extracted FADS3 rows across 4 GTEx v8 tissues:\n")
print(fads3_dt)

dir_updated <- rbindlist(list(dir_old, fads3_dt), use.names = TRUE, fill = TRUE)
dir_updated <- unique(dir_updated, by = c("SNP", "Layer", "Trait"))
fwrite(dir_updated, file.path(CFG$out_dir, "Cleanup04e_04_Direction_Chain_Updated_with_FADS3.csv"))

# ==============================================================================
# EXPORT CONSOLIDATED EXCEL BUNDLE
# ==============================================================================
out_files_4e <- list(
  GCST_SNP_Log        = file.path(CFG$out_dir, "Cleanup04e_01_GCST90255675_SNP_Availability_Log.csv"),
  GCST_Unified_MR     = file.path(CFG$out_dir, "Cleanup04e_02_GCST90255675_Unified_MR_96plusConstituents.csv"),
  SuSiE_95CS_Variants = file.path(CFG$out_dir, "Cleanup04e_03a_SuSiE_95CS_Variant_Lists.csv"),
  Liver_FADS1_FADS3_CS = file.path(CFG$out_dir, "Cleanup04e_03b_Liver_FADS1_vs_FADS3_CS_Overlap.csv"),
  Direction_Chain_All = file.path(CFG$out_dir, "Cleanup04e_04_Direction_Chain_Updated_with_FADS3.csv")
)
tabs_4e <- lapply(out_files_4e[file.exists(unlist(out_files_4e))], fread)
xlsx_4e <- file.path(CFG$out_dir, "FinnGen_R13_Final_Cleanup_04e_Bundle.xlsx")
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(tabs_4e, path = xlsx_4e)
  cat("\n✅ Saved consolidated Excel bundle:", xlsx_4e, "\n")
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tabs_4e, file = xlsx_4e)
  cat("\n✅ Saved consolidated Excel bundle:", xlsx_4e, "\n")
}

cat(sprintf("=== [Step 04e] Completed in %.1f seconds ===\n", (proc.time() - t0)[["elapsed"]]))
