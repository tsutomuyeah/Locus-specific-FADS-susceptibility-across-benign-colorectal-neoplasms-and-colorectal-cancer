# ==============================================================================
# 07_build_complete_EJE_supplementary_tables.R
# One-Click Assembler for Complete EJE Supplementary Tables (S1 to S15)
#
# Run this script in your local R working directory (where finngen_R13_results/,
# finngen_R13_cache/, ST000284_Upgraded_Analysis_Results.xlsx, and
# EJE_Supplementary_Tables_Available.xlsx are located).
#
# It automatically merges all local analysis outputs (Steps 01-04e + ST000284)
# with the curated Table S1 (Data Sources) and Table S13 (STROBE-MR Checklist)
# into a single submission-ready Excel workbook:
#   EJE_Supplementary_Tables_S1_to_S15_COMPLETE.xlsx
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

# Prefer openxlsx for styled export; fall back to writexl if openxlsx is absent
USE_OPENXLSX <- requireNamespace("openxlsx", quietly = TRUE)
if (!USE_OPENXLSX && !requireNamespace("writexl", quietly = TRUE)) {
  stop("Please install either 'openxlsx' or 'writexl' to export Excel files.")
}

RES_DIR   <- "finngen_R13_results"
CACHE_DIR <- "finngen_R13_cache"
AVAIL_XLS <- "EJE_Supplementary_Tables_Available.xlsx"
OUT_XLSX  <- "EJE_Supplementary_Tables_S1_to_S15_COMPLETE.xlsx"

# Helper: find first existing path from candidate list
find_first <- function(cands) {
  hit <- cands[file.exists(cands)]
  if (length(hit) > 0L) hit[1] else NA_character_
}

# Helper: safely read CSV or specific Excel sheet as data.frame
read_csv_safe <- function(cands) {
  p <- find_first(cands)
  if (is.na(p)) return(NULL)
  as.data.frame(fread(p, showProgress = FALSE))
}

read_xlsx_sheet_safe <- function(cands, sheet_name) {
  p <- find_first(cands)
  if (is.na(p)) return(NULL)
  shs <- readxl::excel_sheets(p)
  if (!(sheet_name %in% shs)) return(NULL)
  as.data.frame(readxl::read_excel(p, sheet = sheet_name))
}

# Locate local bundle files (check both CWD and finngen_R13_results/)
p_val_xls  <- find_first(c("FinnGen_R13_Validation_Summary_Bundle.xlsx",
                           file.path(RES_DIR, "FinnGen_R13_Validation_Summary_Bundle.xlsx")))
p_4b_xls   <- find_first(c("FinnGen_R13_ColocSuSiE_and_Audit_Bundle.xlsx",
                           file.path(RES_DIR, "FinnGen_R13_ColocSuSiE_and_Audit_Bundle.xlsx")))
p_4c_xls   <- find_first(c("FinnGen_R13_Revision_Audits_and_GTEx_TPM.xlsx",
                           file.path(RES_DIR, "FinnGen_R13_Revision_Audits_and_GTEx_TPM.xlsx")))
p_4d_xls   <- find_first(c("FinnGen_R13_MultiTissue_and_Lipid_ColocSuSiE.xlsx",
                           file.path(RES_DIR, "FinnGen_R13_MultiTissue_and_Lipid_ColocSuSiE.xlsx")))
p_4e_xls   <- find_first(c("FinnGen_R13_Final_Cleanup_04e_Bundle.xlsx",
                           file.path(RES_DIR, "FinnGen_R13_Final_Cleanup_04e_Bundle.xlsx")))
p_st_xls   <- find_first(c("ST000284_Upgraded_Analysis_Results.xlsx",
                           file.path(RES_DIR, "ST000284_Upgraded_Analysis_Results.xlsx")))
p_avail    <- find_first(c(AVAIL_XLS, file.path(RES_DIR, AVAIL_XLS)))

cat("=== [Step 07] Assembling Complete EJE Supplementary Tables (S1–S15) ===\n")

sheets <- list()
log_df <- data.frame(Sheet = character(), Status = character(), Rows = integer(), Source = character(),
                     stringsAsFactors = FALSE)

add_sheet <- function(sh_name, df, src_label) {
  if (nchar(sh_name) > 31L) stop("Excel sheet name exceeds 31 chars: ", sh_name)
  if (!is.null(df) && nrow(df) > 0L) {
    sheets[[sh_name]] <<- df
    log_df <<- rbind(log_df, data.frame(Sheet = sh_name, Status = "OK", Rows = nrow(df),
                                        Source = src_label, stringsAsFactors = FALSE))
    cat(sprintf("  [OK]      %-31s (%5d rows) <- %s\n", sh_name, nrow(df), src_label))
  } else {
    log_df <<- rbind(log_df, data.frame(Sheet = sh_name, Status = "MISSING", Rows = 0L,
                                        Source = src_label, stringsAsFactors = FALSE))
    cat(sprintf("  [MISSING] %-31s <- expected in %s\n", sh_name, src_label))
  }
}

# ------------------------------------------------------------------------------
# Table S1: Data sources, sample sizes, Neff, overlap rho, Risteys notes
# ------------------------------------------------------------------------------
df_s1 <- read_xlsx_sheet_safe(c(p_avail), "Table_S1_Data_Sources")
add_sheet("Table_S1_Data_Sources", df_s1, "EJE_Supplementary_Tables_Available.xlsx")

# ------------------------------------------------------------------------------
# Table S2A & S2B: MVP 1,352 harmonized traits & 96 discovery stratification + rho sens
# ------------------------------------------------------------------------------
master_1352 <- read_csv_safe(c(file.path(RES_DIR, "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv"),
                               "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv"))
add_sheet("Table_S2A_All1352_Master", master_1352, "CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv")

s2b_96 <- if (!is.null(master_1352) && "stratum" %in% names(master_1352)) {
  master_1352[master_1352$stratum != "Not_CRC_nominal", , drop = FALSE]
} else NULL
add_sheet("Table_S2B_MVP96_Stratified", s2b_96, "CrossCohort_01_Master (96 MVP CRC-nominal)")

s2c_rho <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_05b_MVP_Diff_Rho0143_Sensitivity.csv")))
if (is.null(s2c_rho)) s2c_rho <- read_xlsx_sheet_safe(c(p_4c_xls, p_avail), "MVP_Rho0143_Sens")
if (is.null(s2c_rho)) s2c_rho <- read_xlsx_sheet_safe(c(p_avail), "Table_S2B_MVP_Rho_Sens")
add_sheet("Table_S2C_MVP_Rho_Sens", s2c_rho, "04c MVP_Rho0143_Sens")

# ------------------------------------------------------------------------------
# Table S3: Cross-cohort slopes/pi1, Unified GCST MR, Post-FADS R2/MDE, Power, AA Dissection
# ------------------------------------------------------------------------------
s3_slopes <- read_xlsx_sheet_safe(c(p_val_xls), "Slopes_Pi1_DiffRep")
add_sheet("Table_S3A_Slopes_Pi1_Audit", s3_slopes, "FinnGen_R13_Validation_Summary_Bundle.xlsx")

s3_fads_a <- read_xlsx_sheet_safe(c(p_val_xls), "FADS_Audit")
add_sheet("Table_S3B_FADS_Audit_Counts", s3_fads_a, "FinnGen_R13_Validation_Summary_Bundle.xlsx")

s3_gcst <- read_csv_safe(c(file.path(RES_DIR, "Cleanup04e_02_GCST90255675_Unified_MR_96plusConstituents.csv")))
if (is.null(s3_gcst)) s3_gcst <- read_xlsx_sheet_safe(c(p_4e_xls), "GCST_Unified_MR")
if (is.null(s3_gcst)) s3_gcst <- read_xlsx_sheet_safe(c(p_avail), "Table_S3A_GCST_Unified_MR")
add_sheet("Table_S3C_GCST_Unified_MR", s3_gcst, "04e GCST_Unified_MR (strict action=2)")

s3_mde <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_01_PostFADS_R2_F_MDE_Power.csv")))
if (is.null(s3_mde)) s3_mde <- read_xlsx_sheet_safe(c(p_4c_xls), "PostFADS_R2_MDE")
add_sheet("Table_S3D_PostFADS_R2_MDE", s3_mde, "04c PostFADS_R2_MDE")

s3_pwr <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_02_FinnGen_DiffPower_35CRCdiff.csv")))
if (is.null(s3_pwr)) s3_pwr <- read_xlsx_sheet_safe(c(p_4c_xls), "FG_DiffPower_35")
add_sheet("Table_S3E_FG_DiffPower_35", s3_pwr, "04c FG_DiffPower_35")

s3_aa <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_03a_Arachidonate_SNP_Dissection.csv")))
if (is.null(s3_aa)) s3_aa <- read_xlsx_sheet_safe(c(p_4c_xls), "AA_SNP_Dissect")
add_sheet("Table_S3F_AA_SNP_Dissect", s3_aa, "04c AA_SNP_Dissect")

s3_fvn <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_03b_FADS_vs_NonFADS_Summary.csv")))
if (is.null(s3_fvn)) s3_fvn <- read_xlsx_sheet_safe(c(p_4c_xls), "FADS_vs_NonFADS")
add_sheet("Table_S3G_FADS_vs_NonFADS", s3_fvn, "04c FADS_vs_NonFADS")

s3_rep3 <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_05a_Three_DiffReplicated_Traits.csv")))
if (is.null(s3_rep3)) s3_rep3 <- read_xlsx_sheet_safe(c(p_4c_xls), "DiffRep_3Traits")
add_sheet("Table_S3H_DiffRep_3Traits", s3_rep3, "04c DiffRep_3Traits")

# ------------------------------------------------------------------------------
# Table S4: Complete Chr 11 Colocalization (04b + 04d + 04e CS & Direction Chain)
# ------------------------------------------------------------------------------
s4_fg_gtex <- read_csv_safe(c(file.path(RES_DIR, "ColocSuSiE_01_FinnGenR13_and_GTEx_Chr11.csv"),
                              "ColocSuSiE_01_FinnGenR13_and_GTEx_Chr11.csv"))
if (is.null(s4_fg_gtex)) s4_fg_gtex <- read_xlsx_sheet_safe(c(p_4b_xls), "ColocSuSiE_FG_GTEx")
add_sheet("Table_S4A_Coloc_Colon_FG", s4_fg_gtex, "04b ColocSuSiE_FG_GTEx")

s4_mt <- read_csv_safe(c(file.path(RES_DIR, "Coloc04d_01_MultiTissue_eQTL_vs_Outcomes.csv")))
if (is.null(s4_mt)) s4_mt <- read_xlsx_sheet_safe(c(p_4d_xls), "MultiTissue_eQTL_Coloc")
add_sheet("Table_S4B_Coloc_MultiTissue", s4_mt, "04d MultiTissue_eQTL_Coloc (60 pairs)")

s4_lip <- read_csv_safe(c(file.path(RES_DIR, "Coloc04d_02_CLSA_Lipids_vs_Outcomes_and_FADS1.csv")))
if (is.null(s4_lip)) s4_lip <- read_xlsx_sheet_safe(c(p_4d_xls), "CLSA_5Lipids_Coloc")
add_sheet("Table_S4C_Coloc_5Lipids", s4_lip, "04d CLSA_5Lipids_Coloc (40 pairs)")

s4_dis <- read_csv_safe(c(file.path(RES_DIR, "Coloc04d_03_Independent_Disease_vs_Disease.csv")))
if (is.null(s4_dis)) s4_dis <- read_xlsx_sheet_safe(c(p_4d_xls), "Indep_Disease_Coloc")
add_sheet("Table_S4D_Coloc_Indep_Dis", s4_dis, "04d Indep_Disease_Coloc (3 pairs)")

s4_cs_ov <- read_csv_safe(c(file.path(RES_DIR, "Cleanup04e_03b_Liver_FADS1_vs_FADS3_CS_Overlap.csv")))
if (is.null(s4_cs_ov)) s4_cs_ov <- read_xlsx_sheet_safe(c(p_4e_xls), "Liver_FADS1_FADS3_CS")
add_sheet("Table_S4E_Liver_FADS1_FADS3", s4_cs_ov, "04e Liver_FADS1_FADS3_CS")

s4_cs_var <- read_csv_safe(c(file.path(RES_DIR, "Cleanup04e_03a_SuSiE_95CS_Variant_Lists.csv")))
if (is.null(s4_cs_var)) s4_cs_var <- read_xlsx_sheet_safe(c(p_4e_xls), "SuSiE_95CS_Variants")
add_sheet("Table_S4F_SuSiE_95CS_Vars", s4_cs_var, "04e SuSiE_95CS_Variants (205 rows)")

s4_dir <- read_csv_safe(c(file.path(RES_DIR, "Cleanup04e_04_Direction_Chain_Updated_with_FADS3.csv")))
if (is.null(s4_dir)) s4_dir <- read_xlsx_sheet_safe(c(p_4e_xls), "Direction_Chain_All")
add_sheet("Table_S4G_Direction_Chain", s4_dir, "04e Direction_Chain_All (62 rows)")

# ------------------------------------------------------------------------------
# Table S5: GTEx v8 54-tissue median TPM for 6 Chr 11 regional genes
# ------------------------------------------------------------------------------
s5_tpm <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_08_GTEx_v8_MultiTissue_MedianTPM_6Genes.csv")))
if (is.null(s5_tpm)) s5_tpm <- read_xlsx_sheet_safe(c(p_4c_xls), "GTEx_v8_TPM_6Genes")
add_sheet("Table_S5_GTEx_54Tissues_TPM", s5_tpm, "04c GTEx_v8_TPM_6Genes (54 tissues)")

# ------------------------------------------------------------------------------
# Table S6: Anatomical subsite heterogeneity (per-endpoint + pairwise rho + CovAdj Q)
# ------------------------------------------------------------------------------
s6_rs <- read_csv_safe(c(file.path(RES_DIR, "Subsite_01_rs1535_Across_All_FinnGenR13_Endpoints.csv")))
if (is.null(s6_rs)) s6_rs <- read_xlsx_sheet_safe(c(p_val_xls), "Subsite_rs1535")
add_sheet("Table_S6A_Subsite_rs1535", s6_rs, "Subsite_01_rs1535")

s6_mr <- read_csv_safe(c(file.path(RES_DIR, "Subsite_03_FADS1_Lipids_MR_Across_Subsites.csv")))
if (is.null(s6_mr)) s6_mr <- read_xlsx_sheet_safe(c(p_val_xls), "Subsite_FADS1_MR")
add_sheet("Table_S6B_Subsite_5LipidsMR", s6_mr, "Subsite_03_FADS1_Lipids_MR")

s6_rho <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_06a_Subsite_Pairwise_Rho.csv")))
if (is.null(s6_rho)) s6_rho <- read_xlsx_sheet_safe(c(p_4c_xls), "Subsite_PairRho")
add_sheet("Table_S6C_Subsite_PairRho", s6_rho, "04c Subsite_PairRho")

s6_het <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_06b_Subsite_CovAdjusted_Heterogeneity.csv")))
if (is.null(s6_het)) s6_het <- read_xlsx_sheet_safe(c(p_4c_xls), "Subsite_CovAdjHet")
add_sheet("Table_S6D_Subsite_CovAdjHet", s6_het, "04c Subsite_CovAdjHet")

# ------------------------------------------------------------------------------
# Table S7: Ratio constituent 3-cohort decomposition
# ------------------------------------------------------------------------------
s7_rat <- read_csv_safe(c(file.path(RES_DIR, "RevAudit_04_Ratio_Constituents_ThreeCohort.csv")))
if (is.null(s7_rat)) s7_rat <- read_xlsx_sheet_safe(c(p_4c_xls), "Ratio_Constit_3C")
add_sheet("Table_S7_Ratio_Constit_3C", s7_rat, "04c Ratio_Constit_3C")

# ------------------------------------------------------------------------------
# Tables S8-S12: ST000284 clinical serum metabolomics upgraded analysis results
# ------------------------------------------------------------------------------
if (!is.na(p_st_xls)) {
  st_sheets <- readxl::excel_sheets(p_st_xls)
  s_num <- 8L
  for (sh in st_sheets) {
    df_st <- as.data.frame(readxl::read_excel(p_st_xls, sheet = sh))
    clean_sh <- substr(paste0("Table_S", s_num, "_ST_", gsub("[^A-Za-z0-9_]", "", sh)), 1, 31)
    add_sheet(clean_sh, df_st, paste0("ST000284_Upgraded_Analysis_Results.xlsx [", sh, "]"))
    s_num <- s_num + 1L
  }
} else {
  cat("  [MISSING] Tables S8-S12 (ST000284_Upgraded_Analysis_Results.xlsx not found)\n")
}

# Table S13 (STROBE-MR checklist) is submitted separately as official STROBE-MR-checklist-fillable.docx

# ------------------------------------------------------------------------------
# Table S14: FinnGen R13 MR diagnostics (Steiger, Cochran's Q, Egger, WM, PRESSO)
# ------------------------------------------------------------------------------
s14_sum <- read_xlsx_sheet_safe(c(p_4b_xls), "MR_Diagnostics")
add_sheet("Table_S14A_MR_Diag_Summary", s14_sum, "04b MR_Diagnostics")

s14_fg <- read_csv_safe(c(file.path(RES_DIR, "FG_01_Primary_DualOutcome_MR_5e6.csv")))
add_sheet("Table_S14B_FG_MR_Full1352", s14_fg, "FG_01_Primary_DualOutcome_MR_5e6.csv")

# ------------------------------------------------------------------------------
# Table S15A & S15B: Complete GRCh38-annotated IVs & GCST90255675 SNP log
# ------------------------------------------------------------------------------
rds_exp <- find_first(c(file.path(CACHE_DIR, "exposure_annotated_grch38.rds"),
                        "exposure_annotated_grch38.rds"))
if (!is.na(rds_exp)) {
  exp_obj <- readRDS(rds_exp)
  exp_iv_df <- as.data.frame(exp_obj$exp_annot)
  add_sheet("Table_S15A_GRCh38_IVs_All", exp_iv_df, "exposure_annotated_grch38.rds")
} else {
  cat("  [MISSING] Table_S15A_GRCh38_IVs_All (exposure_annotated_grch38.rds not found)\n")
}

s15b_log <- read_csv_safe(c(file.path(RES_DIR, "Cleanup04e_01_GCST90255675_SNP_Availability_Log.csv")))
if (is.null(s15b_log)) s15b_log <- read_xlsx_sheet_safe(c(p_4e_xls), "GCST_SNP_Log")
add_sheet("Table_S15B_GCST_SNP_Log", s15b_log, "04e GCST_SNP_Log (1,499 rows)")

# Prepend build summary index sheet
final_sheets <- c(list("00_Table_Index" = log_df), sheets)

# Export single submission-ready Excel workbook
if (USE_OPENXLSX) {
  wb <- openxlsx::createWorkbook()
  hdr_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 9.5, fontColour = "#000000",
                                     textDecoration = "bold", border = "TopBottom",
                                     borderColour = "#000000", halign = "center",
                                     valign = "center", wrapText = TRUE)
  for (nm in names(final_sheets)) {
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, final_sheets[[nm]], headerStyle = hdr_style)
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(final_sheets[[nm]])), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
} else {
  writexl::write_xlsx(final_sheets, path = OUT_XLSX)
}

cat(sprintf("\n✅ Saved complete workbook: %s (%d sheets; %d OK, %d missing)\n",
            OUT_XLSX, length(final_sheets), sum(log_df$Status == "OK"), sum(log_df$Status != "OK")))
