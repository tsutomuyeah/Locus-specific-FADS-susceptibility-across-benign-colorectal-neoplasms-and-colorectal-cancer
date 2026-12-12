# ==============================================================================
# 05_run_all.R
# Master runner: executes Steps 01 -> 02 -> 03 -> 04 sequentially in one click
# and packages all key summary tables into one Excel workbook (if openxlsx/writexl
# is installed) plus a plain-text executive summary log for quick inspection.
# ==============================================================================

t_master <- proc.time()
cat("========================================================================\n")
cat("  FinnGen R13 Dual-Outcome Validation & Subsite Pipeline — Full Run\n")
cat("========================================================================\n\n")

# Run Steps 01 -> 04
source("01_finngen_rho_and_extract.R")
gc(FALSE)
source("02_finngen_dual_outcome_MR.R")
gc(FALSE)
source("03_cross_cohort_diff_replication_and_FADS_audit.R")
gc(FALSE)
source("04_FADS1_subsite_and_coloc.R")
gc(FALSE)

# Bundle key summary tables into one Excel file if openxlsx or writexl is available
source("00_config_and_helpers.R")
summary_files <- list(
  Empirical_Rho       = file.path(CFG$out_dir, "FG_00_Empirical_Overlap_Rho.csv"),
  Slopes_Pi1_DiffRep  = file.path(CFG$out_dir, "CrossCohort_02_Slopes_Pi1_and_DiffReplication.csv"),
  KeyTraits_Spotlight = file.path(CFG$out_dir, "CrossCohort_03_KeyTraits_DiffReplication_Spotlight.csv"),
  FADS_Audit          = file.path(CFG$out_dir, "CrossCohort_04_FADS_vs_PostFADS_Audit.csv"),
  Ratio_Decomp        = file.path(CFG$out_dir, "CrossCohort_05_Ratio_Numerator_Denominator_Decomposition.csv"),
  Sentinel_Lookup     = file.path(CFG$out_dir, "CrossCohort_06_Sentinel_SNPs_FinnGenR13_Lookup.csv"),
  Subsite_rs1535      = file.path(CFG$out_dir, "Subsite_01_rs1535_Across_All_FinnGenR13_Endpoints.csv"),
  Subsite_rs1535_Het  = file.path(CFG$out_dir, "Subsite_02_rs1535_Proximal_vs_Distal_Heterogeneity.csv"),
  Subsite_Lipids_MR   = file.path(CFG$out_dir, "Subsite_03_FADS1_Lipids_MR_Across_Subsites.csv"),
  Subsite_Lipids_Het  = file.path(CFG$out_dir, "Subsite_04_FADS1_Lipids_Subsite_Heterogeneity.csv"),
  Chr11_Coloc_FG      = file.path(CFG$out_dir, "Subsite_05_Chr11_Disease_ColocABF_FinnGenR13.csv")
)

tables_to_export <- list()
for (nm in names(summary_files)) {
  if (file.exists(summary_files[[nm]])) {
    tables_to_export[[nm]] <- fread(summary_files[[nm]])
  }
}

out_xlsx <- file.path(CFG$out_dir, "FinnGen_R13_Validation_Summary_Bundle.xlsx")
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(tables_to_export, path = out_xlsx)
  cat(sprintf("\nExported consolidated Excel summary via writexl: %s\n", out_xlsx))
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tables_to_export, file = out_xlsx)
  cat(sprintf("\nExported consolidated Excel summary via openxlsx: %s\n", out_xlsx))
} else {
  cat("\nAll individual CSV summaries saved in:", CFG$out_dir, "\n")
}

elapsed_all <- (proc.time() - t_master)[["elapsed"]]
cat(sprintf("\n========================================================================\n"))
cat(sprintf("  ALL STEPS FINISHED SUCCESSFULLY in %.1f seconds (%.2f min).\n", elapsed_all, elapsed_all / 60))
cat(sprintf("  Please upload '%s' (or the CSVs in '%s/') for next-step synthesis.\n", out_xlsx, CFG$out_dir))
cat(sprintf("========================================================================\n"))
