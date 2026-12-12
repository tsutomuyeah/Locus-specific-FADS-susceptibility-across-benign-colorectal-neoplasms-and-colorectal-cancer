# ==============================================================================
# 01_finngen_rho_and_extract.R
# Step 1:
#   (1) Load CLSA 1,400 exposure IVs (5e-6 clumped) & metabolite name map
#   (2) Empirically estimate FinnGen R13 overlap error correlation (rho_hat, n_null, 95% CI)
#       for Primary, Pure-Colon, and Pure-Adenocarcinoma endpoint pairs
#   (3) Extract all exposure SNPs + sentinel SNPs across all 10 FinnGen R13 .gz files
#       and annotate every exposure SNP with GRCh38 chrom, pos, nearest_genes, and FADS flag
#   (4) Extract Chr 11 ±500 kb regional slices for FinnGen R13 colocalization
# ==============================================================================

source("00_config_and_helpers.R")
t_start <- proc.time()
cat("=== [Step 01] Starting FinnGen R13 Overlap Calibration & SNP Extraction ===\n")

# 1. Load exposure IV table & metabolite ID map
exp_dt <- as.data.table(read_excel(CFG$exposure_xlsx))
id_dt  <- as.data.table(read_excel(CFG$id_map_xlsx))
setnames(id_dt, c("id.exposure", "trait"), c("id.exposure", "Metabolite_Trait"), skip_absent = TRUE)
id_dt[, id.exposure := trimws(as.character(id.exposure))]
id_dt[, Metabolite_Trait := trimws(as.character(Metabolite_Trait))]
id_dt[, Trait_Type := fifelse(
  grepl("ratio$", tolower(Metabolite_Trait)), "Metabolite ratio",
  fifelse(grepl("^x-", tolower(Metabolite_Trait)), "Uncharacterized metabolite", "Individual metabolite")
)]

exp_dt[, id.exposure := trimws(as.character(id.exposure))]
exp_dt[, SNP := trimws(as.character(SNP))]
exp_dt[, effect_allele.exposure := toupper(trimws(as.character(effect_allele.exposure)))]
exp_dt[, other_allele.exposure  := toupper(trimws(as.character(other_allele.exposure)))]

# Keep mr_keep.exposure == TRUE and F > 10
if ("mr_keep.exposure" %in% names(exp_dt)) exp_dt <- exp_dt[as.logical(mr_keep.exposure) == TRUE]
if ("f" %in% names(exp_dt)) exp_dt <- exp_dt[f > 10]

target_snps <- unique(c(exp_dt$SNP, SENTINEL_SNPS))
cat(sprintf("Loaded %d exposure IV rows across %d unique traits (%d unique SNPs).\n",
            nrow(exp_dt), uniqueN(exp_dt$id.exposure), length(target_snps)))
cat(sprintf("Subset at P < 5e-8: %d IV rows across %d unique traits.\n",
            nrow(exp_dt[pval.exposure < 5e-8]), uniqueN(exp_dt[pval.exposure < 5e-8]$id.exposure)))

# 2. Estimate empirical rho_hat for 3 FinnGen R13 dual-outcome pairs
rho_pairs <- list(
  Primary_CRC_vs_Benign      = c("C3_COLORECTAL",       "CD2_BENIGN_COLORECANI"),
  Colon_CRC_vs_BenignColon   = c("C3_COLON_WIDE",       "CD2_BENIGN_COLON"),
  Adeno_CRC_vs_Benign        = c("C3_COLORECTAL_ADENO", "CD2_BENIGN_COLORECANI")
)

rho_rows <- list()
for (pname in names(rho_pairs)) {
  c1 <- rho_pairs[[pname]][1]
  c2 <- rho_pairs[[pname]][2]
  f1 <- file.path(CFG$finngen_dir, FG_ENDPOINTS[code == c1, file])
  f2 <- file.path(CFG$finngen_dir, FG_ENDPOINTS[code == c2, file])
  cat(sprintf("Estimating empirical rho_hat for %s (%s vs %s)...\n", pname, c1, c2))
  r <- estimate_finngen_rho(f1, f2, bin_bp = 500000L)
  rho_rows[[pname]] <- data.table(
    pair_name     = pname,
    outcome_crc   = c1,
    outcome_benign = c2,
    n_null_total  = r$n_null_total,
    n_null_pruned = r$n_null_pruned,
    rho_hat       = r$rho_hat,
    ci_low        = r$ci_low,
    ci_high       = r$ci_high,
    p_value       = r$p_value
  )
  cat(sprintf("  -> n_pruned = %d | rho_hat = %.4f (95%% CI: %.4f to %.4f, P = %.2e)\n",
              r$n_null_pruned, r$rho_hat, r$ci_low, r$ci_high, r$p_value))
}
rho_dt <- rbindlist(rho_rows)
fwrite(rho_dt, file.path(CFG$cache_dir, "finngen_rho_summary.csv"))
fwrite(rho_dt, file.path(CFG$out_dir,   "FG_00_Empirical_Overlap_Rho.csv"))

# 3. Single-pass extraction of all target SNPs across all 10 FinnGen R13 .gz files
coloc_targets <- c("C3_COLORECTAL", "CD2_BENIGN_COLORECANI", "CD2_BENIGN_COLON", "C3_COLORECTAL_ADENO")
iv_list    <- list()
chr11_list <- list()

for (i in seq_len(nrow(FG_ENDPOINTS))) {
  ep <- FG_ENDPOINTS[i]
  gz <- file.path(CFG$finngen_dir, ep$file)
  do_c11 <- ep$code %chin% coloc_targets
  cat(sprintf("[%2d/10] Extracting SNPs from %s (Chr11 slice = %s)...\n", i, ep$code, do_c11))
  res <- read_finngen_iv_and_chr11(
    gz_path = gz, target_snps = target_snps,
    extract_chr11 = do_c11,
    coloc_start = CFG$coloc_start, coloc_end = CFG$coloc_end
  )
  iv_list[[ep$code]] <- res$iv
  if (do_c11) chr11_list[[ep$code]] <- res$chr11
  cat(sprintf("  -> matched %d / %d unique SNPs\n", nrow(res$iv), length(target_snps)))
}

# 4. Build GRCh38 SNP annotation table (chrom, pos, nearest_genes, in_FADS_region)
ref_iv <- iv_list[["C3_COLORECTAL"]][, .(SNP, chrom_grch38 = as.character(chrom),
                                         pos_grch38 = as.integer(pos), nearest_genes)]
# Fill any missing SNPs from CD2_BENIGN_COLORECANI
miss_snps <- setdiff(target_snps, ref_iv$SNP)
if (length(miss_snps) > 0) {
  add_iv <- iv_list[["CD2_BENIGN_COLORECANI"]][SNP %chin% miss_snps,
                                               .(SNP, chrom_grch38 = as.character(chrom),
                                                 pos_grch38 = as.integer(pos), nearest_genes)]
  ref_iv <- rbindlist(list(ref_iv, add_iv), use.names = TRUE)
}
ref_iv[, in_FADS_region := (chrom_grch38 == as.character(CFG$fads_chr) &
                            pos_grch38 >= CFG$fads_start & pos_grch38 <= CFG$fads_end)]
fads_snps <- ref_iv[in_FADS_region == TRUE, SNP]
cat(sprintf("Annotated %d unique exposure SNPs in GRCh38; %d SNPs fall in Chr 11 FADS (60.5-62.8 Mb).\n",
            nrow(ref_iv), length(fads_snps)))

# Attach GRCh38 annotation + trait names onto exposure table and export complete IV list (reviewer requirement!)
exp_annot <- merge(exp_dt, ref_iv, by = "SNP", all.x = TRUE)
exp_annot <- merge(exp_annot, id_dt, by = "id.exposure", all.x = TRUE)
exp_annot[is.na(in_FADS_region), in_FADS_region := FALSE]

saveRDS(list(exp_annot = exp_annot, id_dt = id_dt, fads_snps = fads_snps, ref_iv = ref_iv),
        file.path(CFG$cache_dir, "exposure_annotated_grch38.rds"))
saveRDS(iv_list,    file.path(CFG$cache_dir, "finngen_extracted_iv_snps.rds"))
saveRDS(chr11_list, file.path(CFG$cache_dir, "finngen_chr11_coloc_regions.rds"))

# Export full annotated IV table (for manuscript transparency / GitHub / Supplementary archive)
fwrite(exp_annot, file.path(CFG$out_dir, "CLSA_1400_Annotated_IVs_GRCh38.csv"))

elapsed <- (proc.time() - t_start)[["elapsed"]]
cat(sprintf("=== [Step 01] Completed in %.1f seconds ===\n", elapsed))
