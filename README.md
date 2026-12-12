# Locus-specific-FADS-susceptibility-across-benign-colorectal-neoplasms-and-colorectal-cancer
# Reproducible R Code Archive

**Manuscript:** *Locus-specific FADS susceptibility shared across benign colorectal neoplasms and colorectal cancer without reproducible cancer-specific metabolic divergence*
**Target Journal:** *European Journal of Epidemiology*

## Overview

This repository contains the complete, self-contained set of 17 production R scripts used to reproduce all dual-outcome Mendelian randomization (MR) audits, cross-cohort effect-difference ($\Delta\beta$) replication, region-stratified *FADS* versus non-*FADS* dissections, covariance-adjusted anatomical subsite analyses, multi-tissue multi-signal Bayesian colocalization (`coloc.abf` and `coloc.susie`), complementary ST000284 clinical serum metabolomics analyses, publication figures (Figs. 1–4), and supplementary tables (Tables S1–S15; STROBE-MR Table S13 submitted separately as the official fillable checklist).

## Public Data Prerequisites

All analyzed datasets are publicly accessible (exact accessions and sample sizes are listed in Supplementary Table S1):

1. **CLSA plasma metabolome instruments (GRCh38):** GWAS Catalog `GCST90199621–GCST90201020` (clumped exposure table `1400dxwexposureF.xlsx`, ID map `1400_id.xlsx`, and 5 full regional lipid `.tsv.gz` files for Chr 11 colocalization).
2. **MVP discovery outcomes (GRCh38):** GWAS Catalog `GCST90475566` (CRC) and `GCST90475319` (colonic polyps).
3. **FinnGen Release 13 (GRCh38):** 10 downloaded `finngen_R13_*.gz` summary-statistics files placed in `R13/` (configured via `CFG$finngen_dir` in `00_config_and_helpers.R`).
4. **European CRC meta-analysis:** GWAS Catalog `GCST90255675_buildGRCh37.tsv`.
5. **Multi-tissue *cis*-eQTLs & LD reference (GRCh38):** GTEx v8 Colon–Sigmoid, Colon–Transverse, Liver, and Whole Blood regional slices (eQTL Catalogue), eQTLGen Phase I full *cis*-eQTL summary statistics (single-SNP directional check only), and 1000 Genomes Project NYGC high-coverage EUR reference (`chr11_FADS_nygc38.rds`, $N = 503$).
6. **Clinical serum metabolomics:** Metabolomics Workbench study `ST000284` (`CRC raw data for SUR analysis_ updated with patient ID.xlsx`).

## Script Execution Order (17 Production R Scripts)

### Core Configuration & Phase I–II Dual-Outcome MR Pipeline
| # | Script | Description |
| :---: | :--- | :--- |
| 1 | `00_config_and_helpers.R` | Central relative path configuration, FinnGen R13 endpoint metadata, empirical null-SNP $\hat{\rho}$ estimator, IVW/Wald, Steiger, MR-PRESSO, and overlap-adjusted difference engine |
| 2 | `01_finngen_rho_and_extract.R` | Empirical FinnGen R13 overlap $\hat{\rho}$ (Primary, Pure-Colon, Pure-Adenocarcinoma), GRCh38 exposure annotation, and Chr 11 $\pm 500$ kb regional slicing |
| 3 | `02_finngen_dual_outcome_MR.R` | Harmonized dual-outcome MR ($5\times 10^{-6}$ & $5\times 10^{-8}$) across 1,352 traits with Steiger, Cochran's $Q$, MR-Egger, weighted median, MR-PRESSO, and leave-*FADS*-out sensitivity |
| 4 | `03_cross_cohort_diff_replication_and_FADS_audit.R` | Cross-cohort slopes, Storey's $\pi_1$, leave-*FADS*-out audit, $\Delta\beta$ replication, ratio decomposition, and sentinel SNP lookup |
| 5 | `04_FADS1_subsite_and_coloc.R` | Initial subsite extraction (`rs1535` & 5 *FADS* lipids across 6 subsites) and FinnGen Chr 11 `coloc.abf` |
| 6 | `05_run_all.R` | Master wrapper executing Steps `01`–`04` sequentially and bundling summary tables |

### Phase III: Multi-Signal Colocalization, Quantitative Audits & Final Cleanup
| # | Script | Description |
| :---: | :--- | :--- |
| 7 | `04b_finngen_chr11_coloc_susie_and_audit.R` | FinnGen internal & GTEx Colon Sigmoid/Transverse 6-gene `coloc.abf` + `coloc.susie` & MR diagnostics audit |
| 8 | `04c_revision_audits.R` | Post-*FADS* $R^2$/MDE80, 35-trait $\Delta\beta$ power, AA inside-vs.-outside *FADS* dissection, 3-cohort ratio constituents (`GCST90255675_buildGRCh37.tsv`), $\rho = 0.1426$ sensitivity, covariance-adjusted subsite GLS $Q$, and GTEx v8 54-tissue median TPM |
| 9 | `04d_multitissue_and_lipid_coloc_susie.R` | 4-tissue (Liver, Whole Blood, Sigmoid, Transverse) $\times$ 6-gene + 5 CLSA lipid + independent cross-cohort disease `coloc.abf`/`coloc.susie` and eQTLGen single-SNP directional check |
| 10 | `04e_final_cleanup.R` | Unified strict `action = 2` GCST90255675 re-extraction & 1,499-SNP availability log, hepatic *FADS1* vs. *FADS3* 95% SuSiE credible-set overlap & direct `coloc.susie`, and updated 4-tissue *FADS3* directional chain |

### Publication Figures (Pure R `ggplot2`, Vector PDF & 600 dpi TIFF)
| # | Script | Description |
| :---: | :--- | :--- |
| 11 | `06a_plot_Fig1_workflow.R` | Figure 1 (workflow diagram; pure `plotmath`, native macOS `quartz` + cross-platform PDF/TIFF) |
| 12 | `06b_plot_Fig2_replication_audit.R` | Figure 2 (with- vs. post-*FADS* cross-cohort slopes and $\Delta\beta$ audit) |
| 13 | `06c_plot_Fig3_FADS_heterogeneity_and_coloc.R` | Figure 3 (inside- vs. outside-*FADS* forest plot with 3-decimal MDE80, complete heatmap grid, `rs174546-T` directional chain) |
| 14 | `06d_plot_Fig4_locus_and_subsites.R` | Figure 4 (6-track Chr 11 regional fine-mapping & covariance-adjusted anatomical subsite forest plot) |

### Supplementary Tables & Complementary Clinical Serum Metabolomics (ST000284)
| # | Script | Description |
| :---: | :--- | :--- |
| 15 | `07_build_complete_EJE_supplementary_tables.R` | Consolidates all local outputs into the supplementary Excel workbook (Table S13 STROBE-MR submitted separately) |
| 16 | `08a_ST000284_preprocess_and_primary.R` | ST000284 raw QC, exact-1 censoring, $\log_2$ transformation, subject deduplication, primary/sensitivity OLS, and pathway module scoring |
| 17 | `08b_ST000284_upgraded_bootstrap_stage_TOST.R` | ST000284 upgraded direct contrast ($C - 2P + H$), TOST equivalence, subject-level stratified bootstrap ($B = 2,000$), fixed-polyp $H \leftrightarrow C$ permutation ($B = 2,000$) on unbiased signal energy, stage-stratified models, and MR-linked ratios |

## Software Environment

* R (tested on R 4.x / macOS)
* Required packages: `data.table`, `TwoSampleMR`, `coloc`, `susieR`, `MRPRESSO`, `ggplot2`, `grid`, `readxl`, `openxlsx` (or `writexl`), `dplyr`, `tidyr`, `purrr`, `broom`, `emmeans`, `stringr`, `jsonlite` (optional: `patchwork`, `xQTLbiolinks`).
