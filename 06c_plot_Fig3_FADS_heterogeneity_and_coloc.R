# ==============================================================================
# 06c_plot_Fig3_FADS_heterogeneity_and_coloc.R (v4 — Final Polished)
# Fig. 3: Inside-vs-outside FADS heterogeneity, multi-tissue coloc heatmap, &
#         rs174546-T directional chain
# v4 refinements:
#   1. Panel A: Non-FADS MDE80 formatted to 3 decimals (%.3f) matching Table 2
#      digit-for-digit (e.g., 1.096, 1.065, 1.171, 1.124, 1.112).
#   2. Panel B: Self-pair cells (GCST90255675 CRC vs. GCST CRC ABF/SuSiE)
#      explicitly filled as light neutral gray with "—" so the matrix is a clean
#      complete rectangle with no missing top-left corner.
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

dir.create("EJE_figures", showWarnings = FALSE, recursive = TRUE)

# Cross-platform vector PDF & 600-dpi TIFF saver (no XQuartz / Cairo required!)
# On macOS, native quartz() renders crisp vector PDF & TIFF without R_X11.so/cairo.so.
open_pdf_device <- function(filename, width, height) {
  if (Sys.info()[["sysname"]] == "Darwin" && capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
  } else {
    grDevices::pdf(file = filename, width = width, height = height, useDingbats = FALSE)
  }
}

open_tiff_device <- function(filename, width, height, res = 600) {
  if (Sys.info()[["sysname"]] == "Darwin" && capabilities("aqua")) {
    grDevices::quartz(type = "tiff", file = filename, width = width, height = height, dpi = res)
  } else {
    grDevices::tiff(filename = filename, width = width, height = height, units = "in",
                    res = res, compression = "lzw")
  }
}


fvn   <- fread("finngen_R13_results/RevAudit_03b_FADS_vs_NonFADS_Summary.csv")
c4b   <- fread("finngen_R13_results/ColocSuSiE_01_FinnGenR13_and_GTEx_Chr11.csv")
c4d_e <- fread("finngen_R13_results/Coloc04d_01_MultiTissue_eQTL_vs_Outcomes.csv")
c4d_l <- fread("finngen_R13_results/Coloc04d_02_CLSA_Lipids_vs_Outcomes_and_FADS1.csv")
c4d_d <- fread("finngen_R13_results/Coloc04d_03_Independent_Disease_vs_Disease.csv")
dir_c <- fread("finngen_R13_results/Cleanup04e_04_Direction_Chain_Updated_with_FADS3.csv")

theme_eje <- theme_classic(base_size = 8.8) +
  theme(
    axis.line        = element_line(linewidth = 0.4, color = "#222222"),
    axis.text        = element_text(color = "#222222", size = 8.0),
    axis.title       = element_text(color = "#111111", size = 8.8, face = "bold"),
    plot.title       = element_text(face = "bold", size = 9.5, hjust = 0),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    strip.text       = element_text(face = "bold", size = 8.4)
  )

# Plotmath formatter for P_het (zero Unicode boxes)
fmt_p_plotmath <- function(p) {
  sapply(p, function(v) {
    if (is.na(v)) return("italic(P)[het] * ' = NA'")
    if (v < 1e-3) {
      ex <- floor(log10(v))
      mn <- v / (10^ex)
      sprintf("italic(P)[het] * ' = %.1f' %%*%% 10^%d", mn, as.integer(ex))
    } else {
      sprintf("italic(P)[het] * ' = %.3f'", v)
    }
  })
}

# --- Panel A: Inside-FADS vs Outside-FADS Dual-Outcome Forest Plot ---
lbl_map <- c(
  "GCST90200358" = "Arachidonate (20:4n6)",
  "GCST90200052" = "GPC(P-16:0/20:4)",
  "GCST90200740" = "AA / OV ratio",
  "GCST90200979" = "AA / LA ratio",
  "GCST90200692" = "GPC(16:0/20:4n6)"
)
fvn[, Trait_Short := lbl_map[id.exposure]]
ord_traits <- fvn[Outcome == "FG_CD2_BENIGN_COLORECANI"][order(P_het_FADS_vs_Non), Trait_Short]
fvn[, Trait_Short := factor(Trait_Short, levels = rev(ord_traits))]
fvn[, y_num := as.numeric(Trait_Short)]
fvn[, Out_Label := fifelse(Outcome == "FG_CD2_BENIGN_COLORECANI",
                           "FinnGen Benign Colorectal (32,220 cases)",
                           "FinnGen Colorectal Cancer (10,545 cases)")]
fvn[, Out_Label := factor(Out_Label, levels = c("FinnGen Benign Colorectal (32,220 cases)",
                                                "FinnGen Colorectal Cancer (10,545 cases)"))]

fvn_long <- rbindlist(list(
  fvn[, .(Trait_Short, y_num, Out_Label, Subset = "Inside FADS (Chr 11)", OR = OR_FADS,    LCI = OR_FADS_LCI,    UCI = OR_FADS_UCI)],
  fvn[, .(Trait_Short, y_num, Out_Label, Subset = "Outside FADS",         OR = OR_NonFADS, LCI = OR_NonFADS_LCI, UCI = OR_NonFADS_UCI)]
))
fvn_long[, Subset := factor(Subset, levels = c("Inside FADS (Chr 11)", "Outside FADS"))]

annot_A_p   <- fvn[, .(y_pos = y_num + 0.14, Out_Label, lbl = fmt_p_plotmath(P_het_FADS_vs_Non))]
annot_A_mde <- fvn[, .(y_pos = y_num - 0.16, Out_Label, lbl = sprintf("'MDE80 = %.3f'", MDE80_OR_NonFADS))]

pA <- ggplot(fvn_long, aes(x = OR, y = y_num, color = Subset, shape = Subset)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = LCI, xmax = UCI), height = 0.16,
                 position = position_dodge(width = 0.48), linewidth = 0.55) +
  geom_point(aes(size = Subset), position = position_dodge(width = 0.48), fill = "white") +
  geom_text(data = annot_A_p, aes(x = 1.38, y = y_pos, label = lbl),
            parse = TRUE, inherit.aes = FALSE, hjust = 0, size = 2.45, color = "#1E293B") +
  geom_text(data = annot_A_mde, aes(x = 1.38, y = y_pos, label = lbl),
            parse = TRUE, inherit.aes = FALSE, hjust = 0, size = 2.35, color = "#475569") +
  facet_wrap(~Out_Label, ncol = 2) +
  scale_y_continuous(breaks = seq_along(rev(ord_traits)), labels = rev(ord_traits), expand = expansion(add = 0.55)) +
  scale_color_manual(values = c("Inside FADS (Chr 11)" = "#B91C1C", "Outside FADS" = "#1D4E89"),
                     labels = c(expression("Inside " * italic("FADS") * " (Chr 11)"),
                                expression("Outside " * italic("FADS")))) +
  scale_shape_manual(values = c("Inside FADS (Chr 11)" = 16, "Outside FADS" = 24),
                     labels = c(expression("Inside " * italic("FADS") * " (Chr 11)"),
                                expression("Outside " * italic("FADS")))) +
  scale_size_manual(values  = c("Inside FADS (Chr 11)" = 2.6, "Outside FADS" = 2.2), guide = "none") +
  coord_cartesian(xlim = c(0.80, 1.66), clip = "off") +
  labs(title = expression(bold("A   Inside-" * bolditalic("FADS") * " vs. outside-" * bolditalic("FADS") * " instruments (outcome-specific " * bolditalic("P")[het] * " & Non-" * bolditalic("FADS") * " MDE80)")),
       x = "Odds ratio (95% CI) per SD genetically predicted metabolite", y = NULL) +
  theme_eje +
  theme(legend.position = "bottom", legend.title = element_blank())

# --- Panel B: Multi-Tissue 6-Gene + Lipid + Disease Colocalization Heatmap ---
all_col <- rbindlist(list(c4b, c4d_e, c4d_l, c4d_d), use.names = TRUE, fill = TRUE)
all_col <- unique(all_col, by = c("Trait1", "Trait2"))

keep_t1 <- c(
  "GCST90255675_CRC",
  "GCST90200358 (Arachidonate (20:4n6))",
  "GCST90200979 (AA/LA ratio)",
  "GCST90200692 (GPC (16:0/20:4n6))",
  "FADS1 (Sigmoid)", "FADS1 (Transverse)", "FADS1 (Liver)", "FADS1 (Whole_Blood)",
  "FADS3 (Liver)",   "FADS3 (Sigmoid)",    "FADS3 (Whole_Blood)",
  "TMEM258 (Sigmoid)", "TMEM258 (Whole_Blood)",
  "FADS2 (Sigmoid)", "FADS2 (Transverse)", "FADS2 (Whole_Blood)",
  "MYRF (Liver)",    "FEN1 (Sigmoid)"
)
keep_t2 <- c("GCST90255675_CRC", "FG_C3_COLORECTAL", "FG_CD2_BENIGN_COLON", "FG_CD2_BENIGN_COLORECANI")

hm <- all_col[Trait1 %chin% keep_t1 & Trait2 %chin% keep_t2]
hm_long <- rbindlist(list(
  hm[, .(Trait1, Trait2, Method = "coloc.abf (p12=1e-5)", Val = ABF_PP_H4_1e5,
         Lbl = sprintf("%.2f", ABF_PP_H4_1e5), is_self = FALSE)],
  hm[, .(Trait1, Trait2, Method = "coloc.susie (L=10)",
         Val = fifelse(is.finite(SuSiE_max_PP_H4), SuSiE_max_PP_H4, NA_real_),
         Lbl = fifelse(is.finite(SuSiE_max_PP_H4),
                       fifelse(SuSiE_max_PP_H4 < 0.005 & SuSiE_H3_at_max > 0.95, "<.01\n(H3)", sprintf("%.2f", SuSiE_max_PP_H4)),
                       "No CS"),
         is_self = FALSE)]
))

# Explicitly add self-comparison placeholder cells (GCST90255675 CRC vs GCST CRC) for a complete grid
self_rows <- data.table(
  Trait1  = "GCST90255675_CRC",
  Trait2  = "GCST90255675_CRC",
  Method  = c("coloc.abf (p12=1e-5)", "coloc.susie (L=10)"),
  Val     = NA_real_,
  Lbl     = "—",
  is_self = TRUE
)
hm_long <- rbindlist(list(hm_long, self_rows), use.names = TRUE)

t1_expr_map <- c(
  "GCST90255675_CRC"                     = "'GCST90255675 CRC'",
  "GCST90200358 (Arachidonate (20:4n6))" = "'Arachidonate (20:4n6)'",
  "GCST90200979 (AA/LA ratio)"           = "'AA / LA ratio'",
  "GCST90200692 (GPC (16:0/20:4n6))"     = "'GPC(16:0/20:4n6)'",
  "FADS1 (Sigmoid)"                      = "italic('FADS1')*' (Colon–Sigmoid)'",
  "FADS1 (Transverse)"                   = "italic('FADS1')*' (Colon–Transverse)'",
  "FADS1 (Liver)"                        = "italic('FADS1')*' (Liver)'",
  "FADS1 (Whole_Blood)"                  = "italic('FADS1')*' (Whole Blood)'",
  "FADS3 (Liver)"                        = "italic('FADS3')*' (Liver)*'",
  "FADS3 (Sigmoid)"                      = "italic('FADS3')*' (Colon–Sigmoid)'",
  "FADS3 (Whole_Blood)"                  = "italic('FADS3')*' (Whole Blood)'",
  "TMEM258 (Sigmoid)"                    = "italic('TMEM258')*' (Colon–Sigmoid)†'",
  "TMEM258 (Whole_Blood)"                = "italic('TMEM258')*' (Whole Blood)'",
  "FADS2 (Sigmoid)"                      = "italic('FADS2')*' (Colon–Sigmoid)'",
  "FADS2 (Transverse)"                   = "italic('FADS2')*' (Colon–Transverse)'",
  "FADS2 (Whole_Blood)"                  = "italic('FADS2')*' (Whole Blood)'",
  "MYRF (Liver)"                         = "italic('MYRF')*' (Liver)'",
  "FEN1 (Sigmoid)"                       = "italic('FEN1')*' (Colon–Sigmoid)'"
)
t2_clean <- c(
  "GCST90255675_CRC"         = "GCST\nCRC",
  "FG_C3_COLORECTAL"         = "FG\nCRC",
  "FG_CD2_BENIGN_COLON"      = "FG Benign\nColon",
  "FG_CD2_BENIGN_COLORECANI" = "FG Benign\nColorectal"
)
hm_long[, T1_key := factor(Trait1, levels = rev(keep_t1))]
hm_long[, T2_lbl := factor(t2_clean[Trait2], levels = unname(t2_clean))]
hm_long[, Col_X  := factor(paste0(T2_lbl, "\n", fifelse(grepl("abf", Method), "ABF", "SuSiE")),
                           levels = c("GCST\nCRC\nABF", "GCST\nCRC\nSuSiE",
                                      "FG\nCRC\nABF", "FG\nCRC\nSuSiE",
                                      "FG Benign\nColon\nABF", "FG Benign\nColon\nSuSiE",
                                      "FG Benign\nColorectal\nABF", "FG Benign\nColorectal\nSuSiE"))]

pB <- ggplot(hm_long, aes(x = Col_X, y = T1_key)) +
  geom_tile(data = hm_long[is_self == FALSE], aes(fill = Val), color = "white", linewidth = 0.45) +
  geom_tile(data = hm_long[is_self == TRUE],  fill = "#F1F5F9", color = "white", linewidth = 0.45) +
  geom_text(aes(label = Lbl,
                color = fifelse(is_self, "#64748B",
                          fifelse(is.finite(Val) & Val > 0.65, "white", "black"))),
            size = 2.05, lineheight = 0.85, fontface = "bold") +
  scale_y_discrete(labels = function(x) parse(text = t1_expr_map[x])) +
  scale_fill_gradientn(colors = c("#F8FAFC", "#BFDBFE", "#2563EB", "#1E3A8A"),
                       limits = c(0, 1), na.value = "#E2E8F0", name = "PP.H4",
                       guide = guide_colorbar(barwidth = unit(4.5, "cm"), barheight = unit(0.28, "cm"),
                                              title.vjust = 0.85)) +
  scale_color_identity() +
  labs(title = expression(bold("B   Chr 11 coloc.abf vs. coloc.susie (*17/18 CS in Liver " * bolditalic("FADS1") * "; †" * bolditalic("TMEM258") * " trap)")),
       x = NULL, y = NULL) +
  theme_eje +
  theme(axis.text.x = element_text(size = 6.8, lineheight = 0.95),
        axis.text.y = element_text(size = 7.4),
        legend.position = "bottom",
        plot.margin = margin(6, 12, 6, 6))

# --- Panel C: rs174546-T Complete Aligned Directional Chain ---
dc <- dir_c[SNP == "rs174546"]
dc_beta <- dc[Metric %chin% c("Beta", "logOR") & (
  (Layer %chin% c("GTEx_v8_Liver", "GTEx_v8_Sigmoid", "GTEx_v8_Transverse", "GTEx_v8_Whole_Blood") & Trait %chin% c("FADS1", "FADS3")) |
  Layer == "CLSA_Lipid_GWAS" |
  Layer %chin% c("GCST90255675_Outcome", "FinnGen_R13_Outcome")
)]
dc_beta <- dc_beta[!(Trait == "FADS3" & Layer != "GTEx_v8_Liver")]

dc_beta[, Row_Key := paste0(Layer, "::", Trait)]
row_key_ord <- c(
  "GTEx_v8_Whole_Blood::FADS1",
  "GTEx_v8_Liver::FADS1",
  "GTEx_v8_Liver::FADS3",
  "GTEx_v8_Sigmoid::FADS1",
  "GTEx_v8_Transverse::FADS1",
  "CLSA_Lipid_GWAS::GCST90200692 (GPC (16:0/20:4n6))",
  "CLSA_Lipid_GWAS::GCST90200052 (GPC (P-16:0/20:4))",
  "CLSA_Lipid_GWAS::GCST90200740 (AA/OV ratio)",
  "CLSA_Lipid_GWAS::GCST90200979 (AA/LA ratio)",
  "CLSA_Lipid_GWAS::GCST90200358 (Arachidonate (20:4n6))",
  "GCST90255675_Outcome::European_CRC_Meta",
  "FinnGen_R13_Outcome::C3_COLORECTAL",
  "FinnGen_R13_Outcome::CD2_BENIGN_COLON",
  "FinnGen_R13_Outcome::CD2_BENIGN_COLORECANI"
)
row_expr_map <- c(
  "GTEx_v8_Whole_Blood::FADS1"                           = "'GTEx Whole Blood: '*italic('FADS1')*' (eQTLGen '*italic('Z')*' = +41.7)'",
  "GTEx_v8_Liver::FADS1"                                 = "'GTEx Liver: '*italic('FADS1')",
  "GTEx_v8_Liver::FADS3"                                 = "'GTEx Liver: '*italic('FADS3')*' (nested)'",
  "GTEx_v8_Sigmoid::FADS1"                               = "'GTEx Colon–Sigmoid: '*italic('FADS1')",
  "GTEx_v8_Transverse::FADS1"                            = "'GTEx Colon–Transverse: '*italic('FADS1')",
  "CLSA_Lipid_GWAS::GCST90200692 (GPC (16:0/20:4n6))"    = "'CLSA: GPC(16:0/20:4n6)'",
  "CLSA_Lipid_GWAS::GCST90200052 (GPC (P-16:0/20:4))"    = "'CLSA: GPC(P-16:0/20:4)'",
  "CLSA_Lipid_GWAS::GCST90200740 (AA/OV ratio)"          = "'CLSA: AA / OV ratio'",
  "CLSA_Lipid_GWAS::GCST90200979 (AA/LA ratio)"          = "'CLSA: AA / LA ratio'",
  "CLSA_Lipid_GWAS::GCST90200358 (Arachidonate (20:4n6))" = "'CLSA: Arachidonate (20:4n6)'",
  "GCST90255675_Outcome::European_CRC_Meta"              = "'GCST90255675: European CRC'",
  "FinnGen_R13_Outcome::C3_COLORECTAL"                   = "'FinnGen R13: C3_COLORECTAL'",
  "FinnGen_R13_Outcome::CD2_BENIGN_COLON"                = "'FinnGen R13: CD2_BENIGN_COLON'",
  "FinnGen_R13_Outcome::CD2_BENIGN_COLORECANI"           = "'FinnGen R13: CD2_BENIGN_COLORECANI'"
)

dc_beta <- dc_beta[Row_Key %chin% row_key_ord]
dc_beta[, Row_Key := factor(Row_Key, levels = rev(row_key_ord))]
dc_beta[, Group := fifelse(
  Layer == "GTEx_v8_Whole_Blood", "Blood eQTL (Opposite)",
  fifelse(grepl("^GTEx", Layer), "Colon & Liver eQTL",
    fifelse(Layer == "CLSA_Lipid_GWAS", "CLSA Plasma Lipids", "Colorectal Outcomes (log-OR)"))
)]
dc_beta[, LCI := Aligned_Value - 1.96 * SE]
dc_beta[, UCI := Aligned_Value + 1.96 * SE]

pC <- ggplot(dc_beta, aes(x = Aligned_Value, y = Row_Key, color = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = LCI, xmax = UCI), height = 0.22, linewidth = 0.55) +
  geom_point(size = 2.4) +
  scale_y_discrete(labels = function(x) parse(text = row_expr_map[x])) +
  scale_color_manual(values = c(
    "Blood eQTL (Opposite)"        = "#D97706",
    "Colon & Liver eQTL"           = "#1D4E89",
    "CLSA Plasma Lipids"           = "#0F766E",
    "Colorectal Outcomes (log-OR)" = "#B91C1C"
  )) +
  labs(title = "C   Aligned effect chain: rs174546-T (AF ≈ 0.41)",
       x = expression(bold("Aligned effect size (" * beta * " or log-OR, 95% CI)")), y = NULL) +
  theme_eje +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 7.4),
        plot.margin = margin(6, 14, 6, 6)) +
  guides(color = guide_legend(nrow = 2))

render_fig3 <- function() {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    g <- pA / (pB + pC + patchwork::plot_layout(widths = c(1.12, 1.08))) +
      patchwork::plot_layout(heights = c(0.84, 1.32))
    print(g)
  } else {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 10, heights = unit(c(0.84, 1.32), "null"))))
    print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:10))
    print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:5))
    print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 6:10))
  }
}

open_pdf_device("EJE_figures/Fig3_FADS_Heterogeneity_and_Coloc.pdf", width = 13.4, height = 10.6)
render_fig3()
grDevices::dev.off()

open_tiff_device("EJE_figures/Fig3_FADS_Heterogeneity_and_Coloc.tiff", width = 13.4, height = 10.6, res = 600)
render_fig3()
grDevices::dev.off()
cat("Saved EJE_figures/Fig3_FADS_Heterogeneity_and_Coloc.pdf and .tiff\n")
