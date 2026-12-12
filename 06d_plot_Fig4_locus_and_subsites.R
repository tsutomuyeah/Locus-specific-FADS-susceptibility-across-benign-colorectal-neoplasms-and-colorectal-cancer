# ==============================================================================
# 06d_plot_Fig4_locus_and_subsites.R (v4 — Final Polished)
# Fig. 4: Chr 11 regional tracks & covariance-adjusted subsite forest plot
# v4 refinements:
#   1. Panel A strips 4–6: quoted bolditalic('FADS1'), bolditalic('FADS3'), and
#      italic('FADS1') so trailing digits "1" and "3" render in matching bold
#      italic weight instead of thin upright glyphs.
#   2. Panel B strips: enlarged strip.text (size = 9.0) with balanced padding
#      and slightly wider Panel B column so nested atop() sub-lines are crisp
#      and comfortably legible at publication scale.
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


ld_obj   <- readRDS("chr11_FADS_nygc38.rds")
chr11_fg <- readRDS("finngen_R13_cache/finngen_chr11_coloc_regions.rds")

WIN_S <- 61380000L; WIN_E <- 62280000L
idx_174546 <- which(ld_obj$pos == 61802358L)[1]
gt_lead    <- ld_obj$gt[, idx_174546]
r2_all     <- as.numeric(cor(ld_obj$gt, gt_lead, use = "pairwise.complete.obs"))^2
ld_pos_dt  <- data.table(pos = as.integer(ld_obj$pos), r2 = r2_all)[!duplicated(pos)]

fg_ref <- chr11_fg[["C3_COLORECTAL"]][!is.na(rsids) & rsids != "", .(pos = as.integer(pos), rsids)]
sp_rs  <- strsplit(fg_ref$rsids, ",", fixed = TRUE)
rs_map <- data.table(rsid = unlist(sp_rs, use.names = FALSE), pos = rep(fg_ref$pos, lengths(sp_rs)))[!duplicated(rsid)]

# Strict ordered plotmath labels for Tracks 1..6 (quoted gene strings fix digit weight!)
T1_LBL <- "atop(bold('1. GCST90255675 CRC'), '(78,473 cases)')"
T2_LBL <- "atop(bold('2. FinnGen Benign Colon'), '(26,439 cases)')"
T3_LBL <- "atop(bold('3. Plasma AA / LA Ratio'), '(CLSA; ' * italic('N') * ' = 8,162)')"
T4_LBL <- "atop(bold('4. Colon–Sigmoid ' * bolditalic('FADS1')), '(SuSiE PP.H4 = 0.958)')"
T5_LBL <- "atop(bold('5. Liver ' * bolditalic('FADS1')), '(SuSiE PP.H4 = 0.960)')"
T6_LBL <- "atop(bold('6. Liver ' * bolditalic('FADS3')), '(17/18 CS in ' * italic('FADS1') * ')')"
TRACK_LEVELS <- c(T1_LBL, T2_LBL, T3_LBL, T4_LBL, T5_LBL, T6_LBL)

# Track 1: GCST90255675 CRC
g_hdr <- names(fread("GCST90255675_buildGRCh37.tsv", nrows = 1))
c_snp <- g_hdr[tolower(g_hdr) %chin% c("rsid", "rs_id", "snp", "variant_id", "hm_rsid")][1]
c_p   <- g_hdr[tolower(g_hdr) %chin% c("p_value", "pval", "p")][1]
g_all <- fread("GCST90255675_buildGRCh37.tsv", select = c(c_snp, c_p), showProgress = FALSE)
setnames(g_all, c(c_snp, c_p), c("rsid", "pval"))
tr_gcst <- merge(g_all[rsid %chin% rs_map$rsid], rs_map, by = "rsid")[, .(pos, pval = as.numeric(pval), Track = T1_LBL)]
rm(g_all); gc(FALSE)

# Track 2: FinnGen Benign Colon
tr_fgben <- chr11_fg[["CD2_BENIGN_COLON"]][, .(pos = as.integer(pos), pval = as.numeric(pval), Track = T2_LBL)]

# Track 3: CLSA AA/LA ratio
lip_dt <- fread("GCST90200979_buildGRCh38.tsv.gz", select = c("chromosome", "base_pair_location", "p_value"), showProgress = FALSE)
tr_lip <- lip_dt[as.character(chromosome) == "11" & base_pair_location >= WIN_S & base_pair_location <= WIN_E,
                 .(pos = as.integer(base_pair_location), pval = as.numeric(p_value), Track = T3_LBL)]

# Track 4: GTEx Sigmoid FADS1
sig_dt <- fread("colon_sigmoid_chr5_and_11.tsv", select = c("gene_id", "chromosome", "position", "pvalue"), showProgress = FALSE)
tr_sig <- sig_dt[as.character(chromosome) == "11" & sub("\\..*$", "", gene_id) == "ENSG00000149485" & position >= WIN_S & position <= WIN_E,
                 .(pos = as.integer(position), pval = as.numeric(pvalue), Track = T4_LBL)]

# Tracks 5 & 6: GTEx Liver FADS1 & FADS3
liv_dt <- fread("Liver.tsv.gz", select = c("gene_id", "chromosome", "position", "pvalue"), showProgress = FALSE)
liv_dt[, gc := sub("\\..*$", "", gene_id)]
tr_lf1 <- liv_dt[as.character(chromosome) == "11" & gc == "ENSG00000149485" & position >= WIN_S & position <= WIN_E,
                 .(pos = as.integer(position), pval = as.numeric(pvalue), Track = T5_LBL)]
tr_lf3 <- liv_dt[as.character(chromosome) == "11" & gc == "ENSG00000221968" & position >= WIN_S & position <= WIN_E,
                 .(pos = as.integer(position), pval = as.numeric(pvalue), Track = T6_LBL)]

tracks <- rbindlist(list(tr_gcst, tr_fgben, tr_lip, tr_sig, tr_lf1, tr_lf3))
tracks <- tracks[pos >= WIN_S & pos <= WIN_E & is.finite(pval) & pval > 0]
tracks[, log10p := -log10(pmax(pval, 1e-160))]
tracks <- merge(tracks, ld_pos_dt, by = "pos", all.x = TRUE)
tracks[, r2_bin := cut(fifelse(is.na(r2), 0, r2),
                       breaks = c(-0.01, 0.2, 0.4, 0.6, 0.8, 1.01),
                       labels = c("0.0–0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1.0"))]
tracks[, Track := factor(Track, levels = TRACK_LEVELS)]
setorder(tracks, r2)

lead_pts <- tracks[pos == 61802358L]

pA <- ggplot(tracks, aes(x = pos / 1e6, y = log10p)) +
  geom_vline(xintercept = 61.802358, linetype = "dotted", color = "#6B21A8", linewidth = 0.4) +
  geom_point(aes(fill = r2_bin), shape = 21, size = 1.45, color = "black", stroke = 0.12, alpha = 0.88) +
  geom_point(data = lead_pts, shape = 23, size = 2.6, fill = "#7E22CE", color = "black", stroke = 0.45) +
  facet_grid(Track ~ ., scales = "free_y", labeller = label_parsed) +
  scale_fill_manual(
    values = c("0.0–0.2" = "#1E3A8A", "0.2–0.4" = "#38BDF8", "0.4–0.6" = "#22C55E",
               "0.6–0.8" = "#F59E0B", "0.8–1.0" = "#DC2626"),
    name = expression("EUR LD " * italic(r)^2 * " to rs174546")
  ) +
  labs(title = expression(bold("A   Chr 11 " * bolditalic("FADS") * " regional fine-mapping tracks (GRCh38)")),
       x = "Chromosome 11 position (Mb)", y = expression(-log[10](italic(P)))) +
  theme_classic(base_size = 8.6) +
  theme(
    strip.background = element_rect(fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.35),
    strip.text.y     = element_text(angle = 0, hjust = 0, size = 8.0, margin = margin(l = 5, r = 5)),
    plot.title       = element_text(face = "bold", size = 9.8),
    legend.position  = "bottom",
    legend.key.size  = unit(0.35, "cm")
  )

# --- Panel B: Anatomical Subsite Forest Plot (Enlarged Crisp Strip Text) ---
sub_rs <- fread("finngen_R13_results/Subsite_01_rs1535_Across_All_FinnGenR13_Endpoints.csv")
sub_mr <- fread("finngen_R13_results/Subsite_03_FADS1_Lipids_MR_Across_Subsites.csv")[p_threshold == "5e-06"]

ep_order <- c(
  "CD2_BENIGN_ASCENDING_COLON",
  "CD2_BENIGN_TRANSVERSE_COLON",
  "CD2_BENIGN_DESCENDING_COLON",
  "CD2_BENIGN_SIGMOID_COLON",
  "C3_COLON_WIDE",
  "C3_RECTUM_WIDE"
)
ep_lbls <- c(
  "CD2_BENIGN_ASCENDING_COLON"  = "Benign: Ascending (5,489)",
  "CD2_BENIGN_TRANSVERSE_COLON" = "Benign: Transverse (4,089)",
  "CD2_BENIGN_DESCENDING_COLON" = "Benign: Descending (2,597)",
  "CD2_BENIGN_SIGMOID_COLON"    = "Benign: Sigmoid (7,922)",
  "C3_COLON_WIDE"               = "Cancer: Colon (8,259)",
  "C3_RECTUM_WIDE"              = "Cancer: Rectum (5,118)"
)
ep_grp <- c(
  "CD2_BENIGN_ASCENDING_COLON"  = "Proximal benign",
  "CD2_BENIGN_TRANSVERSE_COLON" = "Proximal benign",
  "CD2_BENIGN_DESCENDING_COLON" = "Distal benign",
  "CD2_BENIGN_SIGMOID_COLON"    = "Distal benign",
  "C3_COLON_WIDE"               = "Malignant cancer",
  "C3_RECTUM_WIDE"              = "Malignant cancer"
)

P1_LBL <- "atop(bold('rs1535-G (Protective allele)'), atop('Prox vs. Dist OR ratio = 0.985 (0.950–1.022), ' * italic(P)[CovAdj] * ' = 0.426', 'Colon vs. Rectum OR ratio = 1.028 (0.982–1.076), ' * italic(P)[CovAdj] * ' = 0.239'))"
P2_LBL <- "atop(bold('AA / LA ratio (GCST90200979)'), atop('Prox vs. Dist OR ratio = 1.049 (0.944–1.165), ' * italic(P)[CovAdj] * ' = 0.377', 'Colon vs. Rectum OR ratio = 0.927 (0.822–1.046), ' * italic(P)[CovAdj] * ' = 0.217'))"
P3_LBL <- "atop(bold('GPC(16:0/20:4n6) (GCST90200692)'), atop('Prox vs. Dist OR ratio = 1.001 (0.934–1.073), ' * italic(P)[CovAdj] * ' = 0.971', 'Colon vs. Rectum OR ratio = 0.971 (0.896–1.052), ' * italic(P)[CovAdj] * ' = 0.470'))"

d_rs   <- sub_rs[endpoint %chin% ep_order, .(Panel = P1_LBL, endpoint, OR, OR_LCI, OR_UCI)]
d_lip1 <- sub_mr[id.exposure == "GCST90200979" & endpoint %chin% ep_order, .(Panel = P2_LBL, endpoint, OR, OR_LCI, OR_UCI)]
d_lip2 <- sub_mr[id.exposure == "GCST90200692" & endpoint %chin% ep_order, .(Panel = P3_LBL, endpoint, OR, OR_LCI, OR_UCI)]

d_sub <- rbindlist(list(d_rs, d_lip1, d_lip2))
d_sub[, Panel  := factor(Panel, levels = c(P1_LBL, P2_LBL, P3_LBL))]
d_sub[, Ep_Lbl := factor(ep_lbls[endpoint], levels = rev(unname(ep_lbls)))]
d_sub[, Group  := factor(ep_grp[endpoint],  levels = c("Proximal benign", "Distal benign", "Malignant cancer"))]

pB <- ggplot(d_sub, aes(x = OR, y = Ep_Lbl, color = Group)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = OR_LCI, xmax = OR_UCI), height = 0.22, linewidth = 0.55) +
  geom_point(size = 2.4) +
  facet_wrap(~Panel, ncol = 1, scales = "free_x", labeller = label_parsed) +
  scale_color_manual(values = c("Proximal benign" = "#1D4E89", "Distal benign" = "#0F766E", "Malignant cancer" = "#B91C1C")) +
  labs(title = expression(bold("B   Anatomical subsite effects (covariance-adjusted " * bolditalic("P")[CovAdj] * ")")),
       x = "Odds ratio (95% CI)", y = NULL) +
  theme_classic(base_size = 8.8) +
  theme(
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.35),
    strip.text       = element_text(size = 9.0, margin = margin(t = 4, b = 4, l = 4, r = 4)),
    plot.title       = element_text(face = "bold", size = 9.8),
    legend.position  = "bottom",
    legend.title     = element_blank()
  )

render_fig4 <- function() {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    print(pA + pB + patchwork::plot_layout(widths = c(1.16, 1.12)))
  } else {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(1, 10)))
    print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:5))
    print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 6:10))
  }
}

open_pdf_device("EJE_figures/Fig4_Locus_and_Subsites.pdf", width = 12.8, height = 9.5)
render_fig4()
grDevices::dev.off()

open_tiff_device("EJE_figures/Fig4_Locus_and_Subsites.tiff", width = 12.8, height = 9.5, res = 600)
render_fig4()
grDevices::dev.off()
cat("Saved EJE_figures/Fig4_Locus_and_Subsites.pdf and .tiff\n")
