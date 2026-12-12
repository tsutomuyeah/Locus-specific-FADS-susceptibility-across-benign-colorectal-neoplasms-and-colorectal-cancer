# ==============================================================================
# 06b_plot_Fig2_replication_audit.R (v3)
# Fig. 2: Cross-cohort replication slopes (with vs post-FADS) and Δβ audit
# Fixes: pi[1] plotmath subscript (no boxes), single centered legend, italic
#        FADS / r / P / P_diff / n throughout!
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

dir.create("EJE_figures", showWarnings = FALSE, recursive = TRUE)
master <- fread("finngen_R13_results/CrossCohort_01_Master_MVP_GCST_FinnGenR13_All1352.csv")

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


theme_eje <- theme_classic(base_size = 9.5) +
  theme(
    axis.line        = element_line(linewidth = 0.45, color = "#222222"),
    axis.ticks       = element_line(linewidth = 0.4,  color = "#222222"),
    axis.text        = element_text(color = "#222222", size = 8.5),
    axis.title       = element_text(color = "#111111", size = 9.2, face = "bold"),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    strip.text       = element_text(size = 8.2, color = "#1E293B"),
    plot.title       = element_text(face = "bold", size = 10.0, hjust = 0),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 8.5)
  )

strat_cols <- c("Shared" = "#1D4E89", "CRC_diff" = "#D1495B", "Exploratory" = "#7F8C8D")
strat_shps <- c("Shared" = 16,        "CRC_diff" = 17,        "Exploratory" = 15)
strat_expr <- c(
  "Shared"      = expression("Shared (" * italic(n) * " = 36)"),
  "CRC_diff"    = expression("CRC-differentiated (" * italic(n) * " = 35)"),
  "Exploratory" = expression("Exploratory (" * italic(n) * " = 25)")
)

# --- Panel A: CRC With-FADS vs Post-FADS (96 MVP CRC-nominal) ---
sub96 <- master[stratum != "Not_CRC_nominal"]
sub96[, stratum := factor(stratum, levels = c("Shared", "CRC_diff", "Exploratory"))]

stripA_1 <- "atop(bold('With Chr 11 ' * bolditalic(FADS)), atop('All 96: slope = 0.325 (0.224 to 0.426)', 'Shared 36: slope = 0.713 (0.571 to 0.855)'))"
stripA_2 <- "atop(bold('Post-' * bolditalic(FADS) * ' Exclusion (60.5–62.8 Mb)'), atop('All 96: slope = 0.031 (−0.049 to 0.111)', 'Shared 36: slope = 0.058 (−0.113 to 0.230)'))"

dt_A <- rbindlist(list(
  sub96[, .(id.exposure, stratum, x = b_crc, y = fg_b_crc,        Panel = stripA_1)],
  sub96[, .(id.exposure, stratum, x = b_crc, y = fg_b_crc_noFADS, Panel = stripA_2)]
))
dt_A[, Panel := factor(Panel, levels = c(stripA_1, stripA_2))]

pA <- ggplot(dt_A, aes(x = x, y = y, color = stratum)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4) +
  geom_point(aes(shape = stratum), size = 2.0, alpha = 0.82) +
  geom_smooth(data = dt_A, aes(x = x, y = y), method = "lm", se = TRUE,
              color = "#111111", fill = "#CBD5E1", linewidth = 0.65, inherit.aes = FALSE) +
  geom_smooth(data = dt_A[stratum == "Shared"], aes(x = x, y = y), method = "lm", se = FALSE,
              color = "#1D4E89", linetype = "dashed", linewidth = 0.65, inherit.aes = FALSE) +
  facet_wrap(~Panel, ncol = 2, labeller = label_parsed) +
  scale_color_manual(values = strat_cols, labels = strat_expr) +
  scale_shape_manual(values = strat_shps, labels = strat_expr) +
  coord_cartesian(xlim = c(-0.32, 0.32), ylim = c(-0.32, 0.32)) +
  labs(title = "A   CRC effect replication (MVP vs. FinnGen R13)",
       x = expression("MVP CRC " * beta["IVW"] * " (log-OR per SD)"),
       y = expression("FinnGen R13 CRC " * beta["IVW"])) +
  theme_eje

# --- Panel B: Benign/Polyp With-FADS vs Post-FADS (33 MVP Polyp-FDR < 0.05) ---
sub33 <- master[fdr_polyp < 0.05]
stripB_1 <- "atop(bold('With Chr 11 ' * bolditalic(FADS) * ' (33 Polyp-FDR < 0.05)'), 'slope = 0.811 (0.675 to 0.946), ' * italic(r) * ' = 0.910, ' * pi[1] * ' = 0.697')"
stripB_2 <- "atop(bold('Post-' * bolditalic(FADS) * ' Exclusion (33 Polyp-FDR < 0.05)'), 'slope = 0.028 (−0.102 to 0.158), ' * italic(P) * ' = 0.663, ' * pi[1] * ' = 0.000')"

dt_B <- rbindlist(list(
  sub33[, .(id.exposure, x = b_polyp, y = fg_b_benign,        Panel = stripB_1)],
  sub33[, .(id.exposure, x = b_polyp, y = fg_b_benign_noFADS, Panel = stripB_2)]
))
dt_B[, Panel := factor(Panel, levels = c(stripB_1, stripB_2))]

pB <- ggplot(dt_B, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4) +
  geom_point(color = "#1B7A5A", size = 2.2, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "#1B7A5A", fill = "#BBF7D0", linewidth = 0.7) +
  facet_wrap(~Panel, ncol = 2, labeller = label_parsed) +
  coord_cartesian(xlim = c(-0.18, 0.18), ylim = c(-0.18, 0.18)) +
  labs(title = "B   Benign neoplasm effect replication (MVP Polyp vs. FinnGen R13 Benign)",
       x = expression("MVP Colonic Polyp " * beta["IVW"] * " (log-OR per SD)"),
       y = expression("FinnGen R13 Benign " * beta["IVW"])) +
  theme_eje

# --- Panel C: Direct Effect-Difference Δβ Replication (NO duplicate legend!) ---
annot_C_top <- data.frame(
  x = -0.29,
  y = c(0.285, 0.240, 0.195, 0.150),
  lbl = c(
    "bold('35 CRC-differentiated traits:')",
    "bold('0/35 replicated in FinnGen')",
    "bold('slope = −0.084 (−0.183 to 0.015)')",
    "bold(bolditalic(P) * ' = 0.095, dir. conc. = 40.0%, ' * pi[1] * ' = 0.000')"
  ),
  stringsAsFactors = FALSE
)
annot_C_bot <- data.frame(
  x = 0.29,
  y = c(-0.235, -0.280),
  lbl = c(
    "'All 96 traits: slope = 0.049 (' * italic(P) * ' = 0.336)'",
    "'3/96 concordant ' * italic(P)[diff] * ' < 0.05 (exp. 2.4)'"
  ),
  stringsAsFactors = FALSE
)

pC <- ggplot(sub96, aes(x = diff_b_snp_ivw, y = fg_diff_b, color = stratum)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4) +
  geom_point(aes(shape = stratum), size = 2.2, alpha = 0.85, show.legend = FALSE) +
  geom_smooth(data = sub96[stratum == "CRC_diff"], aes(x = diff_b_snp_ivw, y = fg_diff_b),
              method = "lm", se = TRUE, color = "#D1495B", fill = "#FECACA", linewidth = 0.75, inherit.aes = FALSE) +
  geom_text(data = annot_C_top, aes(x = x, y = y, label = lbl),
            parse = TRUE, hjust = 0, vjust = 1, size = 2.65, color = "#991B1B", inherit.aes = FALSE) +
  geom_text(data = annot_C_bot, aes(x = x, y = y, label = lbl),
            parse = TRUE, hjust = 1, vjust = 0, size = 2.55, color = "#334155", inherit.aes = FALSE) +
  scale_color_manual(values = strat_cols, guide = "none") +
  scale_shape_manual(values = strat_shps, guide = "none") +
  coord_cartesian(xlim = c(-0.30, 0.30), ylim = c(-0.30, 0.30)) +
  labs(title = expression(bold("C   Cross-cohort replication of CRC–benign difference (" * Delta * beta * ")")),
       x = expression("MVP " * Delta * beta * " (CRC − Polyp)"),
       y = expression("FinnGen R13 " * Delta * beta * " (CRC − Benign)")) +
  theme_eje + theme(legend.position = "none")

render_fig2 <- function() {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    g <- (pA / (pB + pC + patchwork::plot_layout(widths = c(1.55, 1.0)))) +
      patchwork::plot_layout(heights = c(1.08, 1.0), guides = "collect") &
      theme(legend.position = "bottom")
    print(g)
  } else {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 5, heights = unit(c(1.08, 1.0), "null"))))
    print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:5))
    print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:3))
    print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 4:5))
  }
}

open_pdf_device("EJE_figures/Fig2_CrossCohort_Replication_Audit.pdf", width = 11.6, height = 8.4)
render_fig2()
grDevices::dev.off()

open_tiff_device("EJE_figures/Fig2_CrossCohort_Replication_Audit.tiff", width = 11.6, height = 8.4, res = 600)
render_fig2()
grDevices::dev.off()
cat("Saved EJE_figures/Fig2_CrossCohort_Replication_Audit.pdf and .tiff\n")
