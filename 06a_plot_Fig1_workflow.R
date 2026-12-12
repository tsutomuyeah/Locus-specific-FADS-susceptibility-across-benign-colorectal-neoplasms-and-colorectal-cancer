# ==============================================================================
# 06a_plot_Fig1_workflow.R (v3)
# Fig. 1: Three-cohort dual-outcome genetic triangulation & fine-mapping workflow
# Every mathematical symbol, subscript, superscript, and italic is rendered via
# native R plotmath (parse = TRUE) — zero Unicode missing-glyph boxes on macOS!
# ==============================================================================
suppressPackageStartupMessages({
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


boxes <- data.frame(
  box_id = 1:9,
  xmin   = c(0.45, 3.65, 6.85,   0.45, 3.65, 6.85,   0.45, 3.65, 6.85),
  xmax   = c(3.25, 6.45, 9.65,   3.25, 6.45, 9.65,   3.25, 6.45, 9.65),
  ymin   = c(6.70, 6.70, 6.70,   3.60, 3.60, 3.60,   0.50, 0.50, 0.50),
  ymax   = c(9.10, 9.10, 9.10,   6.00, 6.00, 6.00,   2.90, 2.90, 2.90),
  phase  = c(rep("Phase I", 3), rep("Phase II", 3), rep("Phase III", 3)),
  title1 = c(
    "bold('CLSA Plasma Metabolome')",
    "bold('MVP Dual-Outcome Discovery')",
    "bold('Overlap-Adjusted Stratification')",
    "bold('External Dual-Outcome Audit')",
    "bold('European CRC Meta-Analysis')",
    "bold('Locus & Mediation Dissection')",
    "bold('Multi-Tissue Multi-Signal Coloc')",
    "bold('Anatomical Subsite Audit')",
    "bold('Clinical Serum Context')"
  ),
  title2 = c(
    "bold('(Exposure Instruments)')",
    "bold('(Ancestry-Matched Biobank)')",
    "bold('(96 CRC-Nominal Traits)')",
    "bold('(FinnGen R13; 10 Endpoints)')",
    "bold('(GCST90255675; Strict action = 2)')",
    "bold('(Power, ' * Delta * beta * ' & Region-Stratified)')",
    "bold('(Chr 11 ' * phantom() %+-% phantom() * '500 kb; 1000G EUR LD)')",
    "bold('(Exact Covariance Adjustment)')",
    "bold('(ST000284; Supplementary)')"
  ),
  stringsAsFactors = FALSE
)

# Line-by-line plotmath bullet items (4 lines per box)
box_lines_list <- list(
  # Box 1
  c("'• 1,400 traits (' * italic(N) * ' = 8,299; GRCh38)'",
    "'• 1,352 harmonized (' * italic(r)^2 * ' < 0.001, ' * italic(F) * ' > 10)'",
    "'• ' * italic(P) * ' < 5' %*% 10^-6 * ' primary; 5' %*% 10^-8 * ' sens.'",
    "'• Shared CLSA IV limitation noted'"),
  # Box 2
  c("'• CRC: 10,436 cases (' * italic(N)[eff] * ' = 40,769)'",
    "'• Polyps: 73,737 cases (' * italic(N)[eff] * ' = 226,051)'",
    "'• Identical SNP sets (action = 2)'",
    "'• Empirical null overlap ' * hat(rho) * ' = 0.093'"),
  # Box 3
  c("'• Shared (CRC & Polyp): ' * italic(n) * ' = 36'",
    "'• CRC-differentiated: ' * italic(n) * ' = 35 (' * italic(P)[diff] * ' < 0.05)'",
    "'• Exploratory: ' * italic(n) * ' = 25'",
    "'• Stable at FinnGen ' * rho * ' = 0.143'"),
  # Box 4
  c("'• Primary CRC (10,545) vs. Benign'",
    "'  Colorectal (32,220; ' * hat(rho) * ' = 0.143)'",
    "'• Pure Colon (8,259 vs. 26,439; ' * hat(rho) * ' = 0.128)'",
    "'• Pure Adeno (8,624; ' * hat(rho) * ' = 0.135)'"),
  # Box 5
  c("'• 78,473 CRC cases (' * italic(N)[eff] * ' = 181,188)'",
    "'• Strict no-proxy action = 2'",
    "'• 34/96 nominal (27 FDR < 0.05)'",
    "'• 1,499-SNP availability audit log'"),
  # Box 6
  c("'• Leave-' * italic(FADS) * '-out (60.5–62.8 Mb):'",
    "'  slopes collapse; MDE80 stable'",
    "'• ' * Delta * beta * ' replication: 0/35 (slope = −0.084)'",
    "'• Inside vs. outside ' * italic(FADS) * ' AA ' * italic(P)[het] <= '0.002'"),
  # Box 7
  c("'• 4 GTEx v8 tissues ' %*% ' 6 genes (60 pairs)'",
    "'• 5 CLSA lipids (40 pairs) + indep. disease'",
    "'• coloc.abf (' * 10^-6 * '–' * 10^-4 * ') + kriging_rss'",
    "'• coloc.susie (' * italic(L) * ' = 10) + eQTLGen check'"),
  # Box 8
  c("'• 4 benign colon subsites + colon/rectum'",
    "'• Pairwise null overlap ' * hat(rho) * ' = 0.138–0.206'",
    "'• GLS Cochran\u2019s ' * italic(Q) * ' & OR ratio 95% CI'",
    "'• No heterogeneity evidence (' * italic(P) * ' > 0.12)'"),
  # Box 9
  c("'• ' * italic(N) * ' = 222 (84 H, 76 P, 62 CRC; 45.2% IV)'",
    "'• Subject bootstrap, perm & TOST'",
    "'• AA absent from assay panel'",
    "'• Post-diagnostic clinical context'")
)

# Build line coordinate data frame
line_rows <- list()
for (i in 1:9) {
  y_top <- boxes$ymax[i] - 0.96
  y_step <- 0.34
  for (j in seq_along(box_lines_list[[i]])) {
    line_rows[[length(line_rows) + 1L]] <- data.frame(
      x     = boxes$xmin[i] + 0.11,
      y     = y_top - (j - 1) * y_step,
      label = box_lines_list[[i]][j],
      stringsAsFactors = FALSE
    )
  }
}
lines_df <- do.call(rbind, line_rows)

fill_pal <- c("Phase I" = "#EBF3FA", "Phase II" = "#FEF6E7", "Phase III" = "#EAF6F1")
col_pal  <- c("Phase I" = "#1D4E89", "Phase II" = "#B75D12", "Phase III" = "#1B7A5A")

arrows_df <- data.frame(
  x    = c(3.27, 6.47, 8.25, 3.27, 6.47, 8.25, 3.27, 6.47),
  xend = c(3.63, 6.83, 8.25, 3.63, 6.83, 8.25, 3.63, 6.83),
  y    = c(7.90, 7.90, 6.68, 4.80, 4.80, 3.58, 1.70, 1.70),
  yend = c(7.90, 7.90, 6.02, 4.80, 4.80, 2.92, 1.70, 1.70)
)

phase_strips <- data.frame(
  xmin  = c(0.05, 0.05, 0.05), xmax = c(0.35, 0.35, 0.35),
  ymin  = c(6.70, 3.60, 0.50), ymax = c(9.10, 6.00, 2.90),
  phase = c("Phase I", "Phase II", "Phase III"),
  lbl   = c("PHASE I\nDiscovery", "PHASE II\nAudit", "PHASE III\nFine-Mapping")
)

p_fig1 <- ggplot() +
  geom_rect(data = phase_strips,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = phase), color = NA) +
  geom_text(data = phase_strips,
            aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = lbl, color = phase),
            angle = 90, fontface = "bold", size = 3.1, lineheight = 0.95) +
  geom_rect(data = boxes,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = phase, color = phase),
            linewidth = 0.7) +
  geom_segment(data = boxes,
               aes(x = xmin + 0.08, xend = xmax - 0.08, y = ymax - 0.72, yend = ymax - 0.72, color = phase),
               linewidth = 0.35, alpha = 0.55) +
  # Two-line parsed box headers
  geom_text(data = boxes,
            aes(x = (xmin + xmax) / 2, y = ymax - 0.24, label = title1, color = phase),
            parse = TRUE, size = 2.95) +
  geom_text(data = boxes,
            aes(x = (xmin + xmax) / 2, y = ymax - 0.52, label = title2, color = phase),
            parse = TRUE, size = 2.75) +
  # Parsed body lines
  geom_text(data = lines_df,
            aes(x = x, y = y, label = label),
            parse = TRUE, hjust = 0, vjust = 0.5, size = 2.55, color = "#1F2933") +
  geom_segment(data = arrows_df,
               aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               color = "#4A5568", linewidth = 0.65) +
  scale_fill_manual(values = fill_pal, guide = "none") +
  scale_color_manual(values = col_pal, guide = "none") +
  coord_cartesian(xlim = c(0, 9.80), ylim = c(0.35, 9.25), expand = FALSE) +
  theme_void(base_size = 10) +
  theme(plot.margin = margin(6, 6, 6, 6))

open_pdf_device("EJE_figures/Fig1_Workflow.pdf", width = 10.6, height = 6.8)
print(p_fig1)
grDevices::dev.off()

open_tiff_device("EJE_figures/Fig1_Workflow.tiff", width = 10.6, height = 6.8, res = 600)
print(p_fig1)
grDevices::dev.off()
cat("Saved EJE_figures/Fig1_Workflow.pdf and .tiff\n")
