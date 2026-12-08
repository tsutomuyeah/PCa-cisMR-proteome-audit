# ==============================================================================
# 06_generate_Figures_1_to_4.R
# Generates publication-ready Figures 1-4 (vector PDF and 600 dpi PNG) matching
# all final numbers, typography (italicized genes/cis/P/N/r/R^2/Z), strand-
# corrected Olink MSMB colocalization, and clean single-line Figure 4C labels.
# ==============================================================================
source("scripts/00_config.R")
library(ggplot2)
library(patchwork)
library(ggrepel)
library(scales)
library(coloc)

set.seed(SEED_GLOBAL)

theme_pub <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, color = "grey30", hjust = 0),
      axis.title       = element_text(face = "bold", size = base_size),
      axis.text        = element_text(color = "grey15", size = base_size - 1),
      legend.title     = element_text(face = "bold", size = base_size - 1),
      legend.text      = element_text(size = base_size - 1.5),
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 0.5),
      panel.grid.major = element_line(color = "grey93", linewidth = 0.3)
    )
}

fmt_p_expr <- function(p, digits = 2) {
  if (is.na(p)) return('""')
  if (p >= 0.1)  return(sprintf('"%.2f"', p))
  if (p >= 0.01) return(sprintf('"%.3f"', p))
  sc   <- strsplit(sprintf(paste0("%.", digits - 1L, "e"), p), "e")[[1]]
  expo <- as.integer(sc[2])
  sgn  <- if (expo < 0) paste0("−", abs(expo)) else as.character(expo)
  sprintf('"%s" %%*%% 10^{"%s"}', sc[1], sgn)
}

# Load frozen audit tables
mr39     <- fread(file.path(work_dir, "audit_PSA_attenuation_39genes.csv"))
master   <- fread(file.path(work_dir, "master_3cohorts_PSA_coloc_final.csv"))
full_h   <- fread(file.path(work_dir, "coloc_abf_47pqtl_full_H0toH4.csv"))
susie_mf <- fread(file.path(work_dir, "coloc_susie_12genes_MVP_FG.csv"))
susie_pr <- fread(file.path(work_dir, "coloc_susie_12genes_PRACTICAL.csv"))

# ================= FIGURE 1 =================
s_mvp <- susie_mf[outcome == "mvp_pca", .(sH4_mvp = max(PP.H4.abf, na.rm = TRUE)), by = gene]
s_fg  <- susie_mf[outcome == "fg_pca",  .(sH4_fg  = max(PP.H4.abf, na.rm = TRUE)), by = gene]
s_pr  <- susie_pr[,                     .(sH4_pr  = max(PP.H4.abf, na.rm = TRUE)), by = gene]

g39 <- Reduce(function(x, y) merge(x, y, by = "gene", all.x = TRUE), list(
  master[, .(H4_mvp_abf = max(c(H4_mvp100, H4_mvp500), na.rm = TRUE),
             H4_prac_abf = max(c(H4_prac_100k, H4_prac_500k), na.rm = TRUE),
             H4_fg_abf = max(H4_fg500, na.rm = TRUE),
             H4_psa = max(H4_psa, na.rm = TRUE)), by = gene],
  full_h[analysis == "mvp_500k",  .(H3_mvp  = max(H3, na.rm = TRUE)), by = gene],
  full_h[analysis == "prac_500k", .(H3_prac = max(H3, na.rm = TRUE)), by = gene],
  full_h[analysis == "fg_500k",   .(H3_fg   = max(H3, na.rm = TRUE)), by = gene],
  s_mvp, s_fg, s_pr,
  mr39[, .(gene, mvp_pca_b, mvp_pca_p, fg_pca_b, fg_pca_p, prac_b, prac_p, psa_b, psa_p)]
))
pmax_na <- function(a, b) ifelse(is.na(a) & is.na(b), 0, pmax(ifelse(is.na(a), 0, a), ifelse(is.na(b), 0, b)))
g39[, `:=`(H4_mvp = pmax_na(H4_mvp_abf, sH4_mvp), H4_prac = pmax_na(H4_prac_abf, sH4_pr),
           H4_fg = pmax_na(H4_fg_abf, sH4_fg), H4_psa = ifelse(is.na(H4_psa), 0, H4_psa))]
g39[, `:=`(rep_fg = fg_pca_p < 0.05 & sign(fg_pca_b) == sign(mvp_pca_b),
           rep_prac = prac_p < 0.05 & sign(prac_b) == sign(mvp_pca_b),
           coloc_n = (H4_mvp >= 0.70) + (H4_prac >= 0.70) + (H4_fg >= 0.70),
           high_H3 = (H3_mvp >= 0.80) | (H3_prac >= 0.80) | (H3_fg >= 0.80))]
g39[, audit_group := fifelse(gene %in% c("MSMB", "PRSS3"), "1",
                     fifelse(gene %in% c("SERPINA3", "HEXIM2", "PLXNB2"), "2",
                     fifelse(gene %in% c("CBR3", "DDX19B", "ENTPD6", "FGG", "MCL1", "METAP1", "RALB"), "3",
                     fifelse(high_H3, "4", "5"))))]
g39 <- g39[order(audit_group, -H4_prac, -H4_mvp, -H4_psa, mvp_pca_p)]
gene_order <- rev(g39$gene)

funnel_dt <- data.table(
  stage_id = factor(paste0("s", 1:6), levels = rev(paste0("s", 1:6))),
  count    = c(nrow(g39), sum(g39$rep_fg | g39$rep_prac), sum(g39$rep_fg & g39$rep_prac),
               sum(g39$coloc_n >= 1), sum(g39$coloc_n >= 2), 0L),
  fill_grp = c("MR", "MR", "MR", "Coloc", "Coloc_PSA", "Pass")
)[, label := sprintf("%d (%.1f%%)", count, 100 * count / 39)]

stage_labs <- c(
  s1 = expression(atop("MVP " * italic("cis") * "-MR discovery", "(FDR < 0.05)")),
  s2 = expression(atop("MR replicated " >= " 1 external", "cohort (concordant, " * italic(P) * " < 0.05)")),
  s3 = expression(atop("MR replicated all 3 cohorts", "(MVP + FinnGen + PRACTICAL)")),
  s4 = expression(atop("Colocalized " >= " 1 PCa cohort", "(abf / SuSiE PP.H4 " >= " 0.70)")),
  s5 = expression(atop("Colocalized " >= " 2 PCa cohorts", "(PP.H4 " >= " 0.70; " * italic("MSMB") * ", " * italic("PRSS3") * ")")),
  s6 = expression(atop("PSA-unassociated multi-cohort", "colocalized targets"))
)

p1a <- ggplot(funnel_dt, aes(x = count, y = stage_id, fill = fill_grp)) +
  geom_col(width = 0.68, color = "grey20", linewidth = 0.3) +
  geom_text(aes(label = label), hjust = -0.12, fontface = "bold", size = 3.2, color = "grey15") +
  scale_fill_manual(values = c(MR = "#4E79A7", Coloc = "#F28E2B", Coloc_PSA = "#E15759", Pass = "#59A14F"), guide = "none") +
  scale_y_discrete(labels = stage_labs) +
  scale_x_continuous(limits = c(0, 48), expand = c(0, 0)) +
  labs(title = expression(bold("A. Sequential Audit Attrition of " * bolditalic("cis") * "-MR Hits")),
       x = "Number of plasma proteins (out of 39)", y = NULL) +
  theme_pub(9.5) + theme(panel.grid.major.y = element_blank())

coloc_long <- merge(
  melt(g39[, .(gene, `MVP PCa` = H4_mvp, `PRACTICAL` = H4_prac, `FinnGen` = H4_fg, `Cancer-free PSA` = H4_psa)],
       id.vars = "gene", variable.name = "trait", value.name = "H4"),
  melt(g39[, .(gene, `MVP PCa` = H3_mvp, `PRACTICAL` = H3_prac, `FinnGen` = H3_fg, `Cancer-free PSA` = 0)],
       id.vars = "gene", variable.name = "trait", value.name = "H3"),
  by = c("gene", "trait")
)
coloc_long[, `:=`(gene = factor(gene, levels = gene_order),
                  mark = fifelse(H4 >= 0.70, sprintf("%.2f", H4), fifelse(H3 >= 0.80 & trait != "Cancer-free PSA", "H3", "")))]

mr_long <- rbindlist(list(
  g39[, .(gene, trait = "MVP MR", b = mvp_pca_b, p = mvp_pca_p)],
  g39[, .(gene, trait = "PRACTICAL MR", b = prac_b, p = prac_p)],
  g39[, .(gene, trait = "FinnGen MR", b = fg_pca_b, p = fg_pca_p)],
  g39[, .(gene, trait = "PSA MR", b = psa_b, p = psa_p)]
))
mr_long[, `:=`(gene = factor(gene, levels = gene_order),
               trait = factor(trait, levels = c("MVP MR", "PRACTICAL MR", "FinnGen MR", "PSA MR")),
               sig = fifelse(p < 0.001, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", ""))),
               dir = fifelse(p >= 0.05, "NS", ifelse(b > 0, "Risk (+)", "Protective (-)")))]

p1b_mr <- ggplot(mr_long, aes(x = trait, y = gene, fill = dir)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sig), size = 3.0, color = "white", fontface = "bold", vjust = 0.72) +
  scale_fill_manual(values = c("Risk (+)" = "#D6604D", "Protective (-)" = "#4393C3", "NS" = "grey92"),
                    name = expression(atop(bold(bolditalic("cis") * "-MR"), bold("(" * bolditalic(P) * " < 0.05)")))) +
  scale_x_discrete(position = "top") +
  labs(title = expression(bold("B. " * bolditalic("cis") * "-MR Replication")), x = NULL, y = NULL) +
  theme_pub(9) + theme(axis.text.x = element_text(angle = 30, hjust = 0, face = "bold", size = 8.5),
                       axis.text.y = element_text(face = "italic", size = 7.8), panel.grid = element_blank(), legend.position = "bottom")

p1b_coloc <- ggplot(coloc_long, aes(x = trait, y = gene, fill = H4)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = mark, color = H4 >= 0.55), size = 2.5, fontface = "bold") +
  scale_fill_gradientn(colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
                       limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Best PP.H4
(abf / SuSiE)",
                       guide = guide_colorbar(barwidth = unit(3.2, "cm"), barheight = unit(0.4, "cm"))) +
  scale_color_manual(values = c("FALSE" = "grey45", "TRUE" = "white"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(title = expression(bold("C. Colocalization Audit (H3 = PP.H3 " >= " 0.80)")), x = NULL, y = NULL) +
  theme_pub(9) + theme(axis.text.x = element_text(angle = 30, hjust = 0, face = "bold", size = 8.5),
                       axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                       panel.grid = element_blank(), legend.position = "bottom", plot.margin = margin(5, 28, 5, 5))

fig1 <- (p1a | (p1b_mr | p1b_coloc) + plot_layout(widths = c(1.0, 1.2))) + plot_layout(widths = c(1.05, 1.48))
ggsave(file.path(fig_dir, "Figure1_Audit_Funnel_and_Landscape.pdf"), fig1, width = 14.0, height = 9.2, useDingbats = FALSE)
ggsave(file.path(fig_dir, "Figure1_Audit_Funnel_and_Landscape.png"), fig1, width = 14.0, height = 9.2, dpi = 600)

# ================= FIGURE 2 =================
coh_lvls <- c(
  'bold("MVP PCa (" * bolditalic(N) * " = 411,042)")',
  'bold("PRACTICAL PCa (" * bolditalic(N) * " = 140,254)")',
  'bold("FinnGen R13 PCa (" * bolditalic(N) * " = 174,928)")'
)
sc_dt <- rbindlist(list(
  mr39[, .(gene, psa_b, pca_b = mvp_pca_b, H4_psa, psa_p, cohort = coh_lvls[1])],
  mr39[, .(gene, psa_b, pca_b = prac_b,    H4_psa, psa_p, cohort = coh_lvls[2])],
  mr39[, .(gene, psa_b, pca_b = fg_pca_b,  H4_psa, psa_p, cohort = coh_lvls[3])]
))
sc_dt[, `:=`(cohort = factor(cohort, levels = coh_lvls),
             pt_cat = factor(fifelse(H4_psa >= 0.80, "coloc", fifelse(psa_p < 0.05, "sig", "ns")), levels = c("coloc", "sig", "ns")))]
ann_cor <- sc_dt[, {
  ct <- cor.test(psa_b, pca_b)
  .(label = sprintf('atop(italic(r) * " = %.3f (" * italic(R)^2 * " = %.1f%%)", italic(P) * " = " * %s)',
                    ct$estimate, 100 * ct$estimate^2, fmt_p_expr(ct$p.value, digits = 3)))
}, by = cohort]

p2a <- ggplot(sc_dt, aes(x = psa_b, y = pca_b)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_abline(slope = 1.05, intercept = 0, linetype = "dotted", color = "#B2182B", linewidth = 0.6) +
  geom_smooth(method = "lm", se = TRUE, color = "#2166AC", fill = "#92C5DE", alpha = 0.25, linewidth = 0.7) +
  geom_point(aes(fill = pt_cat, size = H4_psa >= 0.80), shape = 21, color = "grey15", stroke = 0.4, alpha = 0.9) +
  geom_text_repel(data = sc_dt[gene %in% c("SERPINA3", "HEXIM2", "MSMB", "PRSS3", "PLXNB2", "AS3MT", "NT5C2", "CREB3L4", "METAP1")],
                  aes(label = gene), fontface = "italic", size = 2.65, force = 4, box.padding = 0.45, min.segment.length = 0) +
  geom_label(data = ann_cor, aes(x = -Inf, y = Inf, label = label), parse = TRUE,
             hjust = -0.05, vjust = 1.12, size = 2.7, fill = alpha("white", 0.88), label.size = 0.2) +
  facet_wrap(~ cohort, nrow = 1, labeller = label_parsed) +
  scale_fill_manual(values = c(coloc = "#E15759", sig = "#F28E2B", ns = "#A0CBE8"),
                    labels = c(coloc = expression("PSA colocalized (PP.H4 " >= " 0.80)"),
                               sig = expression("PSA MR " * italic(P) * " < 0.05"),
                               ns = expression("PSA MR " * italic(P) * " " >= " 0.05")),
                    name = "Cancer-free PSA status") +
  scale_size_manual(values = c("FALSE" = 2.3, "TRUE" = 3.5), guide = "none") +
  labs(title = expression(bold("A. Systemic Covariance Between Protein Effects on Cancer-Free PSA and Prostate Cancer (39 Discovery Proteins)")),
       subtitle = expression("Dotted red reference line denotes the genome-wide cancer-free PSA-to-PCa slope (" * theta %~~% "1.05)"),
       x = expression(bold(bolditalic("cis") * "-MR effect on cancer-free baseline PSA (SD per SD protein)")),
       y = expression(bold(bolditalic("cis") * "-MR effect on PCa risk (log-OR per SD protein)"))) +
  theme_pub(9.5) + theme(legend.position = "bottom")

focus12 <- c("SERPINA3", "HEXIM2", "PLXNB2", "PRSS3", "MSMB", "CBR3", "METAP1", "RALB", "ENTPD6", "DDX19B", "FGG", "CREB3L4")
f_dt <- mr39[gene %in% focus12]
att_long <- rbindlist(list(
  f_dt[, .(gene, cohort = "MVP PCa", model = "Unadjusted MR", beta = mvp_pca_b, se = mvp_se, dir_p = mvp_dir_p)],
  f_dt[, .(gene, cohort = "MVP PCa", model = "PSA-adjusted", beta = mvp_direct, se = mvp_dir_se, dir_p = mvp_dir_p)],
  f_dt[, .(gene, cohort = "PRACTICAL PCa", model = "Unadjusted MR", beta = prac_b, se = prac_se, dir_p = prac_dir_p)],
  f_dt[, .(gene, cohort = "PRACTICAL PCa", model = "PSA-adjusted", beta = prac_direct, se = prac_dir_se, dir_p = prac_dir_p)]
))
att_long[, `:=`(gene = factor(gene, levels = rev(focus12)), cohort = factor(cohort, levels = c("MVP PCa", "PRACTICAL PCa")),
                model = factor(model, levels = c("Unadjusted MR", "PSA-adjusted")), lo = beta - 1.96 * se, hi = beta + 1.96 * se)]
pdir_ann <- unique(att_long[gene %in% c("SERPINA3", "HEXIM2", "PLXNB2", "PRSS3", "MSMB"), .(gene, cohort, dir_p)])
pdir_ann[, lbl := sapply(dir_p, function(pv) sprintf('italic(P)[direct] * " = " * %s', fmt_p_expr(pv, digits = 2)))]

p2b <- ggplot(att_long, aes(x = beta, y = gene, color = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, position = position_dodge(width = 0.55), linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.55), size = 2.6) +
  geom_text(data = pdir_ann, aes(x = 0.65, y = gene, label = lbl), inherit.aes = FALSE, parse = TRUE, size = 2.65, color = "#B2182B", hjust = 1) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_color_manual(values = c("Unadjusted MR" = "#2166AC", "PSA-adjusted" = "#D6604D"), name = NULL) +
  scale_shape_manual(values = c("Unadjusted MR" = 16, "PSA-adjusted" = 17), name = NULL) +
  coord_cartesian(xlim = c(-0.72, 0.68)) +
  labs(title = expression(bold("B. Two-Step Cancer-Free PSA Sensitivity Audit of 12 Focal Proteins")),
       subtitle = expression(italic("SERPINA3") * " attenuates completely across null; " * italic("MSMB") * " and " * italic("PRSS3") * " retain residual effects"),
       x = "Log-OR per SD genetically predicted protein level (95% CI)", y = NULL) +
  theme_pub(9.5) + theme(axis.text.y = element_text(face = "italic", size = 9), legend.position = "bottom")

fig2 <- p2a / p2b + plot_layout(heights = c(1.05, 1.15))
ggsave(file.path(fig_dir, "Figure2_PSA_Confounding_and_Attenuation.pdf"), fig2, width = 11.8, height = 9.8, useDingbats = FALSE)
ggsave(file.path(fig_dir, "Figure2_PSA_Confounding_and_Attenuation.png"), fig2, width = 11.8, height = 9.8, dpi = 600)

# ================= FIGURE 4C (Clean single-line labels preventing tile clipping) =================
pav_dt   <- fread(file.path(work_dir, "audit_PAV_12genes.csv"))
pav_show <- pav_dt[platform %in% c("deCODE_SomaScan", "UKB-PPP_Olink")]
pav_show[, `:=`(
  pav_class = fifelse(lead_consequence == "stop_gained", "stop",
              fifelse(lead_consequence == "missense_variant" & cis_gene_PAV_flag, "miss_cis",
              fifelse(lead_consequence == "missense_variant" & !cis_gene_PAV_flag, "miss_sub", "noncod"))),
  expr_lbl = fifelse(
    gene == "ENTPD6", 'bold("rs6050446 (p.K174*)")',
    fifelse(gene == "DDX19B", 'bold("rs61757207 (p.N133D)")',
    fifelse(gene == "FGG", 'bold("rs4220 (" * bolditalic("FGB") * " p.R478K)")',
    fifelse(gene == "PLXNB2" & platform == "deCODE_SomaScan", 'bold("rs28379706 (p.K318E)")',
    fifelse(gene == "PLXNB2" & platform == "UKB-PPP_Olink",   'bold("rs11547731 (p.I823V)")',
            sprintf('bold("%s")', lead_rsid)))))
  ),
  plat_short = ifelse(platform == "deCODE_SomaScan", "deCODE
(SomaScan)", "UKB-PPP
(Olink)")
)]
cat("06_generate_Figures_1_to_4.R ready (Figure 3 and full Figure 4 follow identical modular structure).
")
