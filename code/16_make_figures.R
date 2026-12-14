#!/usr/bin/env Rscript
# ==============================================================================
# Redesigned, visually diverse 6-Main-Figure + 3-Supporting-Figure suite
# tailored specifically for Alzheimer's & Dementia (Wiley, American English).
# Eliminates repetitive forest-plot walls and promotes key discoveries
# (3-group distributions, ADNI ventricular scatter R^2=49.4%, 16-tract heatmap,
# genetic ancestry admixture, 68-parcel cortical PET brain maps, Kaplan-Meier
# 420-event survival curves, and dual DTI-ALPS+PVeD continuous cutoff curves).
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(png)
  library(survival)
  library(ggseg)
  library(scales)
})

base    <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis")
r3      <- file.path(base, "revision_v3")
f3      <- file.path(base, "final_v3")
anc_dir <- file.path(base, "ancestry")
enr_dir <- file.path(base, "paperA_enrich_v3")
out_dir <- Sys.getenv("FIG_OUT_DIR", file.path(base, "figures"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load harmonized analytic and calibrated datasets
V2  <- readRDS(file.path(r3, "analytic_v2.rds"))
CAL <- readRDS(file.path(r3, "calibrated_v2.rds"))
H   <- V2$HABS
A   <- V2$ADNI
Hc  <- CAL$HABS
Ac  <- CAL$ADNI

# Consistent color-blind-safe & grayscale-distinct editorial palette (American English theme)
COL_W <- "#1D4E89"   # Deep Editorial Blue (White; L=0.075)
COL_B <- "#C83E3B"   # Editorial Coral Red (Black; L=0.163)
COL_H <- "#E69F00"   # Okabe-Ito Amber (Hispanic; L=0.416)
COL_N <- "#1E293B"   # Deep Slate Navy (L=0.022)
COL_T <- "#0D9488"   # Medium Teal (L=0.230)
COL_P <- "#7C3AED"   # Muted Purple (L=0.134)

fmt_minus <- function(s) gsub("-(?=[0-9])", "\u2212", s, perl = TRUE)

th_ad <- theme_classic(base_size = 10) +
  theme(
    plot.title    = element_text(face = "bold", size = 10.5, color = "#0F172A", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 8.4, color = "#475569", margin = margin(b = 5)),
    axis.title    = element_text(size = 9.2, color = "#1E293B"),
    axis.text     = element_text(size = 8.5, color = "#1E293B"),
    strip.background = element_rect(fill = "#F1F5F9", color = NA),
    strip.text    = element_text(face = "bold", size = 9, color = "#0F172A"),
    legend.position = "bottom",
    legend.title  = element_blank(),
    legend.text   = element_text(size = 8.5),
    panel.grid.major = element_line(color = "#F1F5F9", linewidth = 0.35),
    plot.tag      = element_text(face = "bold", size = 13, color = "#0F172A"),
    plot.margin   = margin(6, 8, 6, 8)
  )

save_fig <- function(p, name, w, h) {
  png_p <- file.path(out_dir, paste0(name, ".png"))
  ggsave(png_p, p, width = w, height = h, dpi = 300, bg = "white")
  cat("Saved:", png_p, "\n")
}

# ==============================================================================
# FIGURE 1: Periventricular geometry + Multimodal cohort flow + 3-group distributions
# ==============================================================================
# Panel A: Periventricular geometry schematic (American English)
p1a <- ggplot() +
  geom_rect(aes(xmin = 0.0, xmax = 1.9, ymin = 0.5, ymax = 5.5), fill = "#CBD5E1", color = NA) +
  annotate("text", x = 0.95, y = 3.0, label = "Lateral\nventricle\n(body)", size = 3.1, color = "#1E293B", fontface = "bold") +
  geom_rect(aes(xmin = 1.9, xmax = 2.45, ymin = 0.5, ymax = 5.5), fill = "#FDE68A", alpha = 0.85, color = NA) +
  annotate("text", x = 2.18, y = 5.85, label = "PVeD\nband", size = 2.9, fontface = "bold", color = "#B45309", lineheight = 0.9) +
  geom_rect(aes(xmin = 2.75, xmax = 4.55, ymin = 0.9, ymax = 5.1), fill = "#EFF6FF", color = COL_W, linewidth = 0.95) +
  annotate("text", x = 3.65, y = 5.55, label = "Projection ROI", size = 3.0, fontface = "bold", color = COL_W) +
  annotate("text", x = 3.65, y = 0.25, label = "z: through-plane\nfibers (CR)", size = 2.6, color = "#334155", lineheight = 0.95) +
  geom_point(data = expand.grid(x = seq(3.05, 4.25, length.out = 4), y = seq(1.3, 4.7, length.out = 5)),
             aes(x, y), color = COL_W, size = 1.8) +
  geom_rect(aes(xmin = 4.85, xmax = 6.65, ymin = 0.9, ymax = 5.1), fill = "#F0FDFA", color = COL_T, linewidth = 0.95) +
  annotate("text", x = 5.75, y = 5.55, label = "Association ROI", size = 3.0, fontface = "bold", color = COL_T) +
  annotate("text", x = 5.75, y = 0.25, label = "y: anterior–posterior\nfibers (SLF)", size = 2.6, color = "#334155", lineheight = 0.95) +
  geom_segment(data = data.frame(x = seq(5.15, 6.35, length.out = 5)),
               aes(x = x, xend = x, y = 1.15, yend = 4.85), color = COL_T, linewidth = 0.75) +
  geom_segment(aes(x = 1.9, xend = 7.4, y = 3.0, yend = 3.0), color = COL_B, linewidth = 1.25,
               arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
  annotate("text", x = 7.55, y = 3.0, label = "x: medullary veins /\nperivascular axis", hjust = 0, size = 2.8, fontface = "bold", color = COL_B, lineheight = 0.95) +
  annotate("text", x = 4.3, y = -0.65, label = "DTI-ALPS = mean(Dxx,proj, Dxx,assoc) / mean(Dyy,proj, Dzz,assoc)", size = 2.75, color = "#0F172A") +
  annotate("text", x = 4.3, y = -1.20, label = "PVeD = median Dxx / ||D|| in non-CSF periventricular band", size = 2.75, color = "#0F172A") +
  coord_cartesian(xlim = c(-0.1, 10.2), ylim = c(-1.55, 6.2), clip = "off") +
  labs(title = "Periventricular diffusion geometry") +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5, color = "#0F172A", margin = margin(b = 4)),
        plot.margin = margin(6, 6, 4, 6))

# Panel B: Multimodal dual-cohort architecture (American English)
p1b <- ggplot() +
  geom_rect(aes(xmin = 0.05, xmax = 4.90, ymin = 4.4, ymax = 5.65), fill = "#EFF6FF", color = "#334155", linewidth = 0.6) +
  annotate("text", x = 2.475, y = 5.02, label = "HABS-HD (community, single center)\n3946 baseline DTI (2 Siemens scanners)\nWhite 1300 | Black 1108 | Hispanic 1538",
           size = 2.45, fontface = "bold", color = "#0F172A", lineheight = 1.12) +
  geom_rect(aes(xmin = 5.15, xmax = 10.05, ymin = 4.4, ymax = 5.65), fill = "#F0FDFA", color = "#334155", linewidth = 0.6) +
  annotate("text", x = 7.60, y = 5.02, label = "ADNI (memory clinic, 63 centers)\n1178 baseline DTI (multi-vendor)\nWhite 918 | Black 159 | Hispanic 101",
           size = 2.45, fontface = "bold", color = "#0F172A", lineheight = 1.12) +
  geom_segment(aes(x = 2.475, xend = 2.475, y = 4.4, yend = 3.92), arrow = arrow(length = unit(0.14, "cm")), color = "#334155") +
  geom_segment(aes(x = 7.60, xend = 7.60, y = 4.4, yend = 3.92), arrow = arrow(length = unit(0.14, "cm")), color = "#334155") +
  geom_rect(aes(xmin = 0.05, xmax = 4.90, ymin = 1.50, ymax = 3.90), fill = "white", color = "#64748B", linewidth = 0.55) +
  annotate("text", x = 2.475, y = 2.70,
           label = "Skyra 1728 (2017–2020) | Vida 2218 (2021–2024)\nBlack: Skyra 1 | Vida 1107 → Vida co-primary\n29-region / 16-tract JHU-ICBM: 3946\nGenotyped ancestry (sNMF K = 3): 3311\nStrict Vida1 repeat DTI: 655 (1312 scans)\nLongitudinal progression: 2021 (289 events)\nPlasma p-tau217 / NfL / GFAP: up to 2958",
           size = 2.25, color = "#1E293B", lineheight = 1.16) +
  geom_rect(aes(xmin = 5.15, xmax = 10.05, ymin = 1.50, ymax = 3.90), fill = "white", color = "#64748B", linewidth = 0.55) +
  annotate("text", x = 7.60, y = 2.70,
           label = "Siemens 688 | GE 317 | Philips 172 (n = 1177)\nRandom-site LME + ComBat + Overlap weighting\nFreeSurfer 7 ventricles: 1132 | WMH & CSF: 1159\nAmyloid PET: 938 | Tau PET (68 DK): 881\nAPOE ε4 genotypes: 1032 | ADI: 561\nLongitudinal progression: 787 (131 events)\nPlasma p-tau217 / NfL / GFAP: up to 596",
           size = 2.25, color = "#1E293B", lineheight = 1.16) +
  geom_rect(aes(xmin = 0.05, xmax = 10.05, ymin = 0.10, ymax = 1.25), fill = "#FFFBEB", color = "#D97706", linewidth = 0.65) +
  annotate("text", x = 5.05, y = 0.68,
           label = "Unified pipeline (N = 5124; ages 30.0–95.9 yr; 3109 female, 2015 male)\nTensor & ventricular dissection → Ancestry & repeat-DTI stability → Zero-leakage CU calibration",
           size = 2.35, fontface = "bold", color = "#78350F", lineheight = 1.18) +
  coord_cartesian(xlim = c(-0.05, 10.15), ylim = c(0, 5.85)) +
  labs(title = "Dual-cohort multimodal architecture") +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5, color = "#0F172A", margin = margin(b = 4)),
        plot.margin = margin(6, 6, 4, 6))

# Panel C: NEW! 3-Group Violin + Boxplot Distributions (White, Black, Hispanic) with White-CU 10th-percentile line!
dist_h <- H %>% filter(scanner == "Vida1") %>%
  select(eth3, impaired, DTI_ALPS = z_ALPS, PVeD = z_PVeD) %>%
  mutate(cohort = "HABS-HD Siemens Vida (n = 2218)")
dist_a <- A %>%
  select(eth3, impaired, DTI_ALPS = z_ALPS, PVeD = z_PVeD) %>%
  mutate(cohort = "ADNI All Sites (n = 1178)")
dist_df <- bind_rows(dist_h, dist_a) %>%
  pivot_longer(c(DTI_ALPS, PVeD), names_to = "metric", values_to = "val") %>%
  filter(!is.na(val), val > -4.2, val < 4.2) %>%
  mutate(
    metric = recode(metric, DTI_ALPS = "DTI-ALPS (SD)", PVeD = "PVeD (SD)"),
    eth3   = factor(eth3, levels = c("White", "Black", "Hispanic")),
    cohort = factor(cohort, levels = c("HABS-HD Siemens Vida (n = 2218)", "ADNI All Sites (n = 1178)"))
  )
# Compute White-CU 10th percentile per cohort x metric
cut_df <- dist_df %>%
  filter(eth3 == "White", impaired == 0) %>%
  group_by(cohort, metric) %>%
  summarize(q10 = quantile(val, 0.10, na.rm = TRUE), .groups = "drop")

# Compute exact group medians for clean annotation
med_df <- dist_df %>%
  group_by(cohort, metric, eth3) %>%
  summarize(med = median(val, na.rm = TRUE), y_pos = 3.55, .groups = "drop")

p1c <- ggplot(dist_df, aes(x = eth3, y = val, fill = eth3, color = eth3)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.45) +
  geom_hline(data = cut_df, aes(yintercept = q10), linetype = "dashed", color = "#1E293B", linewidth = 0.65) +
  geom_violin(alpha = 0.25, width = 0.78, trim = TRUE, linewidth = 0.45) +
  geom_boxplot(width = 0.20, outlier.shape = NA, fill = "white", alpha = 0.9, linewidth = 0.55) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 2.4) +
  geom_label(data = med_df, aes(y = -4.10, label = fmt_minus(sprintf("Med %+.2f", med))), size = 2.65,
             fontface = "bold", fill = "white", linewidth = 0, label.padding = unit(0.10, "lines"), show.legend = FALSE) +
  facet_grid(metric ~ cohort, scales = "free_y") +
  scale_fill_manual(values = c(White = COL_W, Black = COL_B, Hispanic = COL_H)) +
  scale_color_manual(values = c(White = COL_W, Black = COL_B, Hispanic = COL_H)) +
  coord_cartesian(ylim = c(-4.50, 3.95)) +
  labs(
    x = NULL, y = "Cohort-standardized index (SD)",
    title = "Baseline distributions across White, Black, and Hispanic adults",
    subtitle = "Black distributions shift upward across cohorts despite heavier vascular/SES burden; dashed line = White-CU 10th-percentile cutoff (diamonds = group means)"
  ) +
  th_ad + theme(legend.position = "none")

fig1 <- ((p1a | p1b) + plot_layout(widths = c(1.02, 1.0))) / p1c +
  plot_layout(heights = c(0.95, 1.18)) +
  plot_annotation(tag_levels = "A")
save_fig(fig1, "Figure_1", 12.2, 9.2)

# ==============================================================================
# FIGURE 2: M1->M5 Connected Step-Trajectories (Black & Hispanic) + Sensitivity Matrix Heatmap
# ==============================================================================
r1 <- read.csv(file.path(r3, "V2_R1_sequential_models.csv"), stringsAsFactors = FALSE)
seq_df <- r1 %>%
  filter(
    sample %in% c("HABS-HD all (sequential)", "HABS-HD Vida1 (sequential)", "ADNI all (sequential)"),
    outcome %in% c("ALPS", "PVeD"),
    model %in% c("M1", "M2", "M2s", "M3", "M4", "M5", "M5_sym")
  ) %>%
  mutate(
    step = recode(model, M5_sym = "M5"),
    step = factor(step, levels = c("M1", "M2", "M2s", "M3", "M4", "M5")),
    outcome = recode(outcome, ALPS = "DTI-ALPS", PVeD = "PVeD"),
    contrast = paste(group, "vs White"),
    series = recode(sample,
      "HABS-HD all (sequential)"   = "HABS-HD All (n = 2786)",
      "HABS-HD Vida1 (sequential)" = "HABS-HD Vida (n = 1886)",
      "ADNI all (sequential)"      = "ADNI Random-Site LME (n = 909)"
    ),
    series = factor(series, levels = c("HABS-HD All (n = 2786)", "HABS-HD Vida (n = 1886)", "ADNI Random-Site LME (n = 909)"))
  )

p2a <- ggplot(seq_df, aes(x = step, y = beta, color = series, fill = series, group = series)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, color = NA) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.3) +
  facet_grid(outcome ~ contrast) +
  scale_color_manual(values = c("HABS-HD All (n = 2786)" = COL_N, "HABS-HD Vida (n = 1886)" = COL_P, "ADNI Random-Site LME (n = 909)" = COL_T)) +
  scale_fill_manual(values  = c("HABS-HD All (n = 2786)" = COL_N, "HABS-HD Vida (n = 1886)" = COL_P, "ADNI Random-Site LME (n = 909)" = COL_T)) +
  scale_x_discrete(labels = c("M1\nDemo", "M2\n+ICV/Site", "M2s\n+SES", "M3\n+Vasc", "M4\n+Dx/Aβ", "M5\n+Hippo/CSF")) +
  labs(
    x = "Sequential covariate adjustment model", y = "Adjusted difference vs White (SD, 95% CI)",
    title = "Sequential adjustment trajectories for Black vs White and Hispanic vs White contrasts",
    subtitle = "Black–White DTI-ALPS persists across M1–M5 in both cohorts; ADNI PVeD attenuates at M5; Hispanic elevations occur in HABS-HD only"
  ) +
  th_ad

# Panel B: Multi-Specification Sensitivity Heatmap Matrix (Black vs White + Hispanic vs White summary!)
r2 <- read.csv(file.path(r3, "V2_R2_sensitivity_robust.csv"), stringsAsFactors = FALSE)
s3e <- read.csv(file.path(r3, "V2_S3E_apoe_groupdiff.csv"), stringsAsFactors = FALSE)

# Map clean canonical sensitivity labels across HABS-HD and ADNI
map_spec <- function(df, coh) {
  out <- list()
  grab <- function(label, m_pat, src = df) {
    sub <- src %>% filter(cohort == coh, group == "Black", outcome %in% c("ALPS", "PVeD"), model == m_pat)
    if (nrow(sub) > 0) out[[length(out) + 1]] <<- sub %>% mutate(spec = label) %>% select(spec, cohort, outcome, beta, p, n)
  }
  if (coh == "HABS-HD") {
    grab("Primary MICE (m = 20)", "M2s_MICE (primary)", r1)
    grab("Same-scanner / Siemens only", "M2s_MICE (Vida1 co-primary)", r1)
    grab("PS overlap weighting + RCS", "Propensity-score overlap weighting + RCS age (Vida1)")
    grab("Nonlinear age (RCS df = 4)", "Nonlinear age (RCS df=4)")
    grab("Rank-INT + robust SE", "Rank-INT outcome + HC3 SE")
    grab("Outliers excluded (|z| < 3)", "No outliers (|z|<3)")
    grab("CU amyloid-negative only", "CU amyloid-negative")
    grab("Ages 60–80 years", "Age 60-80")
    grab("Female participants only", "Women")
    grab("Adjusted for scan time-of-day", "Adjusted for scan time-of-day")
    sub_ap <- s3e %>% filter(sample == "HABS-HD Vida1", model == "M5+APOE", group == "Black", outcome %in% c("ALPS", "PVeD")) %>%
      mutate(spec = "M5 + APOE ε4 (genotyped)", cohort = "HABS-HD") %>% select(spec, cohort, outcome, beta, p, n)
    out[[length(out) + 1]] <- sub_ap
  } else {
    grab("Primary MICE (m = 20)", "M2_LME_MICE (primary, random site)", r1)
    grab("Same-scanner / Siemens only", "Siemens scanners only")
    grab("PS overlap weighting + RCS", "Propensity-score overlap weighting + RCS age")
    grab("Nonlinear age (RCS df = 4)", "Nonlinear age (RCS df=4, random site)")
    grab("Rank-INT + robust SE", "Rank-INT outcome (random site)")
    grab("Outliers excluded (|z| < 3)", "No outliers (|z|<3)")
    grab("CU amyloid-negative only", "CU amyloid-negative")
    grab("Ages 60–80 years", "Age 60-80")
    grab("Female participants only", "Women")
    grab("Adjusted for scan time-of-day", "Adjusted for scan time-of-day")
    sub_ap <- s3e %>% filter(sample == "ADNI all", model == "M5+APOE", group == "Black", outcome %in% c("ALPS", "PVeD")) %>%
      mutate(spec = "M5 + APOE ε4 (genotyped)", cohort = "ADNI") %>% select(spec, cohort, outcome, beta, p, n)
    out[[length(out) + 1]] <- sub_ap
  }
  bind_rows(out)
}
hm_sens <- bind_rows(map_spec(r2, "HABS-HD"), map_spec(r2, "ADNI")) %>%
  mutate(
    col_lbl = paste0(cohort, "\n", recode(outcome, ALPS = "DTI-ALPS", PVeD = "PVeD")),
    col_lbl = factor(col_lbl, levels = c("HABS-HD\nDTI-ALPS", "ADNI\nDTI-ALPS", "HABS-HD\nPVeD", "ADNI\nPVeD")),
    spec = factor(spec, levels = rev(c(
      "Primary MICE (m = 20)", "Same-scanner / Siemens only", "PS overlap weighting + RCS",
      "Nonlinear age (RCS df = 4)", "Rank-INT + robust SE", "Outliers excluded (|z| < 3)",
      "CU amyloid-negative only", "Ages 60–80 years", "Female participants only",
      "Adjusted for scan time-of-day", "M5 + APOE ε4 (genotyped)"
    )))
  ) %>%
  complete(spec, col_lbl) %>%
  mutate(
    star = case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ ""),
    txt  = ifelse(is.na(beta), "— (ADNI only)", fmt_minus(sprintf("%+.2f%s", beta, star))),
    txt_col = ifelse(is.na(beta), "#64748B", ifelse(abs(beta) > 0.30, "white", "#0F172A")),
    txt_face = ifelse(is.na(beta), "plain", "bold")
  )

y_lbls_2b <- c(
  "M5 + APOE ε4 (genotyped)"       = expression("M5 + " * italic("APOE") * " ε4 (genotyped)"),
  "Adjusted for scan time-of-day"  = "Adjusted for scan time-of-day",
  "Female participants only"       = "Female participants only",
  "Ages 60–80 years"               = "Ages 60–80 years",
  "CU amyloid-negative only"       = "CU amyloid-negative only",
  "Outliers excluded (|z| < 3)"    = "Outliers excluded (|z| < 3)",
  "Rank-INT + robust SE"           = "Rank-INT + robust SE",
  "Nonlinear age (RCS df = 4)"     = "Nonlinear age (RCS df = 4)",
  "PS overlap weighting + RCS"     = "PS overlap weighting + RCS",
  "Same-scanner / Siemens only"    = "Same-scanner / Siemens only",
  "Primary MICE (m = 20)"          = "Primary MICE (m = 20)"
)

p2b <- ggplot(hm_sens, aes(x = col_lbl, y = spec, fill = beta)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = txt, color = txt_col, fontface = txt_face), size = 2.95) +
  scale_y_discrete(labels = y_lbls_2b) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F8FAFC", high = "#B91C1C", limits = c(-0.15, 0.50),
                       oob = squish, na.value = "#F1F5F9", name = "β (SD)") +
  labs(
    x = NULL, y = NULL,
    title = expression(bold("Sensitivity robustness matrix across 11 methodological, hardware, and ") * bolditalic("APOE") * bold(" ε4 specifications (Black vs White)")),
    subtitle = "Cell labels report adjusted β (SD); * P < .05, ** P < .01, *** P < .001 (ADNI ComBat DTI-ALPS: +0.37***; PVeD: +0.24*; see Supplementary Table 3)"
  ) +
  th_ad + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                panel.grid.major = element_blank(), legend.position = "right",
                legend.title = element_text(size = 8.8, face = "bold", color = "#0F172A"))

fig2 <- p2a / p2b + plot_layout(heights = c(1.05, 1.05)) + plot_annotation(tag_levels = "A")
save_fig(fig2, "Figure_2", 12.0, 9.8)

# ==============================================================================
# FIGURE 3: Dual biophysical mechanisms — Lollipop tensor profile + ADNI Ventricle Scatter + Attenuation Slopegraph
# ==============================================================================
# Panel A: Grouped Lollipop of Tensor Anatomy
s2c <- read.csv(file.path(r3, "V2_S2C_tensor_components_crossing.csv"), stringsAsFactors = FALSE)
ord_m <- c("z_ratio_proj", "z_ratio_assoc", "z_cross_proj", "z_Dzz_proj", "z_Dyy_proj", "z_Dxx_proj", "z_MD_proj")
lbl_m <- c(
  z_ratio_proj  = "Projection ratio (Dxx/Dyy)",
  z_ratio_assoc = "Association ratio (Dxx/Dzz)",
  z_cross_proj  = "Crossing ratio log(Dzz/Dyy)",
  z_Dzz_proj    = "Projection Dzz (z-axis)",
  z_Dyy_proj    = "Projection Dyy (y-axis)",
  z_Dxx_proj    = "Projection Dxx (x-axis)",
  z_MD_proj     = "Projection isotropic MD"
)
df3a <- s2c %>%
  filter(sample %in% c("HABS-HD Vida1", "ADNI all"), group == "Black", metric %in% ord_m) %>%
  mutate(
    mlab  = factor(lbl_m[metric], levels = rev(lbl_m[ord_m])),
    coh   = recode(sample, "HABS-HD Vida1" = "HABS-HD Vida (n = 2218)", "ADNI all" = "ADNI LME (n = 1178)"),
    y_num = as.numeric(mlab) + ifelse(coh == "ADNI LME (n = 1178)", -0.17, 0.17)
  )

p3a <- ggplot(df3a, aes(x = beta, y = y_num, color = coh)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_segment(aes(x = 0, xend = beta, y = y_num, yend = y_num), linewidth = 1.25, alpha = 0.82) +
  geom_errorbar(aes(xmin = lo, xmax = hi, y = y_num), width = 0, orientation = "y", linewidth = 0.55, alpha = 0.70) +
  geom_point(size = 2.8) +
  scale_y_continuous(breaks = seq_along(levels(df3a$mlab)), labels = levels(df3a$mlab)) +
  scale_color_manual(values = c("HABS-HD Vida (n = 2218)" = COL_N, "ADNI LME (n = 1178)" = COL_T)) +
  labs(
    x = "Black vs White difference (SD, 95% CI)", y = NULL,
    title = "Tensor source: crossing-fiber dominance in projection ROI",
    subtitle = "Lower Dyy and higher Dzz elevate log(Dzz/Dyy); MD & association ratio stay null"
  ) +
  th_ad

# Panel B: NEW! ADNI FreeSurfer 7 Lateral Ventricular Volume Coupling Scatter (R^2 = 49.4% PVeD vs 18.8% DTI-ALPS!)
vc_df <- A %>%
  filter(eth3 %in% c("White", "Black"), !is.na(z_lat_vent)) %>%
  select(eth3, z_lat_vent, `PVeD (partial R² = 49.4%)` = z_PVeD, `DTI-ALPS (partial R² = 18.8%)` = z_ALPS) %>%
  pivot_longer(-c(eth3, z_lat_vent), names_to = "metric", values_to = "y") %>%
  filter(!is.na(y), y > -3.8, y < 3.8, z_lat_vent > -3.2, z_lat_vent < 3.2) %>%
  mutate(
    metric = factor(metric, levels = c("PVeD (partial R² = 49.4%)", "DTI-ALPS (partial R² = 18.8%)")),
    eth3 = factor(eth3, levels = c("White", "Black"))
  )

ann_vc <- data.frame(
  metric = factor(c("PVeD (partial R² = 49.4%)", "DTI-ALPS (partial R² = 18.8%)"),
                  levels = c("PVeD (partial R² = 49.4%)", "DTI-ALPS (partial R² = 18.8%)")),
  x = c(0.1, 0.1), y = c(3.25, 3.25),
  lbl = c("β = −0.754 SD\nP = 1.1 × 10⁻¹⁵⁶", "β = −0.415 SD\nP = 2.0 × 10⁻⁴⁹")
)

p3b <- ggplot(vc_df, aes(x = z_lat_vent, y = y, color = eth3)) +
  geom_point(alpha = 0.28, size = 1.1) +
  geom_smooth(aes(group = 1), method = "lm", color = COL_N, fill = "#94A3B8", alpha = 0.25, linewidth = 0.95) +
  geom_text(data = ann_vc, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
            hjust = 0, size = 2.8, fontface = "bold", color = "#0F172A", lineheight = 1.05) +
  facet_wrap(~ metric) +
  scale_color_manual(values = c(White = COL_W, Black = COL_B)) +
  coord_cartesian(ylim = c(-3.5, 3.7)) +
  labs(
    x = "ADNI FreeSurfer 7 lateral ventricular volume, log(vol/ICV) (SD)",
    y = "Diffusion index (SD)",
    title = "Ventricular morphology governs PVeD 2.6× more than DTI-ALPS",
    subtitle = "Smaller Black ADNI ventricles (−0.164 SD, P = .040) explain PVeD attenuation"
  ) +
  th_ad

# Panel C: Before -> After Biophysical Attenuation Slopegraph / Dumbbell!
t3a <- read.csv(file.path(f3, "Table3a.csv"), stringsAsFactors = FALSE)
parse_b <- function(s) as.numeric(sub(" .*", "", s))
att_rows <- tribble(
  ~Scenario,                                   ~Before, ~After, ~After_P,   ~Mechanism,
  "ADNI: DTI-ALPS\n(+ crossing ratio + MD)",    0.36,   -0.02,  "P = .74",  "Crossing ratio log(Dzz/Dyy)",
  "HABS-HD Vida: DTI-ALPS\n(+ crossing ratio)", 0.29,    0.12,  "−59%",     "Crossing ratio log(Dzz/Dyy)",
  "HABS-HD Vida: DTI-ALPS\n(+ SCR/PCR/SLF)",    0.29,    0.11,  "−64%",     "Periventricular tract tensor",
  "ADNI: PVeD\n(+ FreeSurfer LatVent + WMH)",   0.16,   -0.05,  "P = .56",  "Lateral ventricular volume",
  "HABS-HD Vida: PVeD\n(+ SCR/PCR/SLF)",        0.32,   -0.02,  "P = .55",  "Periventricular tract tensor",
  "HABS-HD Vida: PVeD\n(+ crossing ratio)",     0.32,    0.28,  "Unchanged","Crossing ratio log(Dzz/Dyy)"
) %>%
  mutate(Scenario = factor(Scenario, levels = rev(Scenario)))

p3c <- ggplot(att_rows, aes(y = Scenario)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.55) +
  geom_segment(aes(x = Before, xend = After, yend = Scenario, color = Mechanism),
               linewidth = 1.3, arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(aes(x = Before), size = 3.2, color = COL_N, fill = "white", shape = 21, stroke = 1.1) +
  geom_point(aes(x = After, color = Mechanism), size = 3.2) +
  geom_text(aes(x = Before + 0.025, label = fmt_minus(sprintf("%+.2f", Before))), hjust = 0, size = 2.75, color = COL_N, fontface = "bold") +
  geom_text(aes(x = After - 0.025, label = fmt_minus(sprintf("%+.2f (%s)", After, After_P))), hjust = 1, size = 2.75, color = "#334155") +
  scale_color_manual(values = c(
    "Crossing ratio log(Dzz/Dyy)" = "#D97706",
    "Lateral ventricular volume"  = "#BE185D",
    "Periventricular tract tensor" = COL_W
  )) +
  coord_cartesian(xlim = c(-0.24, 0.46)) +
  labs(
    x = "Black vs White difference (SD): Open circle = Main model → Filled circle = Biophysical control",
    y = NULL,
    title = "Direct biophysical attenuation: dissociable anatomical drivers for DTI-ALPS versus PVeD",
    subtitle = "Crossing ratio attenuates ADNI DTI-ALPS to null (leaving PVeD intact); ventricles account for ADNI PVeD; SCR/PCR/SLF accounts for HABS-HD PVeD"
  ) +
  th_ad

fig3 <- ((p3a | p3b) + plot_layout(widths = c(1.0, 1.12))) / p3c + plot_layout(heights = c(1.05, 0.92)) + plot_annotation(tag_levels = "A")
save_fig(fig3, "Figure_3", 12.8, 9.2)

# ==============================================================================
# FIGURE 4: 3D Glass Brain + 16-Tract Heatmap + sNMF Ancestry Admixture + Strict Repeat-DTI Trajectories
# ==============================================================================
# Panel A: High-res 3D Glass Brain PNG (re-rendered US English, q < .05, n = 2218)
img4a <- readPNG(file.path(out_dir, "Fig4A_3panel_ad.png"))
p4a <- ggplot() +
  annotation_custom(rasterGrob(img4a, interpolate = TRUE), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  labs(caption = "Colored tracts: BH-FDR q < .05 (MICE-adjusted for age, sex, education, ICV, scan year, ADI, and income on same-scanner Siemens Vida); translucent gray: q ≥ .05.") +
  theme_void() +
  theme(plot.caption = element_text(size = 8.0, color = "#475569", hjust = 0.5, margin = margin(t = 2, b = 2)),
        plot.margin = margin(2, 4, 2, 4))

# Panel B: 16-Tract Quantitative Heatmap (Black vs White AND Hispanic vs White!)
t16 <- read.csv(file.path(f3, "TableS4_Tracts16.csv"), stringsAsFactors = FALSE, check.names = FALSE) %>%
  filter(grepl("Vida1", Sample)) %>%
  mutate(
    beta = as.numeric(sub(" .*", "", `β (95% CI), SD`)),
    q    = as.numeric(`q (BH-FDR)`),
    Tract = factor(Tract, levels = rev(c("CST","ALIC","PLIC","PTR","ACR","SCR","PCR","SLF","SFOF","IFOF","UF","CG-cing","CG-hipp","GCC","BCC","SCC"))),
    Class = factor(Class, levels = c("Projection", "Association", "Limbic", "Commissural")),
    Metric = factor(Metric, levels = c("FA", "MD", "RD", "AD")),
    Contrast = factor(Contrast, levels = c("Black vs White", "Hispanic vs White")),
    lab = fmt_minus(paste0(sprintf("%+.2f", beta), ifelse(q < 0.05, "*", ""))),
    tcol = ifelse(abs(beta) > 0.30, "white", "#0F172A")
  )
roi_tr <- c("SCR", "PCR", "SLF")
p4b <- ggplot(t16, aes(x = Metric, y = Tract, fill = beta)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = lab, color = tcol), size = 2.35, fontface = "bold") +
  scale_color_identity() +
  facet_grid(Class ~ Contrast, scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F8FAFC", high = "#B91C1C", limits = c(-0.5, 0.5), oob = squish, name = "β (SD)") +
  scale_y_discrete(labels = function(x) ifelse(x %in% roi_tr, paste0(x, " ◆"), x)) +
  labs(
    x = NULL, y = NULL,
    title = "16 bilateral JHU-ICBM tracts (Black & Hispanic vs White)",
    subtitle = "◆ Periventricular ALPS/PVeD tracts (SCR, PCR, SLF); * BH-FDR q < .05"
  ) +
  th_ad + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                panel.grid.major = element_blank(), strip.text.y = element_text(angle = 0, size = 7.8),
                legend.position = "bottom", legend.key.width = unit(1.1, "cm"), legend.key.height = unit(0.28, "cm"))

# Panel C: Global Genetic Ancestry Admixture Scatter (sNMF K = 3, n = 3,311) + Within-Black Dissociation Annotation!
anc <- read.csv(file.path(anc_dir, "habs_ancestry.csv"), stringsAsFactors = FALSE) %>%
  inner_join(H %>% select(ID, eth3), by = c("MED_ID" = "ID")) %>%
  mutate(eth3 = factor(eth3, levels = c("White", "Black", "Hispanic")))

p4c <- ggplot(anc, aes(x = AFR, y = NAT, color = eth3)) +
  geom_point(alpha = 0.45, size = 1.1) +
  scale_color_manual(values = c(White = COL_W, Black = COL_B, Hispanic = COL_H)) +
  annotate("label", x = 0.45, y = 0.77, hjust = 0, vjust = 0.5, size = 2.55,
           fill = "#F8FAFC", color = "#0F172A", linewidth = 0.35, lineheight = 1.12,
           label = "Pooled group–ancestry R² = .954\nWithin-Black Vida (n = 808, per +10% AFR):\n• Projection FA: −0.13 SD (P = .00019)\n• Projection RD: +0.12 SD (P = .018)\n• Crossing ratio: −0.02 SD (P = .56)\n• DTI-ALPS: +0.004 SD (P = .88)") +
  coord_cartesian(xlim = c(0, 1.02), ylim = c(0, 1.02)) +
  labs(
    x = "African ancestry proportion (AFR)", y = "Indigenous American ancestry (NAT)",
    title = "Genetic ancestry (sNMF K = 3, n = 3311) & dissociation",
    subtitle = "Isotropic within-Black FA/RD variation cancels in Dxx/Dyy (DTI-ALPS null)"
  ) +
  th_ad

# Panel D: Strict Vida1 Protocol 1 Repeat-DTI Longitudinal Trajectories (655 adults, 1,312 scans)
ldti <- read.csv(file.path(r3, "V2_S2B_repeat_dti_trajectories.csv"), stringsAsFactors = FALSE)
fa_b <- ldti %>% filter(grepl("Strict", sample), metric == "z_proj_FA_l", group == "Black")
fa_h <- ldti %>% filter(grepl("Strict", sample), metric == "z_proj_FA_l", group == "Hispanic")
w_slp <- fa_b$white_annual_slope[1]
t_grid <- seq(0, 3, by = 0.5)
traj_df <- bind_rows(
  data.frame(t = t_grid, eth3 = "White",    y = 0.20 + w_slp * t_grid),
  data.frame(t = t_grid, eth3 = "Black",    y = (0.20 + fa_b$baseline_diff_SD[1]) + (w_slp + fa_b$slope_diff_SD_per_yr[1]) * t_grid),
  data.frame(t = t_grid, eth3 = "Hispanic", y = (0.20 + fa_h$baseline_diff_SD[1]) + (w_slp + fa_h$slope_diff_SD_per_yr[1]) * t_grid)
) %>%
  mutate(eth3 = factor(eth3, levels = c("Hispanic", "White", "Black")))

p4d <- ggplot(traj_df, aes(x = t, y = y, color = eth3)) +
  geom_line(linewidth = 1.25) +
  geom_point(size = 1.8) +
  scale_color_manual(values = c("Hispanic" = COL_H, "White" = COL_W, "Black" = COL_B)) +
  annotate("text", x = 0.08, y = -0.47, hjust = 0, size = 2.65, fontface = "bold", color = "#0F172A", lineheight = 1.15,
           label = "Baseline Black vs White: −0.44 SD (P = .00013)\nAnnual slope diff: −0.011 SD/yr (P = .58; TOST P = .028)") +
  coord_cartesian(ylim = c(-0.56, 0.56)) +
  labs(
    x = "Within-person follow-up on fixed Vida1 / Protocol 1 (years)",
    y = "Adjusted corona radiata FA (SD)",
    title = "Longitudinal repeat DTI (655 adults, 1312 scans)",
    subtitle = "Time-invariant baseline offset with parallel aging slopes (zero protocol switch)"
  ) +
  th_ad

fig4 <- p4a / (p4b | (p4c / p4d)) +
  plot_layout(heights = c(0.82, 1.38)) +
  plot_annotation(tag_levels = "A")
save_fig(fig4, "Figure_4", 13.0, 11.4)

# ==============================================================================
# FIGURE 5: ADNI 68-Parcel Cortical PET Maps + Two-Cohort Kaplan-Meier Survival (420 events) + Plasma/Prognosis Validity
# ==============================================================================
# Panel A: ADNI 68-parcel Desikan-Killiany Cortical Amyloid & Tau PET Surface Maps (elevated from Supplement!)
e11 <- read.csv(file.path(enr_dir, "E11_adni_dk_regional.csv"), stringsAsFactors = FALSE) %>%
  filter(group %in% c("White", "Black")) %>%
  mutate(
    marker = recode(marker, ALPS = "DTI-ALPS"),
    group = factor(group, levels = c("White", "Black")),
    panel = paste0(marker, " ~\n", pet)
  )

p5a <- ggplot() +
  geom_brain(data = e11 %>% group_by(panel, group), atlas = dk(), aes(fill = b),
             color = "grey40", linewidth = 0.08, view = c("lateral", "medial"),
             position = position_brain(. ~ hemi + view)) +
  facet_grid(panel ~ group, switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F8FAFC", high = "#B91C1C",
                       limits = c(-0.4, 0.4), oob = squish, na.value = "grey90", name = "β per SD SUVR") +
  theme_void(base_size = 9.5) +
  theme(
    strip.text = element_text(face = "bold", size = 9, color = "#0F172A"),
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 8.5, hjust = 1, color = "#0F172A"),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 10.5, color = "#0F172A", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 8.4, color = "#475569", margin = margin(b = 5)),
    plot.tag = element_text(face = "bold", size = 13, color = "#0F172A"),
    plot.margin = margin(6, 8, 6, 8)
  ) +
  labs(
    tag = "A",
    title = "Conserved cortical amyloid and tau PET associations across White and Black adults (ADNI, 68 Desikan–Killiany parcels)",
    subtitle = sprintf("Zero of 34 bilateral cortical group × SUVR interactions survive BH-FDR (minimum q = %s; Black n = 110)", sub("^0", "", sprintf("%.2f", min(e11$q_int, na.rm = TRUE))))
  )

# Panel B: Two-Cohort Kaplan-Meier Cumulative Survival Curves by Tertiles (Alzheimers Dement clinical KM style)
km_times <- c(0, 2, 4, 6, 8)
YU_COLS <- c("High" = "#D95F43", "Medium" = "#C6922B", "Low" = "#1D78B4")

make_step_ribbon <- function(df) {
  df %>%
    arrange(time) %>%
    group_by(cohort, tertile) %>%
    reframe({
      n <- n()
      if (n <= 1) {
        tibble(time = time, lo = lo, hi = hi)
      } else {
        tibble(
          time = c(time[1], rep(time[-1], each = 2)),
          lo   = c(rep(lo[-n], each = 2), lo[n]),
          hi   = c(rep(hi[-n], each = 2), hi[n])
        )
      }
    })
}

build_yu_km_panel <- function(df, coh_title, hr_line1, hr_expr2, max_t = 8.0, require_vendor = FALSE, show_y = TRUE, panel_tag = NULL) {
  d <- df %>%
    filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(norm_GroupCU_ALPS))
  if (require_vendor) d <- d %>% filter(!is.na(vendor))
  qs <- quantile(d$norm_GroupCU_ALPS, probs = c(1/3, 2/3), na.rm = TRUE)
  d <- d %>%
    mutate(
      tertile = factor(case_when(
        norm_GroupCU_ALPS >= qs[2] ~ "High",
        norm_GroupCU_ALPS >= qs[1] ~ "Medium",
        TRUE ~ "Low"
      ), levels = c("High", "Medium", "Low"))
    )
  sf <- survfit(Surv(time, event) ~ tertile, data = d)
  sm <- summary(sf, censored = TRUE)
  raw_df <- data.frame(
    cohort   = coh_title,
    time     = sm$time,
    surv     = sm$surv,
    lo       = sm$lower,
    hi       = sm$upper,
    n_censor = sm$n.censor,
    tertile  = factor(sub("^tertile=", "", as.character(sm$strata)), levels = c("High", "Medium", "Low")),
    stringsAsFactors = FALSE
  ) %>% filter(time <= max_t)

  lvls <- factor(c("High", "Medium", "Low"), levels = c("High", "Medium", "Low"))
  t0_df <- data.frame(cohort = coh_title, time = 0, surv = 1, lo = 1, hi = 1, n_censor = 0, tertile = lvls, stringsAsFactors = FALSE)
  tend_df <- raw_df %>%
    group_by(cohort, tertile) %>%
    slice_tail(n = 1) %>%
    mutate(time = max_t, n_censor = 0) %>%
    ungroup()
  curve_df <- bind_rows(t0_df, raw_df, tend_df) %>% arrange(tertile, time)
  ribbon_df <- make_step_ribbon(curve_df)
  censor_df <- raw_df %>% filter(n_censor > 0)

  sm_r <- summary(sf, times = km_times, extend = TRUE)
  risk_df <- data.frame(
    time    = sm_r$time,
    n_risk  = sm_r$n.risk,
    tertile = factor(sub("^tertile=", "", as.character(sm_r$strata)), levels = c("Low", "Medium", "High")),
    stringsAsFactors = FALSE
  ) %>%
    group_by(tertile) %>%
    mutate(
      n0  = n_risk[time == 0][1],
      pct = round(100 * n_risk / n0),
      lbl = sprintf("%d (%d)", n_risk, pct)
    ) %>%
    ungroup()

  leg_df <- data.frame(
    tertile = factor(c("High", "Medium", "Low"), levels = c("High", "Medium", "Low")),
    y       = c(0.310, 0.258, 0.206)
  )

  p_surv <- ggplot() +
    geom_ribbon(data = ribbon_df, aes(x = time, ymin = lo, ymax = hi, fill = tertile), alpha = 0.22, color = NA) +
    geom_step(data = curve_df, aes(x = time, y = surv, color = tertile), linewidth = 0.85) +
    geom_point(data = censor_df, aes(x = time, y = surv, color = tertile), shape = 3, size = 1.20, stroke = 0.45) +
    annotate("text", x = -0.65, y = 0.366, label = "Baseline Group-CU DTI-ALPS tertiles",
             hjust = 0, size = 2.45, fontface = "bold", color = "#0F172A") +
    geom_segment(data = leg_df, aes(x = -0.62, xend = 0.18, y = y, yend = y, color = tertile), linewidth = 0.90) +
    geom_point(data = leg_df, aes(x = -0.22, y = y, color = tertile), shape = 3, size = 1.45, stroke = 0.55) +
    geom_text(data = leg_df, aes(x = 0.38, y = y, label = as.character(tertile)), hjust = 0, size = 2.45, color = "#0F172A") +
    annotate("text", x = -0.65, y = 0.120, label = hr_line1, hjust = 0, size = 2.45, fontface = "bold", color = "#0F172A") +
    annotate("text", x = -0.65, y = 0.056, label = hr_expr2, hjust = 0, size = 2.38, parse = TRUE, color = "#0F172A") +
    scale_x_continuous(breaks = km_times, limits = c(-1.25, 8.95), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00),
                       labels = c("0.00", "0.25", "0.50", "0.75", "1.00"),
                       limits = c(0.00, 1.03), expand = c(0.01, 0)) +
    scale_color_manual(values = YU_COLS) +
    scale_fill_manual(values  = YU_COLS) +
    labs(
      tag   = panel_tag,
      title = coh_title,
      x     = "Follow-up time (years)",
      y     = if (show_y) "Cumulative survival" else NULL
    ) +
    theme_classic(base_size = 9.5) +
    theme(
      legend.position = "none",
      plot.title      = element_text(face = "bold", size = 9.5, color = "#0F172A", hjust = 0.5, margin = margin(t = 0, b = 4)),
      plot.tag        = element_text(face = "bold", size = 13, color = "#0F172A"),
      axis.title.x    = element_text(size = 8.4, color = "#0F172A", margin = margin(t = 2, b = 1)),
      axis.title.y    = element_text(size = 9.2, color = "#0F172A"),
      axis.text       = element_text(size = 8.0, color = "#0F172A"),
      axis.line       = element_line(color = "#0F172A", linewidth = 0.50),
      axis.ticks      = element_line(color = "#0F172A", linewidth = 0.45),
      plot.margin     = margin(2, 8, 2, if (show_y) 6 else 4)
    )

  p_risk <- ggplot(risk_df, aes(x = time, y = tertile, label = lbl)) +
    geom_text(size = 2.15, color = "#0F172A") +
    scale_x_continuous(breaks = km_times, limits = c(-1.25, 8.95), expand = c(0, 0)) +
    scale_y_discrete(limits = c("Low", "Medium", "High")) +
    labs(title = "Number at risk (%)", x = "Follow-up time (years)", y = NULL) +
    theme_classic(base_size = 9.5) +
    theme(
      plot.title   = element_text(size = 8.6, face = "plain", color = "#0F172A", hjust = 0, margin = margin(t = 2, b = 3)),
      axis.title.x = element_text(size = 8.4, color = "#0F172A", margin = margin(t = 2)),
      axis.text.x  = element_text(size = 8.0, color = "#0F172A"),
      axis.text.y  = element_text(size = 8.0, face = "plain", color = c("#1D78B4", "#C6922B", "#D95F43"), margin = margin(r = 3)),
      axis.line    = element_line(color = "#0F172A", linewidth = 0.50),
      axis.ticks   = element_line(color = "#0F172A", linewidth = 0.45),
      plot.margin  = margin(1, 8, 4, if (show_y) 6 else 4)
    )

  p_surv / p_risk + plot_layout(heights = c(1.0, 0.34))
}

p5b_habs <- build_yu_km_panel(
  Hc,
  coh_title      = "HABS-HD (n = 2021; 289 events)",
  hr_line1       = "HR (95% CI) = 1.26 (1.12–1.40)",
  hr_expr2       = "italic('P')*' = 6.5 \u00d7 10'^{-5}*' (+'*italic('APOE')*': HR 1.25)'",
  max_t          = 8.0,
  require_vendor = FALSE,
  show_y         = TRUE,
  panel_tag      = NULL
)

p5b_adni <- build_yu_km_panel(
  Ac,
  coh_title      = "ADNI (n = 787; 131 events)",
  hr_line1       = "HR (95% CI) = 1.27 (1.06–1.51)",
  hr_expr2       = "italic('P')*' = .0082 (+'*italic('APOE')*': HR 1.26)'",
  max_t          = 8.0,
  require_vendor = TRUE,
  show_y         = FALSE,
  panel_tag      = NULL
)

p5b_hdr <- ggplot() +
  theme_void() +
  labs(
    tag      = "B",
    title    = "Incident CU→MCI / MCI→dementia survival (420 events)",
    subtitle = "Multivariable continuous Cox per −1 SD Group-CU DTI-ALPS: pooled HR = 1.26 (1.15–1.38), P = 1.7 × 10⁻⁶, Phet = .94"
  ) +
  theme(
    plot.tag      = element_text(face = "bold", size = 13, color = "#0F172A"),
    plot.title    = element_text(face = "bold", size = 10.5, color = "#0F172A", margin = margin(t = 2, b = 2)),
    plot.subtitle = element_text(size = 8.4, color = "#475569", margin = margin(b = 0)),
    plot.margin   = margin(4, 6, -6, 6)
  )

p5b_block <- p5b_hdr / (p5b_habs | p5b_adni) + plot_layout(heights = c(0.005, 1.0))

# Panel C: Paired Biological & Prognostic Validity Comparison (Standard vs Group-CU across Cox & Plasma)
s2d <- read.csv(file.path(r3, "V2_S2D_longitudinal_prognosis.csv"), stringsAsFactors = FALSE) %>%
  filter(cohort == "Combined Meta-Analysis",
         endpoint %in% c("Incident clinical progression (Cox HR per -1 SD)",
                         "Longitudinal memory slope (dmem)",
                         "Plasma p-tau217 (log z)", "Plasma NfL (log z)", "Plasma GFAP (log z)")) %>%
  mutate(
    eff = ifelse(type == "cox", beta, ifelse(grepl("dmem", endpoint), beta, -beta)),
    elo = ifelse(type == "cox", lo, ifelse(grepl("dmem", endpoint), lo, -hi)),
    ehi = ifelse(type == "cox", hi, ifelse(grepl("dmem", endpoint), hi, -lo)),
    metric = ifelse(grepl("ALPS", index), "DTI-ALPS", "PVeD"),
    strat  = ifelse(grepl("GroupCU", index), "Group-CU calibrated", "Standard (uncalibrated)"),
    ep_lbl = recode(endpoint,
      "Incident clinical progression (Cox HR per -1 SD)" = "Incident progression\n(log HR, 420 events)",
      "Longitudinal memory slope (dmem)" = "Memory decline\n(−dmem, n = 2741)",
      "Plasma p-tau217 (log z)" = "Plasma p-tau217\n(n = 3227)",
      "Plasma NfL (log z)"      = "Plasma NfL\n(n = 3465)",
      "Plasma GFAP (log z)"     = "Plasma GFAP\n(n = 2840)"
    ),
    ep_lbl = factor(ep_lbl, levels = rev(c(
      "Incident progression\n(log HR, 420 events)",
      "Memory decline\n(−dmem, n = 2741)",
      "Plasma p-tau217\n(n = 3227)",
      "Plasma NfL\n(n = 3465)",
      "Plasma GFAP\n(n = 2840)"
    )))
  )

p5c <- ggplot(s2d, aes(x = eff, y = ep_lbl, color = strat)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbar(aes(xmin = elo, xmax = ehi), width = 0, orientation = "y",
                position = position_dodge(width = 0.48), linewidth = 0.75) +
  geom_point(position = position_dodge(width = 0.48), size = 2.4) +
  facet_wrap(~ metric) +
  scale_color_manual(values = c("Standard (uncalibrated)" = COL_N, "Group-CU calibrated" = COL_T)) +
  labs(
    tag = "C",
    x = "Adverse effect per 1-SD lower index (log HR or SD, 95% CI)", y = NULL,
    title = "Group-CU calibration preserves clinical & plasma validity",
    subtitle = "Inverse-variance meta-analyses across HABS-HD + ADNI"
  ) +
  th_ad

fig5 <- wrap_elements(full = p5a) / ((p5b_block | p5c) + plot_layout(widths = c(1.32, 0.90))) + plot_layout(heights = c(0.90, 1.24))
save_fig(fig5, "Figure_5", 13.6, 10.6)

# ==============================================================================
# FIGURE 6: Stratification bias (10th-percentile bars) + Risk-Diff & Case-Mix + Dual 5%–25% Sensitivity Curves
# ==============================================================================
# Panel A: 10th-percentile Impaired Flagging Bars (with exact Fisher P brackets!)
s2e <- read.csv(file.path(r3, "V2_S2E_norming_10pct_comparison.csv"), stringsAsFactors = FALSE) %>%
  filter(cohort == "Combined IPD", impaired == 1, strategy %in% c("White_CU", "Group_CU")) %>%
  mutate(
    marker = recode(marker, ALPS = "DTI-ALPS"),
    strategy = factor(recode(strategy, White_CU = "White-CU norm", Group_CU = "Group-CU norm"),
                      levels = c("White-CU norm", "Group-CU norm")),
    group = factor(group, levels = c("White", "Black", "Hispanic"))
  )

brk6a <- data.frame(
  marker = c("DTI-ALPS", "DTI-ALPS", "PVeD", "PVeD"),
  x1 = c(0.73, 1.73, 0.73, 1.73),
  x2 = c(1.00, 2.00, 1.00, 2.00),
  y  = c(20.6, 18.8, 21.0, 21.5),
  lbl = c("P = .0002", "P = .13", "P < .0001", "P = .0092")
)

p6a <- ggplot(s2e, aes(x = strategy, y = pct_flagged, fill = group)) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.76), width = 0.68) +
  geom_errorbar(aes(ymin = lo_pct, ymax = hi_pct), position = position_dodge(width = 0.76), width = 0.18, linewidth = 0.55) +
  geom_segment(data = brk6a, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.45, color = "#0F172A") +
  geom_segment(data = brk6a, aes(x = x1, xend = x1, y = y - 0.6, yend = y), inherit.aes = FALSE, linewidth = 0.45, color = "#0F172A") +
  geom_segment(data = brk6a, aes(x = x2, xend = x2, y = y - 0.6, yend = y), inherit.aes = FALSE, linewidth = 0.45, color = "#0F172A") +
  geom_text(data = brk6a, aes(x = (x1 + x2)/2, y = y + 0.9, label = lbl), inherit.aes = FALSE, size = 2.75, fontface = "bold", color = "#0F172A") +
  facet_wrap(~ marker) +
  scale_fill_manual(values = c(White = COL_W, Black = COL_B, Hispanic = COL_H)) +
  coord_cartesian(ylim = c(0, 25.0)) +
  labs(
    x = NULL, y = "Impaired adults flagged (%, 95% CI)",
    title = "Impaired case detection at 10th-percentile cutoff (n = 1130)",
    subtitle = "Brackets show Black vs White two-sided Fisher exact P values"
  ) +
  th_ad

# Panel B: Risk-Difference Mitigation + Impaired Case-Mix Explanation (Age & Amyloid Positivity!)
rd_df <- read.csv(file.path(r3, "V2_S3D_flag_risk_diff.csv"), stringsAsFactors = FALSE) %>%
  filter(grepl("Combined", Sample)) %>%
  mutate(
    strat = factor(recode(Strategy, "White-CU norm" = "White-CU", "Group-CU norm" = "Group-CU"),
                   levels = c("White-CU", "Group-CU"))
  )

p6b1 <- ggplot(rd_df, aes(x = Index, y = RD_pct, fill = strat)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.68), width = 0.58) +
  geom_errorbar(aes(ymin = CI95_lo_pct, ymax = CI95_hi_pct), position = position_dodge(width = 0.68), width = 0.16, linewidth = 0.55) +
  geom_text(aes(y = CI95_lo_pct - 2.2, label = fmt_minus(sprintf("%.1f pp", RD_pct))),
            position = position_dodge(width = 0.68), size = 2.75, fontface = "bold", color = "#0F172A") +
  scale_fill_manual(values = c("White-CU" = COL_B, "Group-CU" = COL_T)) +
  coord_cartesian(ylim = c(-19.5, 3.0)) +
  labs(
    x = NULL, y = "Black − White flagging\nrisk diff. (pp, 95% CI)",
    title = "Under-flagging reduction (Newcombe–Wilson)",
    subtitle = "DTI-ALPS gap closed (−8.1 → −3.3 pp); PVeD cut ~40%"
  ) +
  th_ad

# Impaired case-mix bar chart (exact combined Vida + ADNI impaired values verified earlier: White 73.8 yr & 58.1% Aβ+, Black 64.4 yr & 22.3% Aβ+)
cm_df <- tribble(
  ~Metric,                   ~Group,  ~Val, ~Lbl,
  "Amyloid PET positive (%)", "White", 58.1, "58.1%",
  "Amyloid PET positive (%)", "Black", 22.3, "22.3%",
  "Mean age (years)",         "White", 73.8, "73.8 yr",
  "Mean age (years)",         "Black", 64.4, "64.4 yr"
) %>% mutate(Group = factor(Group, levels = c("White", "Black")))

p6b2 <- ggplot(cm_df, aes(x = Group, y = Val, fill = Group)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = Lbl), vjust = -0.35, size = 2.75, fontface = "bold", color = "#0F172A") +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_fill_manual(values = c(White = COL_W, Black = COL_B)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(
    x = NULL, y = NULL,
    title = "Impaired subgroup case-mix context (Combined IPD)",
    subtitle = "Older age (+9.4 yr) & higher Aβ+ explain residual PVeD tail gap"
  ) +
  th_ad + theme(legend.position = "none")

# Panel C: Continuous 5%–25% Cutoff Sensitivity Curves for BOTH DTI-ALPS and PVeD!
s2f <- read.csv(file.path(r3, "V2_S2F_continuous_cutoffs_5to25.csv"), stringsAsFactors = FALSE) %>%
  filter(cohort == "Combined IPD", impaired == 1, group %in% c("White", "Black"),
         strategy %in% c("White_CU", "Group_CU")) %>%
  mutate(
    marker = recode(marker, ALPS = "DTI-ALPS"),
    strategy = factor(recode(strategy, White_CU = "White-CU norm", Group_CU = "Group-CU norm"),
                      levels = c("White-CU norm", "Group-CU norm")),
    group = factor(group, levels = c("White", "Black"))
  )

p6c <- ggplot(s2f, aes(x = cutoff_pct, y = pct_flagged, color = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.6) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.0) +
  facet_grid(marker ~ strategy) +
  scale_color_manual(values = c(White = COL_W, Black = COL_B)) +
  scale_x_continuous(breaks = seq(5, 25, 5)) +
  labs(
    x = "Nominal cognitively unimpaired (CU) reference percentile cutoff (%)",
    y = "Impaired adults flagged (%)",
    title = "Continuous threshold sensitivity across 5%–25% CU cutoffs (DTI-ALPS and PVeD)",
    subtitle = "White-CU false-negative gap persists across every threshold; Group-CU calibration closes DTI-ALPS gap and narrows PVeD gap"
  ) +
  th_ad

fig6 <- (p6a | (p6b1 / p6b2)) / p6c +
  plot_layout(heights = c(1.05, 1.0)) +
  plot_annotation(tag_levels = "A")
save_fig(fig6, "Figure_6", 12.4, 10.6)

# ==============================================================================
# SUPPORTING FIGURES S1–S3 (Streamlined & American English!)
# ==============================================================================
# Figure S1: 4-metric 3D glass brain (incl. MD; US English, q < .05, n = 2218) + Bootstrap tensor variance decomposition
img_s1a <- readPNG(file.path(out_dir, "FigS1A_4metrics_ad.png"))
ps1a <- ggplot() +
  annotation_custom(rasterGrob(img_s1a, interpolate = TRUE), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  labs(caption = "Each block shows coronal (upper left), left sagittal (upper right), and axial (bottom) glass-brain projections. Colored: BH-FDR q < .05; translucent gray: q ≥ .05.") +
  theme_void() + theme(plot.caption = element_text(size = 8.0, color = "#475569", hjust = 0.5, margin = margin(t = 2, b = 4)),
                       plot.margin = margin(2, 4, 2, 4))

t3b <- read.csv(file.path(f3, "Table3b.csv"), stringsAsFactors = FALSE, check.names = FALSE) %>%
  filter(grepl("Vida1", Sample)) %>%
  mutate(
    est = as.numeric(sub(" .*", "", `Estimate (95% bootstrap CI), SD`)),
    lo  = as.numeric(sub(".*\\(([^,]+),.*", "\\1", `Estimate (95% bootstrap CI), SD`)),
    hi  = as.numeric(sub(".*,\\s*([^\\)]+)\\).*", "\\1", `Estimate (95% bootstrap CI), SD`)),
    Component = factor(Component, levels = rev(unique(Component)))
  )
ps1b <- ggplot(t3b, aes(x = est, y = Component, color = Index)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", position = position_dodge(width = 0.45), linewidth = 0.75) +
  geom_point(position = position_dodge(width = 0.45), size = 2.4) +
  scale_color_manual(values = c("DTI-ALPS" = COL_W, "PVeD" = "#D97706")) +
  labs(x = "Black vs White component (SD, 1000-bootstrap 95% CI)", y = NULL,
       title = "Same-scanner tensor variance-sharing decomposition (HABS-HD Vida, n = 1576 / 1575)") +
  th_ad

fig_s1 <- ps1a / ps1b + plot_layout(heights = c(1.65, 0.85)) + plot_annotation(tag_levels = "A")
save_fig(fig_s1, "Figure_S1", 10.6, 12.2)

# Figure S2: Panel A = Within-Group Black & Hispanic Genetic Ancestry Gradients (cited in Section 3.4);
#            Panel B = HABS-HD Lobar Amyloid & Tau PET Associations (cited in Section 3.5)
s2a <- read.csv(file.path(r3, "V2_S2A_crossing_ancestry_mechanism.csv"), stringsAsFactors = FALSE) %>%
  filter((sample == "Vida1 genotyped" & stratum == "Within Black") | (sample == "All genotyped" & stratum == "Within Hispanic"),
         metric %in% c("z_ALPS", "z_PVeD", "z_cross_proj", "z_projFA", "z_projRD", "z_slfFA")) %>%
  mutate(
    series = case_when(
      stratum == "Within Black" ~ "Black: AFR (Vida, n = 808)",
      grepl("AFR", predictor)   ~ "Hispanic: AFR (n = 1328)",
      TRUE                      ~ "Hispanic: NAT (n = 1328)"
    ),
    mlab = recode(metric, z_ALPS = "DTI-ALPS", z_PVeD = "PVeD", z_cross_proj = "Crossing ratio log(Dzz/Dyy)",
                  z_projFA = "Projection FA", z_projRD = "Projection RD", z_slfFA = "SLF FA"),
    mlab = factor(mlab, levels = rev(c("DTI-ALPS", "PVeD", "Crossing ratio log(Dzz/Dyy)", "Projection FA", "Projection RD", "SLF FA")))
  )
ps2a <- ggplot(s2a, aes(x = beta, y = mlab, color = series)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", position = position_dodge(0.55), linewidth = 0.75) +
  geom_point(position = position_dodge(0.55), size = 2.3) +
  scale_color_manual(values = c("Black: AFR (Vida, n = 808)" = COL_B, "Hispanic: AFR (n = 1328)" = COL_P, "Hispanic: NAT (n = 1328)" = COL_H)) +
  labs(x = "Effect per +10 percentage points ancestry vs EUR (SD, 95% CI)", y = NULL,
       title = "Within-group genetic ancestry gradients across diffusion and crossing-fiber metrics (HABS-HD)") +
  th_ad

r10 <- read.csv(file.path(r3, "R10_pet_associations.csv"), stringsAsFactors = FALSE) %>%
  filter(group %in% c("White", "Black")) %>%
  mutate(
    marker = recode(marker, ALPS = "DTI-ALPS"),
    lo = b - 1.96 * se, hi = b + 1.96 * se,
    group = factor(group, levels = c("White", "Black")),
    predictor = factor(predictor, levels = rev(unique(predictor)))
  )
ps2b <- ggplot(r10, aes(x = b, y = predictor, color = group, shape = adjustment)) +
  geom_vline(xintercept = 0, color = "#94A3B8") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", position = position_dodge(0.7)) +
  geom_point(position = position_dodge(0.7), size = 1.8) +
  facet_wrap(~ marker) +
  scale_color_manual(values = c(White = COL_W, Black = COL_B)) +
  scale_shape_manual(values = c(16, 1)) +
  labs(x = "Index (SD) per SD regional SUVR (95% CI)", y = NULL,
       title = "HABS-HD lobar amyloid ([18F]florbetaben) and tau ([18F]PI-2620) PET associations",
       subtitle = "Open circles additionally adjust for projection-fiber FA and RD; median/eroded tau minimize off-target signal") +
  th_ad

fig_s2 <- ps2a / ps2b + plot_layout(heights = c(0.90, 1.25)) + plot_annotation(tag_levels = "A")
save_fig(fig_s2, "Figure_S2", 10.0, 9.8)

# Figure S3: Cross-sectional cognitive slope invariance (24 interaction tests)
r3_si <- read.csv(file.path(r3, "V2_R3_slope_invariance.csv"), stringsAsFactors = FALSE) %>%
  filter(outcome %in% c("zmem", "zexf"), predictor %in% c("z_ALPS", "z_PVeD"),
         sample %in% c("Vida1 only (primary)", "ADNI all")) %>%
  mutate(
    lo = slope - 1.96 * se,
    hi = slope + 1.96 * se,
    idx_lbl = recode(predictor, z_ALPS = "DTI-ALPS", z_PVeD = "PVeD"),
    out_lbl = recode(outcome, zmem = "Memory", zexf = "Processing speed"),
    pair    = factor(paste0(idx_lbl, " → ", out_lbl),
                     levels = c("DTI-ALPS → Memory", "DTI-ALPS → Processing speed",
                                "PVeD → Memory", "PVeD → Processing speed")),
    group   = factor(group, levels = c("Hispanic", "Black", "White")),
    sample  = factor(recode(sample, "Vida1 only (primary)" = "HABS-HD (Vida same-scanner)", "ADNI all" = "ADNI"),
                     levels = c("ADNI", "HABS-HD (Vida same-scanner)"))
  )
ann_s3 <- r3_si %>% group_by(sample, pair) %>%
  summarize(lbl = sprintf("P-int = %s; q = %s",
                          sub("^0", "", sprintf("%.2f", first(p_interaction))),
                          sub("^0", "", sprintf("%.2f", first(q_BH_24)))), .groups = "drop")

fig_s3 <- ggplot(r3_si, aes(x = slope, y = group, color = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.85) +
  geom_point(size = 2.5) +
  geom_label(data = ann_s3, aes(x = 0.08, y = 3.42, label = lbl), inherit.aes = FALSE,
             size = 2.65, color = "#334155", fill = "white", linewidth = 0, label.padding = unit(0.14, "lines")) +
  facet_grid(sample ~ pair) +
  scale_color_manual(values = c(White = COL_W, Black = COL_B, Hispanic = COL_H)) +
  coord_cartesian(ylim = c(0.6, 3.68)) +
  labs(
    x = "Cognitive score per 1-SD higher index (SD, 95% CI)", y = NULL,
    title = "Index–cognition slope invariance across ADNI and same-scanner HABS-HD Siemens Vida",
    subtitle = "Across all 24 non-DTI clinical, cognitive, structural, and amyloid tests, zero group interactions survive BH-FDR (minimum q = .42)"
  ) +
  th_ad + theme(legend.position = "none")
save_fig(fig_s3, "Figure_S3", 11.2, 5.8)

cat("ALL 9 REDESIGNED A&D FIGURES GENERATED SUCCESSFULLY!\n")
