#!/usr/bin/env Rscript
# ==============================================================================
# 13_auc_ventricle_tost_riskdiff.R
# Step 2 statistical robustness add-ons:
#   (A) Diagnostic discrimination AUC (impaired vs CU) + 1000-bootstrap 95% CI
#   (B) Ventricular & CSF fraction ethnoracial differences (ADNI LME & HABS-HD)
#   (C) Equivalence testing (TOST) for longitudinal repeat-DTI slopes (±0.05 SD/yr)
#       and cross-sectional slope invariance (±0.10 SD)
#   (D) Flagging risk differences (Black - White impaired at 10th percentile)
#       with Newcombe-Wilson 95% CIs from final_v3/Table4b_Norming.csv (written by 12_compile_summary_tables.R)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(splines)
  library(nlme)
})

set.seed(2026)
p   <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis")
o2  <- file.path(p, "revision_v3")
fo  <- file.path(p, "final_v3")

V2  <- readRDS(file.path(o2, "analytic_v2.rds"))
CAL <- readRDS(file.path(o2, "calibrated_v2.rds"))
Hc  <- CAL$HABS
Ac  <- CAL$ADNI

# --- (A) Mann-Whitney AUC with 1000-iteration stratified bootstrap 95% CI -----
cat("=== A. DIAGNOSTIC DISCRIMINATION AUC (IMPAIRED VS CU) ===\n")
mw_auc <- function(score, y) {
  r <- rank(score, ties.method = "average")
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

boot_auc <- function(df, col, B = 1000) {
  dd <- df[!is.na(df[[col]]) & !is.na(df$impaired), ]
  score <- -dd[[col]] # lower index -> higher risk score
  y <- dd$impaired
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  est <- mw_auc(score, y)
  i1 <- which(y == 1); i0 <- which(y == 0)
  bs <- replicate(B, {
    ix <- c(sample(i1, n1, replace = TRUE), sample(i0, n0, replace = TRUE))
    mw_auc(score[ix], y[ix])
  })
  qs <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
  data.frame(
    n_total = nrow(dd), n_impaired = n1, n_cu = n0,
    auc = est, ci_lo = as.numeric(qs[1]), ci_hi = as.numeric(qs[2]),
    auc_ci = sprintf("%.3f (%.3f to %.3f)", est, qs[1], qs[2]),
    row.names = NULL
  )
}

auc_samples <- list(
  "HABS-HD All"          = Hc,
  "HABS-HD Siemens Vida" = Hc %>% filter(scanner == "Vida1"),
  "ADNI"                 = Ac
)
auc_indices <- c("z_ALPS", "z_PVeD", "norm_GroupCU_ALPS", "norm_GroupCU_PVeD")
auc_rows <- list()

for (snm in names(auc_samples)) {
  ds <- auc_samples[[snm]]
  for (stratum in c("Overall", "White", "Black")) {
    dsub <- if (stratum == "Overall") ds else ds %>% filter(eth3 == stratum)
    for (ix in auc_indices) {
      res <- boot_auc(dsub, ix, B = 1000)
      auc_rows[[length(auc_rows) + 1]] <- cbind(
        data.frame(sample = snm, stratum = stratum, index = ix, stringsAsFactors = FALSE),
        res
      )
    }
  }
}
S3A <- bind_rows(auc_rows)
write.csv(S3A, file.path(o2, "V2_S3A_auc.csv"), row.names = FALSE)
print(S3A %>% filter(stratum == "Overall" | (sample != "HABS-HD All" & index %in% c("z_ALPS", "z_PVeD"))) %>%
        dplyr::select(sample, stratum, index, n_impaired, n_cu, auc_ci))

# --- (B) Ventricular & CSF Morphological Ethnoracial Differences --------------
cat("\n=== B. VENTRICULAR & CSF MORPHOLOGICAL GROUP DIFFERENCES ===\n")
vent_rows <- list()

# ADNI random-site LME on complete cases
A_raw <- V2$ADNI
req_a <- c("z_lat_vent", "eth3", "age", "female", "edu", "z_ICV", "site")
da_v <- droplevels(A_raw[complete.cases(A_raw[, req_a]), ])

m_al <- nlme::lme(z_lat_vent ~ eth3 + age + female + edu + z_ICV,
                  random = ~ 1 | site, data = da_v, method = "REML",
                  control = nlme::lmeControl(opt = "optim"))
tt_al <- summary(m_al)$tTable

m_ar <- nlme::lme(z_lat_vent ~ eth3 + ns(age, 4) + female + edu + z_ICV,
                  random = ~ 1 | site, data = da_v, method = "REML",
                  control = nlme::lmeControl(opt = "optim"))
tt_ar <- summary(m_ar)$tTable

for (spec_info in list(
  list(lbl = "ADNI lateral ventricles (LME ~1|site, linear age)", tt = tt_al, n = nrow(da_v)),
  list(lbl = "ADNI lateral ventricles (LME ~1|site, RCS age df=4)", tt = tt_ar, n = nrow(da_v))
)) {
  for (g in c("Black", "Hispanic")) {
    kn <- paste0("eth3", g)
    b <- spec_info$tt[kn, "Value"]; se <- spec_info$tt[kn, "Std.Error"]
    crit <- qt(0.975, df = spec_info$tt[kn, "DF"])
    p <- spec_info$tt[kn, "p-value"]
    vent_rows[[length(vent_rows) + 1]] <- data.frame(
      cohort = "ADNI", outcome = "Bilateral lateral ventricular volume (log vol/ICV, SD)",
      model = spec_info$lbl, contrast = paste(g, "vs White"),
      n = spec_info$n, beta = b, se = se, lo = b - crit * se, hi = b + crit * se, p = p,
      row.names = NULL
    )
  }
}

# HABS-HD CSF fraction (All and Vida1)
H_raw <- V2$HABS
for (smp in c("HABS-HD All", "HABS-HD Siemens Vida")) {
  dh_v <- if (smp == "HABS-HD Siemens Vida") H_raw %>% filter(scanner == "Vida1") else H_raw
  dh_v <- droplevels(dh_v[complete.cases(dh_v[, c("z_CSFfrac", "eth3", "age", "female", "edu", "z_ICV", "scan_year_f")]), ])
  mh_v <- lm(z_CSFfrac ~ eth3 + age + female + edu + z_ICV + scan_year_f, data = dh_v)
  sh_v <- summary(mh_v)$coef
  for (g in c("Black", "Hispanic")) {
    kn <- paste0("eth3", g)
    b <- sh_v[kn, 1]; se <- sh_v[kn, 2]; p <- sh_v[kn, 4]
    crit <- qt(0.975, df = mh_v$df.residual)
    vent_rows[[length(vent_rows) + 1]] <- data.frame(
      cohort = "HABS-HD", outcome = "Cerebral CSF fraction (1 - parenchymal/ICV, SD)",
      model = smp, contrast = paste(g, "vs White"),
      n = nobs(mh_v), beta = b, se = se, lo = b - crit * se, hi = b + crit * se, p = p,
      row.names = NULL
    )
  }
}
S3B <- bind_rows(vent_rows)
write.csv(S3B, file.path(o2, "V2_S3B_ventricle_group_diff.csv"), row.names = FALSE)
print(S3B %>% mutate(est = sprintf("%+.3f (%+.3f to %+.3f)", beta, lo, hi), p = signif(p, 3)) %>%
        dplyr::select(cohort, model, contrast, n, est, p))

# --- (C) TOST Equivalence Testing ---------------------------------------------
cat("\n=== C. TOST EQUIVALENCE TESTING ===\n")
tost_calc <- function(est, se, bound) {
  p1 <- pnorm((est - (-bound)) / se, lower.tail = FALSE)
  p2 <- pnorm((bound - est) / se, lower.tail = FALSE)
  p_tost <- pmax(p1, p2)
  ci90_lo <- est - 1.6448536 * se
  ci90_hi <- est + 1.6448536 * se
  data.frame(
    ci90_lo = ci90_lo, ci90_hi = ci90_hi,
    bound = bound, p_tost = p_tost,
    equivalent_05 = p_tost < 0.05
  )
}

# C1: Longitudinal repeat-DTI slopes (bound +/- 0.05 SD/year)
s2b <- read.csv(file.path(o2, "V2_S2B_repeat_dti_trajectories.csv"), stringsAsFactors = FALSE) %>%
  filter(grepl("^Strict", sample))
tost_lon <- cbind(
  data.frame(
    domain = "Longitudinal repeat-DTI slope (Vida1 + Protocol 1)",
    cohort = "HABS-HD",
    item = s2b$metric,
    contrast = paste(s2b$group, "vs White"),
    est = s2b$slope_diff_SD_per_yr,
    se = s2b$slope_diff_se,
    p_nhst = s2b$slope_diff_p,
    stringsAsFactors = FALSE
  ),
  tost_calc(s2b$slope_diff_SD_per_yr, s2b$slope_diff_se, 0.05)
)

# C2: Cross-sectional slope invariance (Vida1 only & ADNI all, bound +/- 0.10 SD per unit)
r3 <- read.csv(file.path(o2, "V2_R3_slope_invariance.csv"), stringsAsFactors = FALSE) %>%
  filter(sample %in% c("Vida1 only (primary)", "ADNI all")) %>%
  distinct(cohort, sample, outcome, predictor, group, .keep_all = TRUE)

r3_bw <- r3 %>%
  filter(group %in% c("White", "Black")) %>%
  dplyr::select(cohort, sample, outcome, predictor, group, slope, se, p_interaction, q_BH_24) %>%
  pivot_wider(names_from = group, values_from = c(slope, se)) %>%
  mutate(
    diff_BW = slope_Black - slope_White,
    se_diff = sqrt(se_Black^2 + se_White^2)
  )

tost_cs <- cbind(
  data.frame(
    domain = "Cross-sectional slope invariance (Black - White)",
    cohort = r3_bw$cohort,
    item = paste0(r3_bw$outcome, " ~ ", r3_bw$predictor),
    contrast = "Black vs White",
    est = r3_bw$diff_BW,
    se = r3_bw$se_diff,
    p_nhst = r3_bw$p_interaction,
    stringsAsFactors = FALSE
  ),
  tost_calc(r3_bw$diff_BW, r3_bw$se_diff, 0.10)
)

S3C <- bind_rows(tost_lon, tost_cs)
write.csv(S3C, file.path(o2, "V2_S3C_equivalence.csv"), row.names = FALSE)

cat("Longitudinal repeat-DTI TOST (±0.05 SD/yr) equivalent count:\n")
print(tost_lon %>% group_by(contrast) %>% summarise(k_equiv = sum(equivalent_05), total = n(), max_p_tost = round(max(p_tost), 4)))
print(tost_lon %>% filter(contrast == "Black vs White") %>%
        transmute(item, est = round(est, 4), ci90 = sprintf("[%.4f, %.4f]", ci90_lo, ci90_hi), p_tost = signif(p_tost, 3), eq = equivalent_05))

cat("\nCross-sectional slope invariance TOST (±0.10 SD, Black - White) summary:\n")
print(tost_cs %>% summarise(k_equiv = sum(equivalent_05), total = n(), max_abs_ci90_hi = round(max(pmax(abs(ci90_lo), abs(ci90_hi))), 4)))
print(tost_cs %>% filter(!equivalent_05) %>% transmute(cohort, item, est = round(est, 3), ci90 = sprintf("[%.3f, %.3f]", ci90_lo, ci90_hi), p_tost = round(p_tost, 3)))

# --- (D) Risk Differences + Newcombe-Wilson 95% CIs from Table4b_Norming.csv --
cat("\n=== D. FLAGGING RISK DIFFERENCES (BLACK - WHITE IMPAIRED, TABLE 4B) ===\n")
t4b <- read.csv(file.path(fo, "Table4b_Norming.csv"), stringsAsFactors = FALSE, check.names = FALSE)

wilson_ci <- function(k, n, z = 1.959964) {
  p <- as.numeric(k) / as.numeric(n)
  denom <- 1 + z^2 / as.numeric(n)
  center <- (p + z^2 / (2 * as.numeric(n))) / denom
  half <- (z * sqrt(p * (1 - p) / as.numeric(n) + z^2 / (4 * as.numeric(n)^2))) / denom
  c(p = unname(p), l = unname(center - half), u = unname(center + half))
}

newcombe_rd <- function(k1, n1, k2, n2) {
  w1 <- wilson_ci(k1, n1)
  w2 <- wilson_ci(k2, n2)
  p1 <- unname(w1["p"]); l1 <- unname(w1["l"]); u1 <- unname(w1["u"])
  p2 <- unname(w2["p"]); l2 <- unname(w2["l"]); u2 <- unname(w2["u"])
  rd <- p1 - p2
  lo <- rd - sqrt((p1 - l1)^2 + (u2 - p2)^2)
  hi <- rd + sqrt((u1 - p1)^2 + (p2 - l2)^2)
  c(p1 = p1, p2 = p2, rd = rd, lo = lo, hi = hi)
}

parse_kn <- function(s) {
  m <- regmatches(s, regexec("^([0-9]+)/([0-9]+)", trimws(s)))[[1]]
  c(k = as.integer(m[2]), n = as.integer(m[3]))
}

rd_rows <- list()
for (i in seq_len(nrow(t4b))) {
  kw <- parse_kn(t4b[["Impaired Flagged: White"]][i])
  kb <- parse_kn(t4b[["Impaired Flagged: Black"]][i])
  nc <- newcombe_rd(kb["k"], kb["n"], kw["k"], kw["n"])
  rd_rows[[length(rd_rows) + 1]] <- data.frame(
    Sample = t4b$Sample[i],
    Index = t4b$Index[i],
    Strategy = t4b$Strategy[i],
    White_k_n = t4b[["Impaired Flagged: White"]][i],
    Black_k_n = t4b[["Impaired Flagged: Black"]][i],
    Black_pct = 100 * nc["p1"],
    White_pct = 100 * nc["p2"],
    RD_pct = 100 * nc["rd"],
    CI95_lo_pct = 100 * nc["lo"],
    CI95_hi_pct = 100 * nc["hi"],
    RD_CI_str = sprintf("%+.1f pp (%+.1f to %+.1f)", 100 * nc["rd"], 100 * nc["lo"], 100 * nc["hi"]),
    P_Fisher = t4b[["P (Black vs White impaired)"]][i],
    row.names = NULL
  )
}
S3D <- bind_rows(rd_rows)
write.csv(S3D, file.path(o2, "V2_S3D_flag_risk_diff.csv"), row.names = FALSE)
print(S3D %>% dplyr::select(Sample, Index, Strategy, RD_CI_str, P_Fisher))

cat("\n13_auc_ventricle_tost_riskdiff.R completed cleanly!\n")
