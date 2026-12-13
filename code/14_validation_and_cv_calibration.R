#!/usr/bin/env Rscript
# ==============================================================================
# 14_validation_and_cv_calibration.R
# Four-quadrant (CU/impaired x Abeta) stratification, ventricular vs CSF contrasts,
# D_xx,proj diagnostics, label-free (RaceNeutral) residualization benchmarks,
# stratified 10-fold out-of-sample cross-validation, cross-cohort cutoff transfer,
# baseline-stage-stratified Cox progression, and m = 20 Rubin-pooled verification.
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(nlme)
  library(survival)
})

mw_auc <- function(y_bin, score) {
  ok <- !is.na(y_bin) & !is.na(score)
  y <- as.integer(y_bin[ok]); s <- as.numeric(score[ok])
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

set.seed(2026)
base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
rv3  <- file.path(p, "revision_v3")
out  <- Sys.getenv("REV_OUT_DIR", file.path(p, "validation"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

V2  <- readRDS(file.path(rv3, "analytic_v2.rds"))
CAL <- readRDS(file.path(rv3, "calibrated_v2.rds"))
H <- V2$HABS; A <- V2$ADNI
h_c1 <- V2$HABS_mice[[1]]; a_c1 <- V2$ADNI_mice[[1]]
h_cal <- CAL$HABS; a_cal <- CAL$ADNI

zs <- function(x) as.numeric(scale(x))
clean_terms <- function(d, terms) {
  terms[sapply(terms, function(t) t %in% names(d) && length(unique(na.omit(d[[t]]))) > 1)]
}
fe_meta <- function(b1, s1, b2, s2) {
  b1 <- unname(b1); s1 <- unname(s1); b2 <- unname(b2); s2 <- unname(s2)
  w1 <- 1 / (s1^2); w2 <- 1 / (s2^2)
  bm <- (w1 * b1 + w2 * b2) / (w1 + w2)
  sm <- sqrt(1 / (w1 + w2))
  pm <- 2 * pnorm(-abs(bm / sm))
  Q  <- w1 * (b1 - bm)^2 + w2 * (b2 - bm)^2
  p_het <- pchisq(Q, df = 1, lower.tail = FALSE)
  c(beta = bm, se = sm, lo = bm - 1.96 * sm, hi = bm + 1.96 * sm, p = pm, p_het = p_het)
}
# Newcombe-Wilson hybrid score CI for risk difference p1 - p2 (proportions)
nw_rd <- function(k1, n1, k2, n2) {
  wilson <- function(k, n) {
    z <- qnorm(0.975); ph <- k / n
    den <- 1 + z^2 / n
    cen <- (ph + z^2 / (2 * n)) / den
    rad <- (z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2))) / den
    c(ph = ph, lo = cen - rad, hi = cen + rad)
  }
  w1 <- wilson(k1, n1); w2 <- wilson(k2, n2)
  rd <- unname(w1["ph"] - w2["ph"])
  lo <- unname(rd - sqrt((w1["ph"] - w1["lo"])^2 + (w2["hi"] - w2["ph"])^2))
  hi <- unname(rd + sqrt((w1["hi"] - w1["ph"])^2 + (w2["ph"] - w2["lo"])^2))
  c(rd_pp = 100 * rd, lo_pp = 100 * lo, hi_pp = 100 * hi)
}
rubin_pool <- function(b_vec, se_vec) {
  m <- length(b_vec)
  qbar <- mean(b_vec)
  ubar <- mean(se_vec^2)
  bvar <- var(b_vec)
  tvar <- ubar + (1 + 1 / m) * bvar
  se_t <- sqrt(tvar)
  r_rel <- ((1 + 1 / m) * bvar) / ubar
  df_old <- if (bvar == 0) 1e6 else (m - 1) * (1 + 1 / r_rel)^2
  p_val <- 2 * pt(-abs(qbar / se_t), df = min(df_old, 1e6))
  c(beta = qbar, se = se_t, lo = qbar - 1.96 * se_t, hi = qbar + 1.96 * se_t, p = p_val)
}

h_m2s_terms <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc")
a_m2_terms  <- c("age", "female", "edu", "z_ICV", "scan_year_f")

cat("==============================================================================\n")
cat("CHECK 1: EXACT STROBE PARTICIPANT FLOW & EXCLUSION AUDIT\n")
cat("==============================================================================\n")
h_raw_csv <- read.csv(file.path(p, "habs_alps_analytic.csv"), stringsAsFactors = FALSE)
a_raw_csv <- read.csv(file.path(p, "adni_alps_analytic.csv"), stringsAsFactors = FALSE)
a_mrg     <- readRDS(file.path(base, "ADNI/adni_alps_merged.rds"))

cat("HABS-HD habs_alps_analytic.csv rows:", nrow(h_raw_csv), "\n")
h_excl <- h_raw_csv %>% filter(!(MED_ID %in% H$ID))
cat("HABS-HD excluded count:", nrow(h_excl), "\n")
if (nrow(h_excl) > 0) print(h_excl[, intersect(c("MED_ID", "ETHNICITY", "age", "female", "ALPS", "PVeD"), names(h_excl))])
cat("HABS-HD final N =", nrow(H), "| valid ALPS =", sum(!is.na(H$z_ALPS)),
    "| valid GALPS =", sum(!is.na(H$z_GALPS)), "| valid PVeD =", sum(!is.na(H$z_PVeD)), "\n")

cat("\nADNI adni_alps_analytic.csv rows:", nrow(a_raw_csv), "\n")
id_col_a <- if ("PTID" %in% names(a_raw_csv)) "PTID" else names(a_raw_csv)[1]
cat("ADNI ID col:", id_col_a, "\n")
a_excl <- a_raw_csv[!(a_raw_csv[[id_col_a]] %in% A$ID), ]
cat("ADNI excluded count:", nrow(a_excl), "\n")
print(table(a_excl$eth3, useNA = "ifany"))
a_excl_w <- a_excl %>% filter(eth3 == "White")
if (nrow(a_excl_w) > 0) {
  cat("ADNI excluded White row:\n")
  print(a_excl_w[, intersect(c(id_col_a, "eth3", "age", "female", "edu", "site", "ALPS", "GALPS", "PVeD", "scan_year"), names(a_excl_w))])
}
a_excl_mrg <- a_mrg %>% filter(PTID %in% a_excl[[id_col_a]][a_excl$eth3 != "White"])
cat("ADNI excluded non-White/Black/Hispanic (n=", nrow(a_excl_mrg), ") race x eth breakdown:\n")
print(table(a_excl_mrg$race, a_excl_mrg$eth, useNA = "ifany"))
cat("ADNI final N =", nrow(A), "| valid ALPS =", sum(!is.na(A$z_ALPS)),
    "| valid GALPS =", sum(!is.na(A$z_GALPS)), "| valid PVeD =", sum(!is.na(A$z_PVeD)), "\n")

cat("\n==============================================================================\n")
cat("CHECK 2: ADNI z_CSFfrac vs z_lat_vent DIRECT COMPARISON + HABS-HD Dxx_proj\n")
cat("==============================================================================\n")
# ADNI: Compare Black-White and Hispanic-White differences in z_lat_vent and z_CSFfrac using V2_S3B covariates (without double-controlling z_ICV)
a_vent_terms <- c("age", "female", "edu", "scan_year_f")
adni_anat_rows <- list()
for (av in c("z_lat_vent", "z_CSFfrac", "z_choroid", "z_cc_vol", "z_WM")) {
  dd <- a_c1[complete.cases(a_c1[, c(av, "eth3", a_vent_terms, "site")]), ]
  m <- nlme::lme(as.formula(paste(av, "~ eth3 +", paste(a_vent_terms, collapse = " + "))),
                 random = ~ 1 | site, data = dd, method = "REML", control = nlme::lmeControl(opt = "optim"))
  tt <- summary(m)$tTable
  for (g in c("Black", "Hispanic")) {
    kn <- paste0("eth3", g)
    adni_anat_rows[[length(adni_anat_rows)+1]] <- data.frame(
      cohort = "ADNI", metric = av, group = g, n = nrow(dd),
      beta = tt[kn, "Value"], se = tt[kn, "Std.Error"],
      lo = tt[kn, "Value"] - 1.96 * tt[kn, "Std.Error"],
      hi = tt[kn, "Value"] + 1.96 * tt[kn, "Std.Error"],
      p = tt[kn, "p-value"], row.names = NULL
    )
  }
}
# HABS-HD: Compare z_CSFfrac, z_ct_meta, z_ICV (adjusted for age, female, edu, scan_year_f, z_ADI, z_inc)
for (av in c("z_CSFfrac", "z_ct_meta")) {
  dd <- h_c1[complete.cases(h_c1[, c(av, "eth3", h_m2s_terms)]), ]
  m <- lm(as.formula(paste(av, "~ eth3 +", paste(clean_terms(dd, h_m2s_terms), collapse = " + "))), dd)
  s <- summary(m)$coef
  for (g in c("Black", "Hispanic")) {
    kn <- paste0("eth3", g)
    adni_anat_rows[[length(adni_anat_rows)+1]] <- data.frame(
      cohort = "HABS-HD all", metric = av, group = g, n = nobs(m),
      beta = s[kn, 1], se = s[kn, 2], lo = s[kn, 1] - 1.96 * s[kn, 2], hi = s[kn, 1] + 1.96 * s[kn, 2],
      p = s[kn, 4], row.names = NULL
    )
  }
}
# ADNI correlation between z_lat_vent and z_CSFfrac
r_vent_csf <- cor.test(A$z_lat_vent, A$z_CSFfrac, use = "complete.obs")
cat(sprintf("ADNI correlation between z_lat_vent and z_CSFfrac: r = %.3f (p = %.2e, n = %d)\n",
            r_vent_csf$estimate, r_vent_csf$p.value, sum(complete.cases(A[, c("z_lat_vent", "z_CSFfrac")]))))
anat_df <- bind_rows(adni_anat_rows)
write.csv(anat_df, file.path(out, "check2_ventricular_vs_csf_contrast.csv"), row.names = FALSE)
print(anat_df %>% mutate(across(c(beta, se, lo, hi), ~ round(.x, 3)), p = signif(p, 3)))

# Investigate HABS-HD Vida Dxx_proj elevation vs ADNI vendors & covariates
cat("\n--- Dxx_proj & DTI-ALPS residual diagnostics across scanners/vendors ---\n")
dxx_rows <- list()
# HABS-HD Vida1: Dxx_proj adjusted for z_cross_proj, z_MD_proj, and 9 FSL tracts
hv_c1 <- h_c1 %>% filter(scanner == "Vida1")
for (spec_nm in c("M2s base", "M2s + z_MD_proj", "M2s + z_cross_proj + z_MD_proj", "M2s + z_cross_proj + z_MD_proj + 9 FSL tracts")) {
  add_t <- switch(spec_nm,
    "M2s base" = character(0),
    "M2s + z_MD_proj" = "z_MD_proj",
    "M2s + z_cross_proj + z_MD_proj" = c("z_cross_proj", "z_MD_proj"),
    "M2s + z_cross_proj + z_MD_proj + 9 FSL tracts" = c("z_cross_proj", "z_MD_proj", "FA_SCR", "FA_PCR", "FA_SLF", "RD_SCR", "RD_PCR", "RD_SLF", "AD_SCR", "AD_PCR", "AD_SLF")
  )
  terms <- c(h_m2s_terms, add_t)
  dd <- hv_c1[complete.cases(hv_c1[, c("z_Dxx_proj", "eth3", terms)]), ]
  m <- lm(as.formula(paste("z_Dxx_proj ~ eth3 +", paste(clean_terms(dd, terms), collapse = " + "))), dd)
  s <- summary(m)$coef["eth3Black", ]
  dxx_rows[[length(dxx_rows)+1]] <- data.frame(sample = "HABS-HD Vida1", outcome = "z_Dxx_proj", spec = spec_nm, n = nobs(m), beta = s[1], se = s[2], p = s[4])
}
# ADNI by vendor for z_Dxx_proj and z_cross_proj
for (vnd in c("All", "Siemens", "GE")) {
  dd <- if (vnd == "All") a_c1 else a_c1 %>% filter(vendor == vnd)
  for (yv in c("z_Dxx_proj", "z_cross_proj", "z_MD_proj")) {
    d2 <- dd[complete.cases(dd[, c(yv, "eth3", a_m2_terms, "site")]), ]
    m <- nlme::lme(as.formula(paste(yv, "~ eth3 +", paste(clean_terms(d2, a_m2_terms), collapse = " + "))),
                   random = ~ 1 | site, data = d2, method = "REML", control = nlme::lmeControl(opt = "optim"))
    tt <- summary(m)$tTable["eth3Black", ]
    dxx_rows[[length(dxx_rows)+1]] <- data.frame(sample = paste("ADNI", vnd), outcome = yv, spec = "M2 base", n = nrow(d2), beta = tt["Value"], se = tt["Std.Error"], p = tt["p-value"])
  }
}
dxx_df <- bind_rows(dxx_rows)
write.csv(dxx_df, file.path(out, "check2_dxx_proj_diagnostics.csv"), row.names = FALSE)
print(dxx_df %>% mutate(beta = round(beta, 3), se = round(se, 3), p = signif(p, 3)))

cat("\n==============================================================================\n")
cat("CHECK 3: HEAD-TO-HEAD RACE-NEUTRAL BIOPHYSICAL NORMS VS WHITE-CU & GROUP-CU\n")
cat("==============================================================================\n")
# Add parsimonious RaceNeutral_CrossOnly (z_cross_proj ONLY, no MD_proj/CSFfrac) & ADNI RaceNeutral_LatVent
add_extra_rn <- function(d, co) {
  tech <- if (co == "HABS-HD") c("age", "female", "edu", "z_ICV", "scanner") else c("age", "female", "edu", "z_ICV")
  for (mk in c("ALPS", "PVeD")) {
    yv <- if (co == "ADNI") paste0("z_", mk, "_combat") else paste0("z_", mk)
    d$.y_raw <- if (co == "ADNI") ifelse(!is.na(d[[yv]]), d[[yv]], d[[paste0("z_", mk)]]) else d[[yv]]
    # CrossOnly (parsimonious crossing-ratio ONLY; preserves MD_proj & CSFfrac disease signal!)
    cr_terms <- c(tech, "z_cross_proj")
    cu_cr <- d %>% filter(dx == "CN", complete.cases(across(all_of(c(".y_raw", cr_terms)))))
    m_cr  <- lm(as.formula(paste(".y_raw ~", paste(clean_terms(cu_cr, cr_terms), collapse = " + "))), data = cu_cr)
    r_cr  <- d$.y_raw - predict(m_cr, newdata = d)
    d[[paste0("norm_RaceNeutralCrossOnly_", mk)]] <- (r_cr - mean(resid(m_cr))) / sd(resid(m_cr))
    # ADNI LatVent-only (for PVeD) and Cross + LatVent (for ALPS)
    if (co == "ADNI") {
      lv_terms <- if (mk == "PVeD") c(tech, "z_lat_vent") else c(tech, "z_cross_proj", "z_lat_vent")
      cu_lv <- d %>% filter(dx == "CN", complete.cases(across(all_of(c(".y_raw", lv_terms)))))
      m_lv  <- lm(as.formula(paste(".y_raw ~", paste(clean_terms(cu_lv, lv_terms), collapse = " + "))), data = cu_lv)
      r_lv  <- d$.y_raw - predict(m_lv, newdata = d)
      d[[paste0("norm_RaceNeutralLatVent_", mk)]] <- (r_lv - mean(resid(m_lv))) / sd(resid(m_lv))
    }
  }
  d$.y_raw <- NULL
  d
}
h_cal2 <- add_extra_rn(h_cal, "HABS-HD")
a_cal2 <- add_extra_rn(a_cal, "ADNI")
hv_cal2 <- h_cal2 %>% filter(scanner == "Vida1")

ipd_cols2 <- c("cohort", "eth3", "dx", "impaired", "time", "event", "dmem",
               "norm_WhiteCU_ALPS", "norm_GroupCU_ALPS", "norm_RaceNeutralCrossOnly_ALPS", "norm_RaceNeutralROI_ALPS",
               "norm_WhiteCU_PVeD", "norm_GroupCU_PVeD", "norm_RaceNeutralCrossOnly_PVeD", "norm_RaceNeutralROI_PVeD")
ipd_cal2 <- bind_rows(hv_cal2[, ipd_cols2], a_cal2[, ipd_cols2])

# Evaluate 10th-percentile flagging & RD for ALL strategies
eval_10 <- function(d, smp_lbl, mk, col_nm, mode_nm) {
  dd <- d %>% filter(!is.na(.data[[col_nm]]), !is.na(impaired), !is.na(dx))
  if (mode_nm == "White_CU") {
    thr <- quantile(dd[[col_nm]][dd$dx == "CN" & dd$eth3 == "White"], 0.10, na.rm = TRUE)
    dd$flag <- as.integer(dd[[col_nm]] < thr)
  } else if (mode_nm == "Group_CU") {
    dd$flag <- NA_integer_
    for (g in levels(dd$eth3)) {
      tg <- quantile(dd[[col_nm]][dd$dx == "CN" & dd$eth3 == g], 0.10, na.rm = TRUE)
      idx <- which(dd$eth3 == g)
      dd$flag[idx] <- as.integer(dd[[col_nm]][idx] < tg)
    }
  } else {
    thr <- quantile(dd[[col_nm]][dd$dx == "CN"], 0.10, na.rm = TRUE)
    dd$flag <- as.integer(dd[[col_nm]] < thr)
  }
  rows <- list()
  for (imp_v in c(0, 1)) {
    sub_i <- dd %>% filter(impaired == imp_v)
    w <- sub_i %>% filter(eth3 == "White"); kw <- sum(w$flag == 1); nw <- nrow(w)
    for (g in c("White", "Black", "Hispanic")) {
      gs <- sub_i %>% filter(eth3 == g); kg <- sum(gs$flag == 1); ng <- nrow(gs)
      bt <- binom.test(kg, ng)
      rd <- if (g == "White") c(rd_pp = NA, lo_pp = NA, hi_pp = NA) else nw_rd(kg, ng, kw, nw)
      pf <- if (g == "White") NA_real_ else fisher.test(matrix(c(kg, ng - kg, kw, nw - kw), nrow = 2))$p.value
      rows[[length(rows)+1]] <- data.frame(
        sample = smp_lbl, marker = mk, strategy = mode_nm, impaired = imp_v, group = g,
        n = ng, k = kg, pct = 100 * kg / ng, ci_lo = 100 * bt$conf.int[1], ci_hi = 100 * bt$conf.int[2],
        rd_pp = rd["rd_pp"], rd_lo = rd["lo_pp"], rd_hi = rd["hi_pp"], p_vs_white = pf, row.names = NULL
      )
    }
  }
  bind_rows(rows)
}

rn_10_list <- list()
for (mk in c("ALPS", "PVeD")) {
  for (st in c("White_CU", "Group_CU", "RaceNeutral_CrossOnly", "RaceNeutral_ROI")) {
    cn <- switch(st,
      White_CU = paste0("norm_WhiteCU_", mk),
      Group_CU = paste0("norm_GroupCU_", mk),
      RaceNeutral_CrossOnly = paste0("norm_RaceNeutralCrossOnly_", mk),
      RaceNeutral_ROI = paste0("norm_RaceNeutralROI_", mk)
    )
    rn_10_list[[length(rn_10_list)+1]] <- eval_10(ipd_cal2, "Combined IPD", mk, cn, st)
    rn_10_list[[length(rn_10_list)+1]] <- eval_10(hv_cal2, "HABS-HD Vida1", mk, cn, st)
    rn_10_list[[length(rn_10_list)+1]] <- eval_10(a_cal2, "ADNI", mk, cn, st)
  }
  rn_10_list[[length(rn_10_list)+1]] <- eval_10(hv_cal2, "HABS-HD Vida1", mk, paste0("norm_RaceNeutralTract_", mk), "RaceNeutral_Tract")
  rn_10_list[[length(rn_10_list)+1]] <- eval_10(a_cal2, "ADNI", mk, paste0("norm_RaceNeutralLatVent_", mk), "RaceNeutral_LatVent")
}
rn_10_df <- bind_rows(rn_10_list)
write.csv(rn_10_df, file.path(out, "check3_raceneutral_benchmark_10pct.csv"), row.names = FALSE)

cat("\nCombined IPD 10th-percentile Impaired & CU Flagging Across All Strategies:\n")
print(as_tibble(rn_10_df %>% filter(sample == "Combined IPD") %>%
      transmute(marker, strategy, impaired, group, n,
                pct = sprintf("%.1f%%", pct),
                rd = ifelse(is.na(rd_pp), "-", sprintf("%+.1f [%+.1f, %+.1f]", rd_pp, rd_lo, rd_hi)),
                p = ifelse(is.na(p_vs_white), "-", sprintf("%.4g", p_vs_white)))), n = 60)

cat("\nHABS-HD Vida1 RaceNeutral_Tract & ADNI RaceNeutral_LatVent (10th percentile):\n")
print(as_tibble(rn_10_df %>% filter(strategy %in% c("RaceNeutral_Tract", "RaceNeutral_LatVent")) %>%
      transmute(sample, marker, strategy, impaired, group, n,
                pct = sprintf("%.1f%%", pct),
                rd = ifelse(is.na(rd_pp), "-", sprintf("%+.1f [%+.1f, %+.1f]", rd_pp, rd_lo, rd_hi)),
                p = ifelse(is.na(p_vs_white), "-", sprintf("%.4g", p_vs_white)))), n = 40)

# Prognostic validity (CN+MCI Cox HR & Plasma p-tau217 & AUC) of RaceNeutral strategies vs Group_CU!
cov_h_cox <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc", "spanish")
cov_a_cox <- c("age", "female", "edu", "z_ICV", "scan_year_f")
rn_prog_rows <- list()
for (mk in c("ALPS", "PVeD")) {
  for (st in c("z_raw", "Group_CU", "RaceNeutral_CrossOnly", "RaceNeutral_ROI")) {
    ix <- switch(st,
      z_raw = paste0("z_", mk),
      Group_CU = paste0("norm_GroupCU_", mk),
      RaceNeutral_CrossOnly = paste0("norm_RaceNeutralCrossOnly_", mk),
      RaceNeutral_ROI = paste0("norm_RaceNeutralROI_", mk)
    )
    # Cox CN+MCI
    dh <- h_cal2 %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
    dh$neg_ix <- -dh[[ix]]
    mh <- coxph(as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(dh, cov_h_cox), collapse = " + "))), data = dh)
    sh <- summary(mh)$coef["neg_ix", ]
    da <- a_cal2 %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
    da$neg_ix <- -da[[ix]]
    ma <- coxph(as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(da, cov_a_cox), collapse = " + "), "+ strata(vendor)")), data = da)
    sa <- summary(ma)$coef["neg_ix", ]
    mm <- fe_meta(sh["coef"], sh["se(coef)"], sa["coef"], sa["se(coef)"])
    # Also impaired-vs-CU AUC on Combined IPD
    auc_ipd <- mw_auc(ipd_cal2$impaired, -ipd_cal2[[ifelse(st == "z_raw", paste0("norm_WhiteCU_", mk), ix)]])
    # Plasma p-tau217 meta
    dhp <- h_cal2[complete.cases(h_cal2[, c("z_log_ptau217", ix, "eth3", cov_h_cox)]), ]
    mhp <- lm(as.formula(paste("z_log_ptau217 ~", ix, "+ eth3 +", paste(clean_terms(dhp, cov_h_cox), collapse = " + "))), dhp)
    shp <- summary(mhp)$coef[ix, ]
    dap <- a_cal2[complete.cases(a_cal2[, c("z_log_ptau217", ix, "eth3", cov_a_cox, "site")]), ]
    map <- nlme::lme(as.formula(paste("z_log_ptau217 ~", ix, "+ eth3 +", paste(clean_terms(dap, cov_a_cox), collapse = " + "))), random = ~ 1 | site, data = dap, method = "ML")
    sap <- summary(map)$tTable[ix, ]
    mmp <- fe_meta(shp[1], shp[2], sap["Value"], sap["Std.Error"])
    rn_prog_rows[[length(rn_prog_rows)+1]] <- data.frame(
      marker = mk, strategy = st,
      cox_n = mh$n + ma$n, cox_events = mh$nevent + ma$nevent,
      cox_HR = exp(mm["beta"]), cox_lo = exp(mm["lo"]), cox_hi = exp(mm["hi"]), cox_p = mm["p"],
      ptau217_beta = mmp["beta"], ptau217_p = mmp["p"],
      ipd_auc = auc_ipd, row.names = NULL
    )
  }
  # Also HABS-HD RaceNeutral_Tract Cox & p-tau217
  ix_tr <- paste0("norm_RaceNeutralTract_", mk)
  dh <- h_cal2 %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix_tr]]))
  dh$neg_ix <- -dh[[ix_tr]]
  mh <- coxph(as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(dh, cov_h_cox), collapse = " + "))), data = dh)
  sh <- summary(mh)$coef["neg_ix", ]
  dhp <- h_cal2[complete.cases(h_cal2[, c("z_log_ptau217", ix_tr, "eth3", cov_h_cox)]), ]
  mhp <- lm(as.formula(paste("z_log_ptau217 ~", ix_tr, "+ eth3 +", paste(clean_terms(dhp, cov_h_cox), collapse = " + "))), dhp)
  shp <- summary(mhp)$coef[ix_tr, ]
  rn_prog_rows[[length(rn_prog_rows)+1]] <- data.frame(
    marker = mk, strategy = "RaceNeutral_Tract (HABS-HD only)",
    cox_n = mh$n, cox_events = mh$nevent,
    cox_HR = exp(sh["coef"]), cox_lo = exp(sh["coef"] - 1.96 * sh["se(coef)"]), cox_hi = exp(sh["coef"] + 1.96 * sh["se(coef)"]), cox_p = sh["Pr(>|z|)"],
    ptau217_beta = shp[1], ptau217_p = shp[4],
    ipd_auc = mw_auc(hv_cal2$impaired, -hv_cal2[[ix_tr]]), row.names = NULL
  )
}
rn_prog_df <- bind_rows(rn_prog_rows)
write.csv(rn_prog_df, file.path(out, "check3_raceneutral_prognosis_auc.csv"), row.names = FALSE)
cat("\nPrognostic Validity (Cox HR, Plasma p-tau217, AUC) Across Calibration Strategies:\n")
print(rn_prog_df %>% mutate(cox_HR = round(cox_HR, 3), cox_lo = round(cox_lo, 3), cox_hi = round(cox_hi, 3),
                            cox_p = signif(cox_p, 3), ptau217_beta = round(ptau217_beta, 3), ptau217_p = signif(ptau217_p, 3),
                            ipd_auc = round(ipd_auc, 3)))

cat("\n==============================================================================\n")
cat("CHECK 4: STRATIFIED 10-FOLD OUT-OF-SAMPLE CV & CROSS-COHORT NORM TRANSFER\n")
cat("==============================================================================\n")
run_kfold_cv <- function(d, co, K = 10, seed_val = 2026) {
  set.seed(seed_val)
  tech <- if (co == "HABS-HD") c("age", "female", "edu", "z_ICV") else c("age", "female", "edu", "z_ICV")
  # Note: HABS-HD Vida1 is single-scanner (Vida1), ADNI uses ComBat z-score
  dd <- d %>% filter(!is.na(impaired), !is.na(dx))
  # Stratified K folds by eth3 x impaired
  dd$.fold <- NA_integer_
  strata_key <- paste(dd$eth3, dd$impaired, sep = "_")
  for (sk in unique(strata_key)) {
    idx <- which(strata_key == sk)
    dd$.fold[idx] <- sample(rep(seq_len(K), length.out = length(idx)))
  }
  out_flags <- list()
  for (mk in c("ALPS", "PVeD")) {
    yv <- if (co == "ADNI") paste0("z_", mk, "_combat") else paste0("z_", mk)
    dd$.y <- if (co == "ADNI") ifelse(!is.na(dd[[yv]]), dd[[yv]], dd[[paste0("z_", mk)]]) else dd[[yv]]
    for (st in c("White_CU", "Group_CU", "RaceNeutral_CrossOnly", "RaceNeutral_ROI")) {
      oof_flag <- rep(NA_integer_, nrow(dd))
      fold_cu_spec <- list()
      for (k in seq_len(K)) {
        tr <- dd[dd$.fold != k, ]
        te <- dd[dd$.fold == k, ]
        if (st == "White_CU") {
          cu <- tr %>% filter(dx == "CN", eth3 == "White", complete.cases(across(all_of(c(".y", tech)))))
          m <- lm(as.formula(paste(".y ~", paste(clean_terms(cu, tech), collapse = " + "))), data = cu)
          r_tr <- resid(m); mu <- mean(r_tr); sdv <- sd(r_tr)
          z_tr_cu <- (r_tr - mu) / sdv
          thr <- quantile(z_tr_cu, 0.10, na.rm = TRUE)
          z_te <- (te$.y - predict(m, newdata = te) - mu) / sdv
          oof_flag[dd$.fold == k] <- as.integer(z_te < thr)
        } else if (st == "Group_CU") {
          cu <- tr %>% filter(dx == "CN", complete.cases(across(all_of(c(".y", tech, "eth3")))))
          m <- lm(as.formula(paste(".y ~ eth3 +", paste(clean_terms(cu, tech), collapse = " + "))), data = cu)
          r_tr <- tr$.y - predict(m, newdata = tr)
          r_te <- te$.y - predict(m, newdata = te)
          f_te <- rep(NA_integer_, nrow(te))
          for (g in levels(dd$eth3)) {
            tr_g_cu <- r_tr[tr$eth3 == g & tr$dx == "CN" & !is.na(r_tr)]
            z_tr_g <- (tr_g_cu - mean(tr_g_cu)) / sd(tr_g_cu)
            thr_g <- quantile(z_tr_g, 0.10, na.rm = TRUE)
            idx_te_g <- which(te$eth3 == g)
            z_te_g <- (r_te[idx_te_g] - mean(tr_g_cu)) / sd(tr_g_cu)
            f_te[idx_te_g] <- as.integer(z_te_g < thr_g)
          }
          oof_flag[dd$.fold == k] <- f_te
        } else if (st == "RaceNeutral_CrossOnly") {
          tm <- c(tech, "z_cross_proj")
          cu <- tr %>% filter(dx == "CN", complete.cases(across(all_of(c(".y", tm)))))
          m <- lm(as.formula(paste(".y ~", paste(clean_terms(cu, tm), collapse = " + "))), data = cu)
          r_tr <- resid(m); mu <- mean(r_tr); sdv <- sd(r_tr)
          thr <- quantile((r_tr - mu) / sdv, 0.10, na.rm = TRUE)
          z_te <- (te$.y - predict(m, newdata = te) - mu) / sdv
          oof_flag[dd$.fold == k] <- as.integer(z_te < thr)
        } else if (st == "RaceNeutral_ROI") {
          tm <- c(tech, "z_cross_proj", "z_MD_proj", "z_CSFfrac")
          cu <- tr %>% filter(dx == "CN", complete.cases(across(all_of(c(".y", tm)))))
          m <- lm(as.formula(paste(".y ~", paste(clean_terms(cu, tm), collapse = " + "))), data = cu)
          r_tr <- resid(m); mu <- mean(r_tr); sdv <- sd(r_tr)
          thr <- quantile((r_tr - mu) / sdv, 0.10, na.rm = TRUE)
          z_te <- (te$.y - predict(m, newdata = te) - mu) / sdv
          oof_flag[dd$.fold == k] <- as.integer(z_te < thr)
        }
      }
      out_flags[[paste(mk, st, sep = "__")]] <- data.frame(
        cohort = co, eth3 = dd$eth3, impaired = dd$impaired, marker = mk, strategy = st, flag = oof_flag
      )
    }
  }
  bind_rows(out_flags)
}

cv_hv <- run_kfold_cv(hv_cal2, "HABS-HD", K = 10, seed_val = 2026)
cv_ad <- run_kfold_cv(a_cal2, "ADNI", K = 10, seed_val = 2026)
cv_all <- bind_rows(cv_hv, cv_ad, bind_rows(cv_hv, cv_ad) %>% mutate(cohort = "Combined IPD"))

summarize_cv <- function(df) {
  rows <- list()
  for (co in unique(df$cohort)) {
    for (mk in unique(df$marker)) {
      for (st in unique(df$strategy)) {
        for (imp_v in c(0, 1)) {
          sub <- df %>% filter(cohort == co, marker == mk, strategy == st, impaired == imp_v, !is.na(flag))
          w <- sub %>% filter(eth3 == "White"); kw <- sum(w$flag == 1); nw <- nrow(w)
          for (g in c("White", "Black", "Hispanic")) {
            gs <- sub %>% filter(eth3 == g); kg <- sum(gs$flag == 1); ng <- nrow(gs)
            bt <- binom.test(kg, ng)
            rd <- if (g == "White") c(rd_pp = NA, lo_pp = NA, hi_pp = NA) else nw_rd(kg, ng, kw, nw)
            pf <- if (g == "White") NA_real_ else fisher.test(matrix(c(kg, ng - kg, kw, nw - kw), nrow = 2))$p.value
            rows[[length(rows)+1]] <- data.frame(
              cohort = co, marker = mk, strategy = st, impaired = imp_v, group = g,
              n = ng, k_flagged = kg, pct_flagged = 100 * kg / ng,
              ci_lo = 100 * bt$conf.int[1], ci_hi = 100 * bt$conf.int[2],
              cu_spec_pct = if (imp_v == 0) 100 * (1 - kg / ng) else NA_real_,
              rd_pp = rd["rd_pp"], rd_lo = rd["lo_pp"], rd_hi = rd["hi_pp"],
              p_vs_white = pf, row.names = NULL
            )
          }
        }
      }
    }
  }
  bind_rows(rows)
}
cv_sum <- summarize_cv(cv_all)
write.csv(cv_sum, file.path(out, "check4_10fold_cv_calibration.csv"), row.names = FALSE)
cat("\n10-Fold Out-of-Sample CV (Combined IPD):\n")
print(as_tibble(cv_sum %>% filter(cohort == "Combined IPD") %>%
      transmute(marker, strategy, impaired, group, n,
                flagged = sprintf("%.1f%% [%.1f, %.1f]", pct_flagged, ci_lo, ci_hi),
                spec = ifelse(is.na(cu_spec_pct), "-", sprintf("%.1f%%", cu_spec_pct)),
                rd = ifelse(is.na(rd_pp), "-", sprintf("%+.1f [%+.1f, %+.1f]", rd_pp, rd_lo, rd_hi)),
                p = ifelse(is.na(p_vs_white), "-", sprintf("%.4g", p_vs_white)))), n = 60)

# Cross-cohort transfer: Train on HABS-HD Vida1 CU (raw ALPS/PVeD standardized to train CU), test on ADNI (and vice versa)!
# Note: Use raw ALPS and PVeD directly so we test real cross-cohort / cross-scanner domain shift!
xfer_rows <- list()
for (dir_nm in c("Train HABS-HD Vida1 -> Test ADNI", "Train ADNI -> Test HABS-HD Vida1")) {
  tr <- if (grepl("^Train HABS", dir_nm)) hv_cal2 else a_cal2
  te <- if (grepl("^Train HABS", dir_nm)) a_cal2 else hv_cal2
  tech_sh <- c("age", "female", "edu", "z_ICV")
  for (mk in c("ALPS", "PVeD")) {
    # Raw scale!
    tr$.y <- tr[[mk]]; te$.y <- te[[mk]]
    for (st in c("White_CU", "Group_CU")) {
      if (st == "White_CU") {
        cu <- tr %>% filter(dx == "CN", eth3 == "White", complete.cases(across(all_of(c(".y", tech_sh)))))
        m <- lm(as.formula(paste(".y ~", paste(tech_sh, collapse = " + "))), data = cu)
        r_tr <- resid(m); thr <- quantile(r_tr, 0.10, na.rm = TRUE)
        r_te <- te$.y - predict(m, newdata = te)
        te$flag <- as.integer(r_te < thr)
      } else {
        cu <- tr %>% filter(dx == "CN", complete.cases(across(all_of(c(".y", tech_sh, "eth3")))))
        m <- lm(as.formula(paste(".y ~ eth3 +", paste(tech_sh, collapse = " + "))), data = cu)
        r_tr <- tr$.y - predict(m, newdata = tr)
        r_te <- te$.y - predict(m, newdata = te)
        te$flag <- NA_integer_
        for (g in levels(te$eth3)) {
          tg <- quantile(r_tr[tr$eth3 == g & tr$dx == "CN"], 0.10, na.rm = TRUE)
          idx <- which(te$eth3 == g)
          te$flag[idx] <- as.integer(r_te[idx] < tg)
        }
      }
      for (imp_v in c(0, 1)) {
        sub <- te %>% filter(impaired == imp_v, !is.na(flag))
        for (g in c("White", "Black", "Hispanic")) {
          gs <- sub %>% filter(eth3 == g)
          xfer_rows[[length(xfer_rows)+1]] <- data.frame(
            direction = dir_nm, marker = mk, strategy = st, impaired = imp_v, group = g,
            n = nrow(gs), k = sum(gs$flag == 1), pct_flagged = 100 * mean(gs$flag == 1),
            cu_spec_pct = if (imp_v == 0) 100 * mean(gs$flag == 0) else NA_real_, row.names = NULL
          )
        }
      }
    }
  }
}
xfer_df <- bind_rows(xfer_rows)
write.csv(xfer_df, file.path(out, "check4_cross_cohort_transfer.csv"), row.names = FALSE)
cat("\nCross-Cohort Transfer (Raw Scale, Demonstrating Scanner/Protocol Domain Shift):\n")
print(as_tibble(xfer_df %>% filter(impaired == 0) %>% mutate(pct_flagged = round(pct_flagged, 1), cu_spec_pct = round(cu_spec_pct, 1))), n = 40)

cat("\n==============================================================================\n")
cat("CHECK 5: 4-QUADRANT (CU/IMPAIRED x Ab-/Ab+) STRATIFICATION & INTERACTIONS\n")
cat("==============================================================================\n")
quad_rows <- list()
int_rows  <- list()
for (co in c("ADNI", "HABS-HD all", "HABS-HD Vida1")) {
  dd <- if (co == "ADNI") a_c1 else if (co == "HABS-HD Vida1") h_c1 %>% filter(scanner == "Vida1") else h_c1
  terms <- if (co == "ADNI") a_m2_terms else h_m2s_terms
  # 4-quadrant labels
  dd <- dd %>% mutate(
    quad = case_when(
      impaired == 0 & Apos == 0 ~ "CU Aβ-",
      impaired == 0 & Apos == 1 ~ "CU Aβ+",
      impaired == 1 & Apos == 0 ~ "Impaired Aβ-",
      impaired == 1 & Apos == 1 ~ "Impaired Aβ+",
      TRUE ~ NA_character_
    )
  )
  for (yv in c("z_ALPS", "z_GALPS", "z_PVeD")) {
    # Formal interaction tests: eth3 * impaired, eth3 * Apos
    for (mod_v in c("impaired", "Apos")) {
      d_i <- dd[complete.cases(dd[, c(yv, "eth3", mod_v, terms, if (co == "ADNI") "site" else character(0))]), ]
      ti <- clean_terms(d_i, terms)
      if (co == "ADNI") {
        m0 <- nlme::lme(as.formula(paste(yv, "~ eth3 +", mod_v, "+", paste(ti, collapse = " + "))), random = ~ 1 | site, data = d_i, method = "ML")
        m1 <- nlme::lme(as.formula(paste(yv, "~ eth3 *", mod_v, "+", paste(ti, collapse = " + "))), random = ~ 1 | site, data = d_i, method = "ML")
        p_omn <- anova(m0, m1)$`p-value`[2]
        tt1 <- summary(m1)$tTable
        kn_b <- paste0("eth3Black:", mod_v); kn_h <- paste0("eth3Hispanic:", mod_v)
        b_int <- tt1[kn_b, "Value"]; se_int <- tt1[kn_b, "Std.Error"]; p_b <- tt1[kn_b, "p-value"]
        h_int <- tt1[kn_h, "Value"]; se_h <- tt1[kn_h, "Std.Error"]; p_h <- tt1[kn_h, "p-value"]
      } else {
        m0 <- lm(as.formula(paste(yv, "~ eth3 +", mod_v, "+", paste(ti, collapse = " + "))), d_i)
        m1 <- lm(as.formula(paste(yv, "~ eth3 *", mod_v, "+", paste(ti, collapse = " + "))), d_i)
        p_omn <- anova(m0, m1)$`Pr(>F)`[2]
        s1 <- summary(m1)$coef
        kn_b <- paste0("eth3Black:", mod_v); kn_h <- paste0("eth3Hispanic:", mod_v)
        b_int <- s1[kn_b, 1]; se_int <- s1[kn_b, 2]; p_b <- s1[kn_b, 4]
        h_int <- s1[kn_h, 1]; se_h <- s1[kn_h, 2]; p_h <- s1[kn_h, 4]
      }
      int_rows[[length(int_rows)+1]] <- data.frame(
        cohort = co, outcome = yv, modifier = mod_v, n = nrow(d_i),
        p_omnibus_int = p_omn, black_int_beta = b_int, black_int_se = se_int, black_int_p = p_b,
        hisp_int_beta = h_int, hisp_int_se = se_h, hisp_int_p = p_h, row.names = NULL
      )
    }
    # 4-quadrant stratified contrasts
    for (ql in c("CU Aβ-", "CU Aβ+", "Impaired Aβ-", "Impaired Aβ+")) {
      dq <- dd %>% filter(quad == ql)
      dq <- dq[complete.cases(dq[, c(yv, "eth3", terms, if (co == "ADNI") "site" else character(0))]), ]
      n_w <- sum(dq$eth3 == "White"); n_b <- sum(dq$eth3 == "Black"); n_h <- sum(dq$eth3 == "Hispanic")
      if (n_w < 10 || n_b < 5) next
      tq <- clean_terms(dq, terms)
      if (co == "ADNI") {
        mq <- tryCatch(
          nlme::lme(as.formula(paste(yv, "~ eth3 +", paste(tq, collapse = " + "))), random = ~ 1 | site, data = dq, method = "REML", control = nlme::lmeControl(opt = "optim")),
          error = function(e) lm(as.formula(paste(yv, "~ eth3 +", paste(tq, collapse = " + "))), data = dq)
        )
        if (inherits(mq, "lme")) {
          s <- summary(mq)$tTable; b_b <- s["eth3Black", "Value"]; se_b <- s["eth3Black", "Std.Error"]; p_b <- s["eth3Black", "p-value"]
        } else {
          s <- summary(mq)$coef; b_b <- s["eth3Black", 1]; se_b <- s["eth3Black", 2]; p_b <- s["eth3Black", 4]
        }
      } else {
        mq <- lm(as.formula(paste(yv, "~ eth3 +", paste(tq, collapse = " + "))), data = dq)
        s <- summary(mq)$coef; b_b <- s["eth3Black", 1]; se_b <- s["eth3Black", 2]; p_b <- s["eth3Black", 4]
      }
      quad_rows[[length(quad_rows)+1]] <- data.frame(
        cohort = co, outcome = yv, quadrant = ql, n_total = nrow(dq), n_white = n_w, n_black = n_b, n_hisp = n_h,
        black_beta = b_b, black_se = se_b, black_lo = b_b - 1.96 * se_b, black_hi = b_b + 1.96 * se_b, black_p = p_b, row.names = NULL
      )
    }
  }
}
quad_df <- bind_rows(quad_rows)
int_df  <- bind_rows(int_rows)
write.csv(quad_df, file.path(out, "check5_4quadrant_stratification.csv"), row.names = FALSE)
write.csv(int_df, file.path(out, "check5_stage_amyloid_interactions.csv"), row.names = FALSE)
cat("\n4-Quadrant Stratification (z_ALPS):\n")
print(quad_df %>% filter(outcome == "z_ALPS") %>% mutate(across(c(black_beta, black_se, black_lo, black_hi), ~ round(.x, 3)), black_p = signif(black_p, 3)))
cat("\nFormal eth3 x impaired and eth3 x Apos Interaction Tests:\n")
print(int_df %>% mutate(p_omnibus_int = signif(p_omnibus_int, 3), black_int_beta = round(black_int_beta, 3), black_int_p = signif(black_int_p, 3)))

cat("\n==============================================================================\n")
cat("CHECK 6A: BASELINE-STAGE-STRATIFIED COX MODELS (strata(dx) + CU-ONLY + MCI-ONLY)\n")
cat("==============================================================================\n")
cox_dx_rows <- list()
for (ix in c("z_ALPS", "norm_GroupCU_ALPS", "z_PVeD", "norm_GroupCU_PVeD")) {
  for (spec_nm in c("Primary (unstratified CN+MCI)", "Baseline-stage stratified: strata(dx)", "Baseline CU only (CU -> MCI/Dementia)", "Baseline MCI only (MCI -> Dementia)")) {
    dx_filt <- switch(spec_nm,
      "Primary (unstratified CN+MCI)" = c("CN", "MCI"),
      "Baseline-stage stratified: strata(dx)" = c("CN", "MCI"),
      "Baseline CU only (CU -> MCI/Dementia)" = "CN",
      "Baseline MCI only (MCI -> Dementia)" = "MCI"
    )
    dh <- h_cal2 %>% filter(dx %in% dx_filt, !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
    dh$neg_ix <- -dh[[ix]]
    th <- clean_terms(dh, cov_h_cox)
    fh <- if (grepl("strata\\(dx\\)", spec_nm)) {
      as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th, collapse = " + "), "+ strata(dx)"))
    } else {
      as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th, collapse = " + ")))
    }
    mh <- coxph(fh, data = dh); sh <- summary(mh)$coef["neg_ix", ]

    da <- a_cal2 %>% filter(dx %in% dx_filt, !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
    da$neg_ix <- -da[[ix]]
    ta <- clean_terms(da, cov_a_cox)
    fa <- if (grepl("strata\\(dx\\)", spec_nm)) {
      as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(ta, collapse = " + "), "+ strata(vendor, dx)"))
    } else {
      as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(ta, collapse = " + "), "+ strata(vendor)"))
    }
    ma <- coxph(fa, data = da); sa <- summary(ma)$coef["neg_ix", ]
    mm <- fe_meta(sh["coef"], sh["se(coef)"], sa["coef"], sa["se(coef)"])

    cox_dx_rows[[length(cox_dx_rows)+1]] <- data.frame(
      index = ix, spec = spec_nm,
      habs_n = mh$n, habs_ev = mh$nevent, habs_HR = exp(sh["coef"]), habs_p = sh["Pr(>|z|)"],
      adni_n = ma$n, adni_ev = ma$nevent, adni_HR = exp(sa["coef"]), adni_p = sa["Pr(>|z|)"],
      meta_n = mh$n + ma$n, meta_ev = mh$nevent + ma$nevent,
      meta_HR = exp(mm["beta"]), meta_lo = exp(mm["lo"]), meta_hi = exp(mm["hi"]),
      meta_p = mm["p"], meta_p_het = mm["p_het"], row.names = NULL
    )
  }
}
cox_dx_df <- bind_rows(cox_dx_rows)
write.csv(cox_dx_df, file.path(out, "check6a_cox_baseline_stage_stratified.csv"), row.names = FALSE)
print(cox_dx_df %>% transmute(index, spec, meta_n, meta_ev,
                              habs_HR = round(habs_HR, 3), adni_HR = round(adni_HR, 3),
                              meta_CI = sprintf("%.2f (%.2f-%.2f)", meta_HR, meta_lo, meta_hi),
                              meta_p = signif(meta_p, 3), p_het = round(meta_p_het, 3)))

cat("\n==============================================================================\n")
cat("CHECK 6B: M = 20 RUBIN-POOLED VS CHAIN-1 VERIFICATION OF MECHANISTIC MODELS\n")
cat("==============================================================================\n")
mice_rows <- list()
# Key HABS-HD Vida1 mechanistic models
h_specs <- list(
  list(name = "HABS-HD Vida1: z_cross_proj (M2s)", y = "z_cross_proj", extra = character(0)),
  list(name = "HABS-HD Vida1: z_Dxx_proj (M2s)", y = "z_Dxx_proj", extra = character(0)),
  list(name = "HABS-HD Vida1: z_ALPS + cross + MD", y = "z_ALPS", extra = c("z_cross_proj", "z_MD_proj")),
  list(name = "HABS-HD Vida1: z_ALPS + cross + MD + 9 FSL", y = "z_ALPS", extra = c("z_cross_proj", "z_MD_proj", "FA_SCR", "FA_PCR", "FA_SLF", "RD_SCR", "RD_PCR", "RD_SLF", "AD_SCR", "AD_PCR", "AD_SLF")),
  list(name = "HABS-HD Vida1: z_PVeD + 9 FSL", y = "z_PVeD", extra = c("FA_SCR", "FA_PCR", "FA_SLF", "RD_SCR", "RD_PCR", "RD_SLF", "AD_SCR", "AD_PCR", "AD_SLF"))
)
for (sp in h_specs) {
  bs <- numeric(20); ses <- numeric(20)
  for (m_i in 1:20) {
    dm <- V2$HABS_mice[[m_i]] %>% filter(scanner == "Vida1")
    terms <- c(h_m2s_terms, sp$extra)
    dm <- dm[complete.cases(dm[, c(sp$y, "eth3", terms)]), ]
    fit <- lm(as.formula(paste(sp$y, "~ eth3 +", paste(clean_terms(dm, terms), collapse = " + "))), dm)
    cf <- summary(fit)$coef["eth3Black", ]
    bs[m_i] <- cf[1]; ses[m_i] <- cf[2]
  }
  rp <- rubin_pool(bs, ses)
  mice_rows[[length(mice_rows)+1]] <- data.frame(
    model = sp$name,
    c1_beta = bs[1], c1_se = ses[1], c1_p = 2 * pnorm(-abs(bs[1] / ses[1])),
    m20_beta = rp["beta"], m20_se = rp["se"], m20_p = rp["p"],
    max_abs_diff = abs(bs[1] - rp["beta"]), se_ratio = rp["se"] / ses[1], row.names = NULL
  )
}
# Key ADNI mechanistic models
a_specs <- list(
  list(name = "ADNI: z_cross_proj (M2)", y = "z_cross_proj", extra = character(0)),
  list(name = "ADNI: z_ALPS + cross + MD", y = "z_ALPS", extra = c("z_cross_proj", "z_MD_proj")),
  list(name = "ADNI: z_PVeD + lat_vent", y = "z_PVeD", extra = "z_lat_vent"),
  list(name = "ADNI: z_lat_vent (M2)", y = "z_lat_vent", extra = character(0))
)
for (sp in a_specs) {
  bs <- numeric(20); ses <- numeric(20)
  for (m_i in 1:20) {
    dm <- V2$ADNI_mice[[m_i]]
    terms <- c(a_m2_terms, sp$extra)
    dm <- dm[complete.cases(dm[, c(sp$y, "eth3", terms, "site")]), ]
    fit <- nlme::lme(as.formula(paste(sp$y, "~ eth3 +", paste(clean_terms(dm, terms), collapse = " + "))),
                     random = ~ 1 | site, data = dm, method = "REML", control = nlme::lmeControl(opt = "optim"))
    tt <- summary(fit)$tTable["eth3Black", ]
    bs[m_i] <- tt["Value"]; ses[m_i] <- tt["Std.Error"]
  }
  rp <- rubin_pool(bs, ses)
  mice_rows[[length(mice_rows)+1]] <- data.frame(
    model = sp$name,
    c1_beta = bs[1], c1_se = ses[1], c1_p = 2 * pnorm(-abs(bs[1] / ses[1])),
    m20_beta = rp["beta"], m20_se = rp["se"], m20_p = rp["p"],
    max_abs_diff = abs(bs[1] - rp["beta"]), se_ratio = rp["se"] / ses[1], row.names = NULL
  )
}
mice_df <- bind_rows(mice_rows)
write.csv(mice_df, file.path(out, "check6b_mice20_vs_chain1.csv"), row.names = FALSE)
print(mice_df %>% mutate(across(c(c1_beta, c1_se, m20_beta, m20_se, max_abs_diff, se_ratio), ~ round(.x, 4)),
                         c1_p = signif(c1_p, 3), m20_p = signif(m20_p, 3)))

cat("\nALL PEER-REVIEW VALIDATION CHECKS COMPLETED SUCCESSFULLY!\n")
