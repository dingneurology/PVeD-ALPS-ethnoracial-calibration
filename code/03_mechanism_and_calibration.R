# ==============================================================================
# 03_mechanism_and_calibration.R
# Step 2: Top-journal mechanistic & clinical-translational analyses:
#   (A) Crossing-fibre directional ratio (Dzz/Dyy) vs local isotropic MD across
#       groups and within-group African/Indigenous genetic ancestry (sNMF K=3)
#   (B) Ventricular/CSF morphological coupling (FreeSurfer7 LatVent, Choroid, CC, CSFfrac)
#   (C) Longitudinal repeat-DTI white-matter trajectories in HABS-HD (n=2,049 >=2 scans)
#   (D) Longitudinal clinical prognosis (Cox progression, memory decline dmem, dCL)
#       & plasma AD/neurodegeneration biomarkers (p-tau217, NfL, GFAP) + 2-cohort meta-analysis
#   (E) Zero-leakage head-to-head comparison of 3 norming strategies:
#       1. Conventional White-CU norm
#       2. Race/ethnicity-specific CU norm
#       3. Race-neutral biophysical calibration (ROI crossing-ratio + CSFfrac in both
#          cohorts; full JHU SCR/PCR/SLF + CSFfrac calibration in HABS-HD)
#       evaluated on impaired detection (5-25% cutoffs + IPD meta-analysis),
#       incident clinical progression sensitivity, and Net Reclassification Improvement (NRI).
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(nlme)
  library(survival)
})

set.seed(2026)
base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
S    <- file.path(base, "HABS_HD_studydata")
out  <- file.path(p, "revision_v3")

V2 <- readRDS(file.path(out, "analytic_v2.rds"))
H <- V2$HABS; A <- V2$ADNI
h_c1 <- V2$HABS_mice[[1]]
a_c1 <- V2$ADNI_mice[[1]]
zs <- function(x) as.numeric(scale(x))

h_m2s_terms <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc")
a_m2_terms  <- c("age", "female", "edu", "z_ICV", "scan_year_f")

clean_terms <- function(d, terms) {
  terms[sapply(terms, function(t) t %in% names(d) && length(unique(na.omit(d[[t]]))) > 1)]
}

cat("=== PART A: TENSOR COMPONENTS, CROSSING RATIO (Dzz/Dyy) & GENETIC ANCESTRY ===\n")
# 1. Between-group tensor components, crossing ratio & ROI MD (exact nobs!)
comp_vars <- c("z_Dxx_proj", "z_Dyy_proj", "z_Dzz_proj",
               "z_Dxx_assoc", "z_Dyy_assoc", "z_Dzz_assoc",
               "z_ratio_proj", "z_ratio_assoc", "z_cross_proj", "z_MD_proj", "z_MD_assoc")

comp_res <- list()
for (v in comp_vars) {
  # HABS-HD all & Vida1
  for (smp in c("HABS-HD all", "HABS-HD Vida1")) {
    dd <- if (smp == "HABS-HD Vida1") h_c1 %>% filter(scanner == "Vida1") else h_c1
    dd <- dd[complete.cases(dd[, c(v, "eth3", h_m2s_terms)]), ]
    t2 <- clean_terms(dd, h_m2s_terms)
    m <- lm(as.formula(paste(v, "~ eth3 +", paste(t2, collapse = " + "))), dd)
    s <- summary(m)$coef
    for (g in c("Black", "Hispanic")) {
      kn <- paste0("eth3", g)
      comp_res[[length(comp_res)+1]] <- data.frame(
        cohort = "HABS-HD", sample = smp, metric = v, group = g,
        n = nobs(m), beta = s[kn, 1], se = s[kn, 2],
        lo = s[kn, 1] - 1.96 * s[kn, 2], hi = s[kn, 1] + 1.96 * s[kn, 2], p = s[kn, 4],
        row.names = NULL
      )
    }
  }
  # ADNI random-intercept LME (1|site)
  dd_a <- a_c1[complete.cases(a_c1[, c(v, "eth3", a_m2_terms, "site")]), ]
  ma <- nlme::lme(as.formula(paste(v, "~ eth3 +", paste(a_m2_terms, collapse = " + "))),
                  random = ~ 1 | site, data = dd_a, method = "REML",
                  control = nlme::lmeControl(opt = "optim"))
  tt <- summary(ma)$tTable
  for (g in c("Black", "Hispanic")) {
    kn <- paste0("eth3", g)
    comp_res[[length(comp_res)+1]] <- data.frame(
      cohort = "ADNI", sample = "ADNI all", metric = v, group = g,
      n = nrow(dd_a), beta = tt[kn, "Value"], se = tt[kn, "Std.Error"],
      lo = tt[kn, "Value"] - 1.96 * tt[kn, "Std.Error"], hi = tt[kn, "Value"] + 1.96 * tt[kn, "Std.Error"],
      p = tt[kn, "p-value"], row.names = NULL
    )
  }
}
S2C_df <- bind_rows(comp_res)
write.csv(S2C_df, file.path(out, "V2_S2C_tensor_components_crossing.csv"), row.names = FALSE)

# 2. Within-group Genetic Ancestry Gradients on Crossing Ratio vs Isotropic MD / FA / RD
anc <- read.csv(file.path(p, "ancestry", "habs_ancestry.csv"))
h_anc <- h_c1 %>% inner_join(anc %>% select(MED_ID, AFR, EUR, NAT), by = c("ID" = "MED_ID")) %>%
  mutate(AFR10 = AFR * 10, NAT10 = NAT * 10)

anc_metrics <- c("z_ALPS", "z_PVeD", "z_ratio_proj", "z_cross_proj", "z_MD_proj",
                 "z_Dxx_proj", "z_Dyy_proj", "z_Dzz_proj", "z_projFA", "z_projRD", "z_projAD", "z_slfFA")
anc_res <- list()
for (smp in c("All genotyped", "Vida1 genotyped")) {
  da <- if (smp == "Vida1 genotyped") h_anc %>% filter(scanner == "Vida1") else h_anc
  # Within Black: per 10% AFR (EUR reference)
  db <- da %>% filter(eth3 == "Black")
  tb <- clean_terms(db, h_m2s_terms)
  for (ym in anc_metrics) {
    dbb <- db[complete.cases(db[, c(ym, "AFR10", tb)]), ]
    m <- lm(as.formula(paste(ym, "~ AFR10 +", paste(clean_terms(dbb, tb), collapse = " + "))), dbb)
    s <- summary(m)$coef["AFR10", ]
    anc_res[[length(anc_res)+1]] <- data.frame(
      sample = smp, stratum = "Within Black", predictor = "AFR (per +10%)",
      metric = ym, n = nobs(m), beta = s[1], se = s[2],
      lo = s[1] - 1.96 * s[2], hi = s[1] + 1.96 * s[2], p = s[4], row.names = NULL
    )
  }
  # Within Hispanic: simultaneous AFR10 + NAT10 (EUR reference) + spanish
  dh <- da %>% filter(eth3 == "Hispanic")
  th <- clean_terms(dh, c(h_m2s_terms, "spanish"))
  for (ym in anc_metrics) {
    dhh <- dh[complete.cases(dh[, c(ym, "AFR10", "NAT10", th)]), ]
    m <- lm(as.formula(paste(ym, "~ AFR10 + NAT10 +", paste(clean_terms(dhh, th), collapse = " + "))), dhh)
    for (pr in c("AFR10", "NAT10")) {
      s <- summary(m)$coef[pr, ]
      anc_res[[length(anc_res)+1]] <- data.frame(
        sample = smp, stratum = "Within Hispanic",
        predictor = ifelse(pr == "AFR10", "AFR (per +10%)", "NAT (per +10%)"),
        metric = ym, n = nobs(m), beta = s[1], se = s[2],
        lo = s[1] - 1.96 * s[2], hi = s[1] + 1.96 * s[2], p = s[4], row.names = NULL
      )
    }
  }
}
S2A_df <- bind_rows(anc_res)
write.csv(S2A_df, file.path(out, "V2_S2A_crossing_ancestry_mechanism.csv"), row.names = FALSE)

cat("Mechanistic Contrast — Between-Group Black-White vs Within-Black AFR10:\n")
print(S2C_df %>% filter(group=="Black", sample %in% c("HABS-HD Vida1", "ADNI all"),
                        metric %in% c("z_ratio_proj", "z_cross_proj", "z_MD_proj", "z_Dxx_proj", "z_Dyy_proj", "z_Dzz_proj")) %>%
        transmute(sample, metric, n, est = sprintf("%+.3f (p=%.2g)", beta, p)))
print(S2A_df %>% filter(stratum=="Within Black", sample=="Vida1 genotyped",
                        metric %in% c("z_ALPS", "z_PVeD", "z_cross_proj", "z_MD_proj", "z_Dxx_proj", "z_Dyy_proj", "z_Dzz_proj", "z_projFA", "z_projRD")) %>%
        transmute(sample, metric, n, est = sprintf("%+.3f (p=%.2g)", beta, p)))

cat("\n=== PART B: VENTRICULAR / CSF MORPHOLOGICAL COUPLING ===\n")
vent_res <- list()
for (y in c("z_ALPS", "z_PVeD", "z_GALPS")) {
  # HABS-HD: coupling with z_CSFfrac
  dh_v <- h_c1[complete.cases(h_c1[, c(y, "z_CSFfrac", h_m2s_terms, "eth3")]), ]
  mh_v <- lm(as.formula(paste(y, "~ z_CSFfrac + eth3 +", paste(h_m2s_terms, collapse=" + "))), dh_v)
  sh <- summary(mh_v)$coef["z_CSFfrac", ]
  vent_res[[length(vent_res)+1]] <- data.frame(cohort="HABS-HD", outcome=y, predictor="z_CSFfrac", n=nobs(mh_v), beta=sh[1], se=sh[2], p=sh[4], r2_partial = (sh[3]^2)/(sh[3]^2 + mh_v$df.residual))
  # ADNI: coupling with z_CSFfrac, FreeSurfer7 z_lat_vent, z_choroid, z_cc_vol, z_WM
  for (xv in c("z_CSFfrac", "z_lat_vent", "z_choroid", "z_cc_vol", "z_WM")) {
    da_v <- a_c1[complete.cases(a_c1[, c(y, xv, a_m2_terms, "eth3", "site")]), ]
    ma_v <- nlme::lme(as.formula(paste(y, "~", xv, "+ eth3 +", paste(a_m2_terms, collapse=" + "))), random = ~ 1 | site, data = da_v)
    sa <- summary(ma_v)$tTable[xv, ]
    vent_res[[length(vent_res)+1]] <- data.frame(cohort="ADNI", outcome=y, predictor=xv, n=nrow(da_v), beta=sa["Value"], se=sa["Std.Error"], p=sa["p-value"], r2_partial = (sa["t-value"]^2)/(sa["t-value"]^2 + sa["DF"]))
  }
}
vent_df <- bind_rows(vent_res)
write.csv(vent_df, file.path(out, "V2_S2_ventricular_coupling.csv"), row.names = FALSE)
print(vent_df %>% mutate(across(c(beta, se, r2_partial), ~ round(.x, 3)), p = signif(p, 2)))

cat("\n=== PART C: LONGITUDINAL REPEAT-DTI WHITE-MATTER TRAJECTORIES IN HABS-HD (n=2,049 >=2 SCANS) ===\n")
wbv_f_lon <- file.path(S, "HABS_HD_RP_8_Whole_Brain_Volume_Data_BraskieLab_20260501.xlsx")
wbv_lon <- bind_rows(lapply(grep("Included", excel_sheets(wbv_f_lon), value = TRUE), function(sh) {
  read_excel(wbv_f_lon, sheet = sh, col_types = "text")
})) %>%
  transmute(ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
            yr = suppressWarnings(as.numeric(MRI_year)),
            mo = suppressWarnings(as.numeric(MRI_month)),
            sc_mri = sub("Vida1a", "Vida1", Scanner_MRI)) %>%
  filter(!is.na(ID), !is.na(yr)) %>%
  distinct(ID, yr, mo, .keep_all = TRUE)

dti_all <- read_excel(file.path(S, "HABS_HD_RP_8_DTI_ROI_Results.xlsx"), col_types = "text") %>%
  transmute(
    ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
    yr = suppressWarnings(as.numeric(Year)),
    mo = suppressWarnings(as.numeric(Month)),
    prot = Protocol,
    FA_SCR = (suppressWarnings(as.numeric(FA_Superior_corona_radiata_left)) + suppressWarnings(as.numeric(FA_Superior_corona_radiata_right))) / 2,
    FA_PCR = (suppressWarnings(as.numeric(FA_Posterior_corona_radiata_left)) + suppressWarnings(as.numeric(FA_Posterior_corona_radiata_right))) / 2,
    FA_SLF = (suppressWarnings(as.numeric(FA_Superior_longitudinal_fasciculus_left)) + suppressWarnings(as.numeric(FA_Superior_longitudinal_fasciculus_right))) / 2,
    RD_SCR = (suppressWarnings(as.numeric(RD_Superior_corona_radiata_left)) + suppressWarnings(as.numeric(RD_Superior_corona_radiata_right))) / 2,
    RD_PCR = (suppressWarnings(as.numeric(RD_Posterior_corona_radiata_left)) + suppressWarnings(as.numeric(RD_Posterior_corona_radiata_right))) / 2,
    AD_SCR = (suppressWarnings(as.numeric(AD_Superior_corona_radiata_left)) + suppressWarnings(as.numeric(AD_Superior_corona_radiata_right))) / 2,
    AD_PCR = (suppressWarnings(as.numeric(AD_Posterior_corona_radiata_left)) + suppressWarnings(as.numeric(AD_Posterior_corona_radiata_right))) / 2
  ) %>%
  filter(!is.na(ID), !is.na(yr), !is.na(mo), !is.na(FA_SCR),
         FA_SCR > 0, FA_PCR > 0, FA_SLF > 0, RD_SCR > 0, RD_PCR > 0, AD_SCR > 0, AD_PCR > 0) %>%
  left_join(wbv_lon, by = c("ID", "yr", "mo")) %>%
  mutate(
    t_dec = yr + (mo - 0.5) / 12,
    sc_mri = ifelse(is.na(sc_mri) & yr <= 2020, "Skyra",
             ifelse(is.na(sc_mri) & prot == "protocol 1", "Vida1",
             ifelse(is.na(sc_mri) & prot == "protocol 2", "Vida2", sc_mri))),
    proj_FA_l = (FA_SCR + FA_PCR) / 2,
    proj_RD_l = (RD_SCR + RD_PCR) / 2,
    proj_AD_l = (AD_SCR + AD_PCR) / 2,
    proj_AD_RD_ratio = log(((AD_SCR + AD_PCR)/2) / ((RD_SCR + RD_PCR)/2))
  ) %>%
  inner_join(h_c1 %>% dplyr::select(ID, eth3, age_bl = age, female, edu, z_ADI, z_inc), by = "ID") %>%
  arrange(ID, t_dec) %>%
  group_by(ID) %>%
  mutate(t_yr = t_dec - first(t_dec), n_scans = n()) %>%
  ungroup()

# Standardize using baseline scan distribution
bl_stats <- dti_all %>% group_by(ID) %>% slice_head(n = 1) %>% ungroup()
for (v in c("proj_FA_l", "proj_RD_l", "proj_AD_l", "FA_SLF", "proj_AD_RD_ratio")) {
  m0 <- mean(bl_stats[[v]], na.rm = TRUE); s0 <- sd(bl_stats[[v]], na.rm = TRUE)
  dti_all[[paste0("z_", v)]] <- (dti_all[[v]] - m0) / s0
}

cat("Total longitudinal DTI person-scans:", nrow(dti_all),
    "| subjects with >=2 scans:", length(unique(dti_all$ID[dti_all$n_scans >= 2])), "\n")
# STRICT same-hardware & same-protocol subset: Vida1 + protocol 1 ONLY (excludes Vida2 / protocol 2 shift!)
dti_vida_lon <- dti_all %>% filter(sc_mri == "Vida1", prot == "protocol 1") %>%
  group_by(ID) %>% mutate(t_yr_v = t_dec - first(t_dec), n_v = n()) %>% ungroup() %>%
  filter(n_v >= 2)
cat("Strict Vida1 + protocol-1 repeat-DTI subjects:", length(unique(dti_vida_lon$ID)),
    "total repeat scans:", nrow(dti_vida_lon), "\n")
print(table(dti_vida_lon %>% distinct(ID, eth3) %>% pull(eth3)))

lon_dti_res <- list()
for (smp in c("Strict Vida1 + protocol 1 (zero hardware/protocol change)", "All repeat DTI (adjusted for scanner + protocol)")) {
  dl <- if (grepl("^Strict", smp)) {
    dti_vida_lon %>% mutate(time_y = t_yr_v)
  } else {
    dti_all %>% filter(n_scans >= 2, !is.na(sc_mri), !is.na(prot)) %>% mutate(time_y = t_yr)
  }
  sc_term <- if (grepl("^Strict", smp)) "" else " + sc_mri + prot"
  for (yv in c("z_proj_FA_l", "z_proj_RD_l", "z_proj_AD_l", "z_FA_SLF", "z_proj_AD_RD_ratio")) {
    f_lmm <- as.formula(paste(yv, "~ eth3 * time_y + age_bl + female + edu + z_ADI + z_inc", sc_term))
    ml <- nlme::lme(f_lmm, random = ~ 1 | ID, data = dl, method = "REML", na.action = na.omit,
                    control = nlme::lmeControl(opt = "optim"))
    tt <- summary(ml)$tTable
    for (g in c("Black", "Hispanic")) {
      k_int <- paste0("eth3", g)
      k_slp <- paste0("eth3", g, ":time_y")
      lon_dti_res[[length(lon_dti_res)+1]] <- data.frame(
        sample = smp, metric = yv, group = g,
        n_subj = length(unique(dl$ID)), n_obs = nrow(dl),
        baseline_diff_SD = tt[k_int, "Value"], baseline_se = tt[k_int, "Std.Error"], baseline_p = tt[k_int, "p-value"],
        white_annual_slope = tt["time_y", "Value"],
        slope_diff_SD_per_yr = tt[k_slp, "Value"], slope_diff_se = tt[k_slp, "Std.Error"], slope_diff_p = tt[k_slp, "p-value"],
        row.names = NULL
      )
    }
  }
}
S2B_df <- bind_rows(lon_dti_res)
write.csv(S2B_df, file.path(out, "V2_S2B_repeat_dti_trajectories.csv"), row.names = FALSE)
print(S2B_df %>% filter(group == "Black") %>%
        transmute(sample, metric, n_subj, bl = sprintf("%+.3f (p=%.2g)", baseline_diff_SD, baseline_p),
                  w_slp = sprintf("%+.3f/yr", white_annual_slope),
                  slp_diff = sprintf("%+.4f/yr (p=%.2g)", slope_diff_SD_per_yr, slope_diff_p)))

cat("\n=== PART D & E: ZERO-LEAKAGE RACE-NEUTRAL CALIBRATION & LONGITUDINAL PROGNOSIS ===\n")
# Build the 3 zero-leakage CU-referenced indices in HABS-HD and ADNI:
#   1) White_CU_norm: residualized on age + female + edu + z_ICV (+ scanner / site) fit ONLY on White CU (dx=="CN");
#                     standardized by White-CU mean & SD.
#   2) Group_CU_norm: same demographic/technical residualization fit on CU, standardized within each eth3's OWN CU distribution!
#   3) Anat_ROI_Calib (RACE-NEUTRAL, applicable to BOTH HABS-HD & ADNI!):
#                     fit index ~ age + female + edu + z_ICV (+ scanner / site) + z_cross_proj + z_MD_proj + z_CSFfrac
#                     on ALL CU participants pooled WITHOUT eth3! Standardized by pooled-CU SD.
#   4) Anat_Tract_Calib (RACE-NEUTRAL, full JHU SCR/PCR/SLF microstructure + CSFfrac in HABS-HD):
#                     fit index ~ age + female + edu + z_ICV + scanner + 9 SCR/PCR/SLF FA/RD/AD + z_CSFfrac
#                     on ALL CU participants pooled WITHOUT eth3!

build_calibrated_indices <- function(d, co) {
  tech <- if (co == "HABS-HD") c("age", "female", "edu", "z_ICV", "scanner") else c("age", "female", "edu", "z_ICV")
  for (mk in c("ALPS", "PVeD")) {
    yv <- if (co == "ADNI") paste0("z_", mk, "_combat") else paste0("z_", mk)
    # Fallback to z_mk if combat is NA
    d$.y_raw <- if (co == "ADNI") ifelse(!is.na(d[[yv]]), d[[yv]], d[[paste0("z_", mk)]]) else d[[yv]]
    
    # 1. White-CU reference model (strictly fit on White CN!)
    cu_w <- d %>% filter(dx == "CN", eth3 == "White", complete.cases(across(all_of(c(".y_raw", tech)))))
    f_w  <- as.formula(paste(".y_raw ~", paste(clean_terms(cu_w, tech), collapse = " + ")))
    m_w  <- lm(f_w, data = cu_w)
    r_w_all <- d$.y_raw - predict(m_w, newdata = d)
    sd_w <- sd(resid(m_w), na.rm = TRUE); mu_w <- mean(resid(m_w), na.rm = TRUE)
    d[[paste0("norm_WhiteCU_", mk)]] <- (r_w_all - mu_w) / sd_w
    
    # 2. Group-specific CU norm (fit technical covariates on pooled CN, standardize within each group's CN!)
    cu_all <- d %>% filter(dx == "CN", complete.cases(across(all_of(c(".y_raw", tech, "eth3")))))
    f_g <- as.formula(paste(".y_raw ~ eth3 +", paste(clean_terms(cu_all, tech), collapse = " + ")))
    m_g <- lm(f_g, data = cu_all)
    # Remove technical effects AND group-specific CN intercept, scale by group-specific CN SD
    r_g_all <- d$.y_raw - predict(m_g, newdata = d)
    z_grp <- rep(NA_real_, nrow(d))
    for (g in levels(d$eth3)) {
      idx_g <- which(d$eth3 == g)
      idx_g_cu <- which(d$eth3 == g & d$dx == "CN" & !is.na(r_g_all))
      z_grp[idx_g] <- (r_g_all[idx_g] - mean(r_g_all[idx_g_cu])) / sd(r_g_all[idx_g_cu])
    }
    d[[paste0("norm_GroupCU_", mk)]] <- z_grp
    
    # 3. Race-Neutral ROI Biophysical Calibration (NO eth3 used! Uses intrinsic ROI crossing ratio + ROI MD + CSFfrac)
    anat_roi_terms <- c(tech, "z_cross_proj", "z_MD_proj", "z_CSFfrac")
    cu_ar <- d %>% filter(dx == "CN", complete.cases(across(all_of(c(".y_raw", anat_roi_terms)))))
    f_ar  <- as.formula(paste(".y_raw ~", paste(clean_terms(cu_ar, anat_roi_terms), collapse = " + ")))
    m_ar  <- lm(f_ar, data = cu_ar)
    r_ar  <- d$.y_raw - predict(m_ar, newdata = d)
    d[[paste0("norm_RaceNeutralROI_", mk)]] <- (r_ar - mean(resid(m_ar))) / sd(resid(m_ar))
    
    # 4. Race-Neutral Tract Biophysical Calibration (HABS-HD: JHU SCR/PCR/SLF FA/RD/AD + z_cross_proj + z_CSFfrac; NO eth3!)
    if (co == "HABS-HD") {
      anat_tr_terms <- c(tech, "FA_SCR", "FA_PCR", "FA_SLF", "RD_SCR", "RD_PCR", "RD_SLF", "AD_SCR", "AD_PCR", "AD_SLF", "z_cross_proj", "z_CSFfrac")
      cu_tr <- d %>% filter(dx == "CN", complete.cases(across(all_of(c(".y_raw", anat_tr_terms)))))
      f_tr  <- as.formula(paste(".y_raw ~", paste(clean_terms(cu_tr, anat_tr_terms), collapse = " + ")))
      m_tr  <- lm(f_tr, data = cu_tr)
      r_tr  <- d$.y_raw - predict(m_tr, newdata = d)
      d[[paste0("norm_RaceNeutralTract_", mk)]] <- (r_tr - mean(resid(m_tr))) / sd(resid(m_tr))
    }
  }
  d$.y_raw <- NULL
  d
}

h_cal <- build_calibrated_indices(h_c1, "HABS-HD")
a_cal <- build_calibrated_indices(a_c1, "ADNI")

# Save calibrated datasets back into revision_v2 for figures/tables
saveRDS(list(HABS = h_cal, ADNI = a_cal), file.path(out, "calibrated_v2.rds"))

# D1. Longitudinal Clinical Prognosis & Plasma Biomarker Associations (Both Cohorts + Meta-Analysis + Group Interaction)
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

prog_list <- list()
outcomes_prog <- list(
  list(name = "Longitudinal memory slope (dmem)", var = "dmem", type = "lm"),
  list(name = "Incident clinical progression (Cox HR per -1 SD)", var = "cox", type = "cox"),
  list(name = "Longitudinal amyloid accumulation (dCL)", var = "dCL", type = "lm"),
  list(name = "Plasma p-tau217 (log z)", var = "z_log_ptau217", type = "lm"),
  list(name = "Plasma NfL (log z)", var = "z_log_nfl", type = "lm"),
  list(name = "Plasma GFAP (log z)", var = "z_log_gfap", type = "lm")
)

idx_specs <- c("z_ALPS", "norm_RaceNeutralROI_ALPS", "z_PVeD", "norm_RaceNeutralROI_PVeD")

for (os in outcomes_prog) {
  for (ix in idx_specs) {
    # HABS-HD
    cov_h <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc", "spanish")
    if (os$type == "cox") {
      dh <- h_cal %>% filter(!is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
      dh$neg_ix <- -dh[[ix]] # HR per 1-SD LOWER index
      f0 <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      f1 <- as.formula(paste("Surv(time, event) ~ neg_ix * eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      m0 <- coxph(f0, data = dh); m1 <- coxph(f1, data = dh)
      s0 <- summary(m0)$coef["neg_ix", ]
      p_int_h <- anova(m0, m1)$`Pr(>|Chi|)`[2]
      bh <- s0["coef"]; seh <- s0["se(coef)"]; ph <- s0["Pr(>|z|)"]; nh <- m0$n; nevh <- m0$nevent
    } else {
      yv <- os$var
      dh <- h_cal[complete.cases(h_cal[, c(yv, ix, "eth3", cov_h)]), ]
      dh[[yv]] <- zs(dh[[yv]])
      f0 <- as.formula(paste(yv, "~", ix, "+ eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      f1 <- as.formula(paste(yv, "~", ix, "* eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      m0 <- lm(f0, data = dh); m1 <- lm(f1, data = dh)
      s0 <- summary(m0)$coef[ix, ]
      p_int_h <- anova(m0, m1)$`Pr(>F)`[2]
      bh <- s0[1]; seh <- s0[2]; ph <- s0[4]; nh <- nobs(m0); nevh <- NA_integer_
    }
    prog_list[[length(prog_list)+1]] <- data.frame(
      endpoint = os$name, type = os$type, index = ix, cohort = "HABS-HD",
      n = nh, n_events = nevh, beta = bh, se = seh, lo = bh - 1.96*seh, hi = bh + 1.96*seh,
      HR = if (os$type=="cox") exp(bh) else NA_real_,
      HR_lo = if (os$type=="cox") exp(bh - 1.96*seh) else NA_real_,
      HR_hi = if (os$type=="cox") exp(bh + 1.96*seh) else NA_real_,
      p = ph, p_eth_interaction = p_int_h, row.names = NULL
    )
    
    # ADNI
    cov_a <- c("age", "female", "edu", "z_ICV", "scan_year_f")
    if (os$type == "cox") {
      da <- a_cal %>% filter(!is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
      da$neg_ix <- -da[[ix]]
      f0 <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(da, cov_a), collapse = " + "), "+ strata(vendor)"))
      f1 <- as.formula(paste("Surv(time, event) ~ neg_ix * eth3 +", paste(clean_terms(da, cov_a), collapse = " + "), "+ strata(vendor)"))
      m0 <- coxph(f0, data = da); m1 <- coxph(f1, data = da)
      s0 <- summary(m0)$coef["neg_ix", ]
      p_int_a <- anova(m0, m1)$`Pr(>|Chi|)`[2]
      ba <- s0["coef"]; sea <- s0["se(coef)"]; pa <- s0["Pr(>|z|)"]; na <- m0$n; neva <- m0$nevent
    } else {
      yv <- os$var
      da <- a_cal[complete.cases(a_cal[, c(yv, ix, "eth3", cov_a, "site")]), ]
      da[[yv]] <- zs(da[[yv]])
      f0 <- as.formula(paste(yv, "~", ix, "+ eth3 +", paste(clean_terms(da, cov_a), collapse = " + ")))
      f1 <- as.formula(paste(yv, "~", ix, "* eth3 +", paste(clean_terms(da, cov_a), collapse = " + ")))
      m0 <- nlme::lme(f0, random = ~ 1 | site, data = da, method = "ML")
      m1 <- nlme::lme(f1, random = ~ 1 | site, data = da, method = "ML")
      s0 <- summary(m0)$tTable[ix, ]
      p_int_a <- anova(m0, m1)$`p-value`[2]
      ba <- s0["Value"]; sea <- s0["Std.Error"]; pa <- s0["p-value"]; na <- nrow(da); neva <- NA_integer_
    }
    prog_list[[length(prog_list)+1]] <- data.frame(
      endpoint = os$name, type = os$type, index = ix, cohort = "ADNI",
      n = na, n_events = neva, beta = ba, se = sea, lo = ba - 1.96*sea, hi = ba + 1.96*sea,
      HR = if (os$type=="cox") exp(ba) else NA_real_,
      HR_lo = if (os$type=="cox") exp(ba - 1.96*sea) else NA_real_,
      HR_hi = if (os$type=="cox") exp(ba + 1.96*sea) else NA_real_,
      p = pa, p_eth_interaction = p_int_a, row.names = NULL
    )
    
    # 2-cohort Inverse-Variance Meta-Analysis
    mm <- fe_meta(bh, seh, ba, sea)
    prog_list[[length(prog_list)+1]] <- data.frame(
      endpoint = os$name, type = os$type, index = ix, cohort = "Combined Meta-Analysis",
      n = nh + na, n_events = ifelse(os$type=="cox", nevh + neva, NA_integer_),
      beta = mm["beta"], se = mm["se"], lo = mm["lo"], hi = mm["hi"],
      HR = if (os$type=="cox") exp(mm["beta"]) else NA_real_,
      HR_lo = if (os$type=="cox") exp(mm["lo"]) else NA_real_,
      HR_hi = if (os$type=="cox") exp(mm["hi"]) else NA_real_,
      p = mm["p"], p_eth_interaction = mm["p_het"], row.names = NULL
    )
  }
}
S2D_df <- bind_rows(prog_list)
write.csv(S2D_df, file.path(out, "V2_S2D_longitudinal_prognosis.csv"), row.names = FALSE)
cat("2-Cohort Meta-Analytic Longitudinal & Plasma Associations:\n")
print(as_tibble(S2D_df) %>% filter(cohort == "Combined Meta-Analysis") %>%
        transmute(endpoint, index, n, n_events,
                  effect = ifelse(type=="cox", sprintf("HR %.2f [%.2f, %.2f]", HR, HR_lo, HR_hi),
                                  sprintf("b %+.3f [%+.3f, %+.3f]", beta, lo, hi)),
                  p = signif(p, 2)), n = 30)

# E1. Head-to-Head Evaluation of the Norming Strategies at 10th Percentile & Continuous 5%-25% Spectrum!
eval_norm_cutpoint <- function(d, co, smp_label, mk, norm_col, ref_mode, q_cut = 0.10) {
  dd <- d %>% filter(!is.na(.data[[norm_col]]), !is.na(impaired), !is.na(dx))
  # Define cutoff strictly in CU reference group:
  # - For White_CU: q_cut of White CN
  # - For Group_CU: q_cut of each eth3's CN (equivalent to q_cut of standardized norm_GroupCU)
  # - For RaceNeutral: SINGLE race-neutral q_cut of ALL CN pooled (no race label used at threshold!)
  if (ref_mode == "White_CU") {
    thr <- quantile(dd[[norm_col]][dd$dx == "CN" & dd$eth3 == "White"], probs = q_cut, na.rm = TRUE)
    dd$flag <- as.integer(dd[[norm_col]] < thr)
  } else if (ref_mode == "Group_CU") {
    dd$flag <- NA_integer_
    for (g in levels(dd$eth3)) {
      tg <- quantile(dd[[norm_col]][dd$dx == "CN" & dd$eth3 == g], probs = q_cut, na.rm = TRUE)
      idx <- which(dd$eth3 == g)
      dd$flag[idx] <- as.integer(dd[[norm_col]][idx] < tg)
    }
  } else {
    thr <- quantile(dd[[norm_col]][dd$dx == "CN"], probs = q_cut, na.rm = TRUE)
    dd$flag <- as.integer(dd[[norm_col]] < thr)
  }
  
  # Exact Clopper-Pearson binomial CI + Fisher test vs White within impaired & CU
  out_rows <- list()
  for (imp_val in c(0, 1)) {
    sub_i <- dd %>% filter(impaired == imp_val)
    w_sub <- sub_i %>% filter(eth3 == "White")
    for (g in c("White", "Black", "Hispanic")) {
      g_sub <- sub_i %>% filter(eth3 == g)
      if (nrow(g_sub) < 5) next
      k <- sum(g_sub$flag == 1); n_g <- nrow(g_sub)
      bt <- binom.test(k, n_g)
      p_fish <- if (g == "White") NA_real_ else {
        mat <- matrix(c(k, n_g - k, sum(w_sub$flag == 1), nrow(w_sub) - sum(w_sub$flag == 1)), nrow = 2)
        fisher.test(mat)$p.value
      }
      out_rows[[length(out_rows)+1]] <- data.frame(
        cohort = co, sample = smp_label, marker = mk, strategy = ref_mode,
        cutoff_pct = round(100 * q_cut), impaired = imp_val, group = g,
        n = n_g, k_flagged = k, pct_flagged = 100 * k / n_g,
        lo_pct = 100 * bt$conf.int[1], hi_pct = 100 * bt$conf.int[2],
        p_vs_white = p_fish, row.names = NULL
      )
    }
  }
  bind_rows(out_rows)
}

norm_specs <- list(
  list(mode = "White_CU",          col_prefix = "norm_WhiteCU_",          hk = TRUE, ak = TRUE),
  list(mode = "Group_CU",          col_prefix = "norm_GroupCU_",          hk = TRUE, ak = TRUE),
  list(mode = "RaceNeutral_ROI",   col_prefix = "norm_RaceNeutralROI_",   hk = TRUE, ak = TRUE),
  list(mode = "RaceNeutral_Tract", col_prefix = "norm_RaceNeutralTract_", hk = TRUE, ak = FALSE)
)

cut10_list <- list()
curve_list <- list()
hv_cal <- h_cal %>% filter(scanner == "Vida1")

# Pooled IPD (HABS-HD Vida1 + ADNI) for well-powered impaired evaluation
ipd_cols <- c("cohort", "eth3", "dx", "impaired", "time", "event", "dmem",
              "norm_WhiteCU_ALPS", "norm_GroupCU_ALPS", "norm_RaceNeutralROI_ALPS",
              "norm_WhiteCU_PVeD", "norm_GroupCU_PVeD", "norm_RaceNeutralROI_PVeD")
ipd_cal <- bind_rows(hv_cal[, ipd_cols], a_cal[, ipd_cols])

for (mk in c("ALPS", "PVeD")) {
  for (ns in norm_specs) {
    nc <- paste0(ns$col_prefix, mk)
    for (qc in seq(0.05, 0.25, by = 0.025)) {
      if (ns$hk) {
        r_hv <- eval_norm_cutpoint(hv_cal, "HABS-HD", "HABS-HD Vida1", mk, nc, ns$mode, qc)
        curve_list[[length(curve_list)+1]] <- r_hv
        if (abs(qc - 0.10) < 1e-6) cut10_list[[length(cut10_list)+1]] <- r_hv
      }
      if (ns$ak) {
        r_ad <- eval_norm_cutpoint(a_cal, "ADNI", "ADNI all", mk, nc, ns$mode, qc)
        r_ip <- eval_norm_cutpoint(ipd_cal, "Combined IPD", "HABS-HD Vida1 + ADNI", mk, nc, ns$mode, qc)
        curve_list[[length(curve_list)+1]] <- r_ad
        curve_list[[length(curve_list)+1]] <- r_ip
        if (abs(qc - 0.10) < 1e-6) {
          cut10_list[[length(cut10_list)+1]] <- r_ad
          cut10_list[[length(cut10_list)+1]] <- r_ip
        }
      }
    }
  }
}

S2E_df <- bind_rows(cut10_list)
S2F_df <- bind_rows(curve_list)
write.csv(S2E_df, file.path(out, "V2_S2E_norming_10pct_comparison.csv"), row.names = FALSE)
write.csv(S2F_df, file.path(out, "V2_S2F_continuous_cutoffs_5to25.csv"), row.names = FALSE)

cat("\n10th-Percentile Flagging Among Cognitively Impaired Participants (White_CU vs Group_CU vs RaceNeutral):\n")
print(as_tibble(S2E_df) %>% filter(impaired == 1, sample %in% c("HABS-HD Vida1", "HABS-HD Vida1 + ADNI")) %>%
        transmute(sample, marker, strategy, group, n,
                  flagged = sprintf("%d/%d (%.1f%%)", k_flagged, n, pct_flagged),
                  p_vs_white = ifelse(is.na(p_vs_white), "-", sprintf("%.4f", p_vs_white))),
      n = 50)

# E2. Longitudinal Reclassification (NRI) for Incident Clinical Progression & Cognitive Impairment in Black Participants!
compute_nri_binary <- function(y_case, flag_old, flag_new) {
  ok <- !is.na(y_case) & !is.na(flag_old) & !is.na(flag_new)
  y <- y_case[ok]; f0 <- flag_old[ok]; f1 <- flag_new[ok]
  cases <- which(y == 1); ctrls <- which(y == 0)
  up_case   <- mean(f1[cases] == 1 & f0[cases] == 0)
  down_case <- mean(f1[cases] == 0 & f0[cases] == 1)
  up_ctrl   <- mean(f1[ctrls] == 1 & f0[ctrls] == 0)
  down_ctrl <- mean(f1[ctrls] == 0 & f0[ctrls] == 1)
  nri_events    <- up_case - down_case
  nri_nonevents <- down_ctrl - up_ctrl
  nri_total     <- nri_events + nri_nonevents
  # Asymptotic SE of event + non-event NRI (Pencina et al. Stat Med 2008)
  se_ev  <- sqrt(max((up_case + down_case - nri_events^2) / length(cases), 1e-8))
  se_nev <- sqrt(max((up_ctrl + down_ctrl - nri_nonevents^2) / length(ctrls), 1e-8))
  se_tot <- sqrt(se_ev^2 + se_nev^2)
  p_tot  <- 2 * pnorm(-abs(nri_total / se_tot))
  data.frame(
    n_cases = length(cases), n_controls = length(ctrls),
    sens_old_pct = 100 * mean(f0[cases] == 1), sens_new_pct = 100 * mean(f1[cases] == 1),
    fpr_old_pct  = 100 * mean(f0[ctrls] == 1), fpr_new_pct  = 100 * mean(f1[ctrls] == 1),
    NRI_events_pct = 100 * nri_events, NRI_nonevents_pct = 100 * nri_nonevents,
    NRI_total_pct = 100 * nri_total, NRI_se_pct = 100 * se_tot, p_NRI = p_tot
  )
}

nri_list <- list()
# Evaluate NRI among Black participants at 15th-percentile & 10th-percentile screening cutoffs
for (qc in c(0.10, 0.15, 0.20)) {
  for (mk in c("ALPS", "PVeD")) {
    # 1) HABS-HD Vida1 Black participants: Cognitive impairment & Incident progression
    c_old <- paste0("norm_WhiteCU_", mk)
    for (new_nm in c("RaceNeutral_ROI", "RaceNeutral_Tract", "Group_CU")) {
      c_new <- switch(new_nm,
                      RaceNeutral_ROI   = paste0("norm_RaceNeutralROI_", mk),
                      RaceNeutral_Tract = paste0("norm_RaceNeutralTract_", mk),
                      Group_CU          = paste0("norm_GroupCU_", mk))
      thr_old <- quantile(hv_cal[[c_old]][hv_cal$dx=="CN" & hv_cal$eth3=="White"], qc, na.rm=TRUE)
      thr_new <- if (new_nm == "Group_CU") {
        quantile(hv_cal[[c_new]][hv_cal$dx=="CN" & hv_cal$eth3=="Black"], qc, na.rm=TRUE)
      } else {
        quantile(hv_cal[[c_new]][hv_cal$dx=="CN"], qc, na.rm=TRUE)
      }
      db_v <- hv_cal %>% filter(eth3 == "Black")
      f_old <- as.integer(db_v[[c_old]] < thr_old)
      f_new <- as.integer(db_v[[c_new]] < thr_new)
      nri_imp <- compute_nri_binary(db_v$impaired, f_old, f_new) %>%
        mutate(sample="HABS-HD Vida1 (Black)", endpoint="Cognitive impairment", marker=mk, new_strategy=new_nm, cutoff_pct=round(100*qc), .before=1)
      nri_list[[length(nri_list)+1]] <- nri_imp
      if (sum(db_v$event == 1, na.rm=TRUE) >= 15) {
        nri_ev <- compute_nri_binary(db_v$event, f_old, f_new) %>%
          mutate(sample="HABS-HD Vida1 (Black)", endpoint="Incident clinical progression", marker=mk, new_strategy=new_nm, cutoff_pct=round(100*qc), .before=1)
        nri_list[[length(nri_list)+1]] <- nri_ev
      }
    }
    # 2) Combined IPD (HABS-HD Vida1 + ADNI) Black participants: Cognitive impairment & Incident progression
    for (new_nm in c("RaceNeutral_ROI", "Group_CU")) {
      c_new <- ifelse(new_nm=="RaceNeutral_ROI", paste0("norm_RaceNeutralROI_", mk), paste0("norm_GroupCU_", mk))
      thr_old_ipd <- quantile(ipd_cal[[c_old]][ipd_cal$dx=="CN" & ipd_cal$eth3=="White"], qc, na.rm=TRUE)
      thr_new_ipd <- if (new_nm == "Group_CU") {
        quantile(ipd_cal[[c_new]][ipd_cal$dx=="CN" & ipd_cal$eth3=="Black"], qc, na.rm=TRUE)
      } else {
        quantile(ipd_cal[[c_new]][ipd_cal$dx=="CN"], qc, na.rm=TRUE)
      }
      db_ipd <- ipd_cal %>% filter(eth3 == "Black")
      f_old <- as.integer(db_ipd[[c_old]] < thr_old_ipd)
      f_new <- as.integer(db_ipd[[c_new]] < thr_new_ipd)
      nri_list[[length(nri_list)+1]] <- compute_nri_binary(db_ipd$impaired, f_old, f_new) %>%
        mutate(sample="Combined IPD (Black)", endpoint="Cognitive impairment", marker=mk, new_strategy=new_nm, cutoff_pct=round(100*qc), .before=1)
      nri_list[[length(nri_list)+1]] <- compute_nri_binary(db_ipd$event, f_old, f_new) %>%
        mutate(sample="Combined IPD (Black)", endpoint="Incident clinical progression", marker=mk, new_strategy=new_nm, cutoff_pct=round(100*qc), .before=1)
    }
  }
}
NRI_df <- bind_rows(nri_list)
write.csv(NRI_df, file.path(out, "V2_S2G_reclassification_NRI.csv"), row.names = FALSE)
cat("\nReclassification (NRI) in Black Participants (10% and 15% cutoffs):\n")
print(as_tibble(NRI_df) %>% filter(cutoff_pct %in% c(10, 15)) %>%
        transmute(sample, endpoint, marker, new_strategy, cutoff_pct,
                  cases_ctrl = paste0(n_cases, "/", n_controls),
                  sens = sprintf("%.1f%% -> %.1f%%", sens_old_pct, sens_new_pct),
                  fpr  = sprintf("%.1f%% -> %.1f%%", fpr_old_pct, fpr_new_pct),
                  NRI  = sprintf("%+.1f%% (p=%.3g)", NRI_total_pct, p_NRI)),
      n = 40)

cat("\n03_mechanism_and_calibration.R completed successfully!\n")
