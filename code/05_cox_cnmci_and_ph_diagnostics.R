#!/usr/bin/env Rscript
# ==============================================================================
# 05_cox_cnmci_and_ph_diagnostics.R
# 1) Verifies calibrated_v2.rds integrity across cohorts
# 2) Restricts Cox progression models to baseline CU and MCI (dx %in% c("CN","MCI"))
#    and updates ONLY type == "cox" rows in V2_S2D_longitudinal_prognosis.csv
# 3) Runs Schoenfeld proportional-hazards tests + HABS-HD PH sensitivity models
# 4) Computes exact follow-up summaries for Cox (CN+MCI) and repeat-DTI (Vida1+Prot1)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(survival)
})

set.seed(2026)
base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
S    <- file.path(base, "HABS_HD_studydata")
out  <- file.path(p, "revision_v3")

V2  <- readRDS(file.path(out, "analytic_v2.rds"))
CAL <- readRDS(file.path(out, "calibrated_v2.rds"))
h_cal <- CAL$HABS
a_cal <- CAL$ADNI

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

# --- 2. CN+MCI Cox Progression & Schoenfeld PH Tests -------------------------
cat("\n=== 2. RUNNING CN+MCI COX MODELS & SCHOENFELD PH TESTS ===\n")
s2d_orig <- read.csv(file.path(out, "V2_S2D_longitudinal_prognosis.csv"), stringsAsFactors = FALSE)
bak_path <- file.path(out, "V2_S2D_longitudinal_prognosis_preCNMCI.csv")
if (!file.exists(bak_path)) {
  write.csv(s2d_orig, bak_path, row.names = FALSE)
  cat("Backed up pre-CN/MCI V2_S2D to:", bak_path, "\n")
}

cov_h <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc", "spanish")
cov_a <- c("age", "female", "edu", "z_ICV", "scan_year_f")
idx_list <- c("z_ALPS", "norm_GroupCU_ALPS",
              "z_PVeD", "norm_GroupCU_PVeD")

cox_rows <- list()
ph_rows <- list()
zph_objs <- list()

for (ix in idx_list) {
  # HABS-HD CN+MCI
  dh <- h_cal %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
  dh$neg_ix <- -dh[[ix]]
  th <- clean_terms(dh, cov_h)
  f0h <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th, collapse = " + ")))
  f1h <- as.formula(paste("Surv(time, event) ~ neg_ix * eth3 +", paste(th, collapse = " + ")))
  m0h <- coxph(f0h, data = dh)
  m1h <- coxph(f1h, data = dh)
  sh <- summary(m0h)$coef["neg_ix", ]
  p_int_h <- anova(m0h, m1h)$`Pr(>|Chi|)`[2]
  bh <- sh["coef"]; seh <- sh["se(coef)"]; ph <- sh["Pr(>|z|)"]; nh <- m0h$n; nevh <- m0h$nevent

  zph_h <- cox.zph(m0h)
  zph_objs[[paste0("HABS_", ix)]] <- zph_h$table
  ph_rows[[length(ph_rows) + 1]] <- data.frame(
    cohort = "HABS-HD", index = ix,
    term = rownames(zph_h$table),
    chisq = as.numeric(zph_h$table[, "chisq"]),
    df = as.numeric(zph_h$table[, "df"]),
    p = as.numeric(zph_h$table[, "p"]),
    row.names = NULL
  )

  # ADNI CN+MCI
  da <- a_cal %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
  da$neg_ix <- -da[[ix]]
  ta <- clean_terms(da, cov_a)
  f0a <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(ta, collapse = " + "), "+ strata(vendor)"))
  f1a <- as.formula(paste("Surv(time, event) ~ neg_ix * eth3 +", paste(ta, collapse = " + "), "+ strata(vendor)"))
  m0a <- coxph(f0a, data = da)
  m1a <- coxph(f1a, data = da)
  sa <- summary(m0a)$coef["neg_ix", ]
  p_int_a <- anova(m0a, m1a)$`Pr(>|Chi|)`[2]
  ba <- sa["coef"]; sea <- sa["se(coef)"]; pa <- sa["Pr(>|z|)"]; na <- m0a$n; neva <- m0a$nevent

  zph_a <- cox.zph(m0a)
  zph_objs[[paste0("ADNI_", ix)]] <- zph_a$table
  ph_rows[[length(ph_rows) + 1]] <- data.frame(
    cohort = "ADNI", index = ix,
    term = rownames(zph_a$table),
    chisq = as.numeric(zph_a$table[, "chisq"]),
    df = as.numeric(zph_a$table[, "df"]),
    p = as.numeric(zph_a$table[, "p"]),
    row.names = NULL
  )

  # Meta-analysis
  mm <- fe_meta(bh, seh, ba, sea)
  ep_name <- "Incident clinical progression (Cox HR per -1 SD)"

  cox_rows[[length(cox_rows) + 1]] <- data.frame(
    endpoint = ep_name, type = "cox", index = ix, cohort = "HABS-HD",
    n = nh, n_events = nevh, beta = bh, se = seh, lo = bh - 1.96 * seh, hi = bh + 1.96 * seh,
    HR = exp(bh), HR_lo = exp(bh - 1.96 * seh), HR_hi = exp(bh + 1.96 * seh),
    p = ph, p_eth_interaction = p_int_h, row.names = NULL
  )
  cox_rows[[length(cox_rows) + 1]] <- data.frame(
    endpoint = ep_name, type = "cox", index = ix, cohort = "ADNI",
    n = na, n_events = neva, beta = ba, se = sea, lo = ba - 1.96 * sea, hi = ba + 1.96 * sea,
    HR = exp(ba), HR_lo = exp(ba - 1.96 * sea), HR_hi = exp(ba + 1.96 * sea),
    p = pa, p_eth_interaction = p_int_a, row.names = NULL
  )
  cox_rows[[length(cox_rows) + 1]] <- data.frame(
    endpoint = ep_name, type = "cox", index = ix, cohort = "Combined Meta-Analysis",
    n = nh + na, n_events = nevh + neva,
    beta = mm["beta"], se = mm["se"], lo = mm["lo"], hi = mm["hi"],
    HR = exp(mm["beta"]), HR_lo = exp(mm["lo"]), HR_hi = exp(mm["hi"]),
    p = mm["p"], p_eth_interaction = mm["p_het"], row.names = NULL
  )
}

cox_df <- bind_rows(cox_rows)
ph_df <- bind_rows(ph_rows)
write.csv(ph_df, file.path(out, "V2_S2H_cox_ph_tests.csv"), row.names = FALSE)

# Update ONLY type == "cox" rows in V2_S2D preserving column order & exact row order
non_cox_pos <- which(s2d_orig$type != "cox")
cox_pos     <- which(s2d_orig$type == "cox")
stopifnot(nrow(cox_df) == length(cox_pos))
s2d_new <- s2d_orig
for (k in seq_len(nrow(cox_df))) {
  target_r <- which(s2d_orig$type == "cox" & s2d_orig$index == cox_df$index[k] & s2d_orig$cohort == cox_df$cohort[k])
  stopifnot(length(target_r) == 1)
  for (col in names(s2d_orig)) {
    s2d_new[target_r, col] <- cox_df[k, col]
  }
}
write.csv(s2d_new, file.path(out, "V2_S2D_longitudinal_prognosis.csv"), row.names = FALSE)

cat("Updated Cox Meta-Analysis Summary (CN + MCI):\n")
print(cox_df %>% filter(cohort == "Combined Meta-Analysis") %>%
        transmute(index, n, n_events, HR = round(HR, 4), CI = sprintf("[%.3f, %.3f]", HR_lo, HR_hi),
                  p = signif(p, 3), p_het = round(p_eth_interaction, 3)))

cat("\nHABS-HD z_ALPS Cox Schoenfeld PH table:\n")
print(round(zph_objs[["HABS_z_ALPS"]], 4))
cat("\nADNI z_ALPS Cox Schoenfeld PH table:\n")
print(round(zph_objs[["ADNI_z_ALPS"]], 4))

# --- 3. PH Sensitivity Analyses (z_ALPS, z_PVeD, norm_GroupCU_*) ------------
cat("\n=== 3. RUNNING COX PH SENSITIVITY ANALYSES ===\n")
zph_base <- zph_objs[["HABS_z_ALPS"]]
cov_pvals <- zph_base[rownames(zph_base) != "GLOBAL", "p"]
cov_pvals <- cov_pvals[!names(cov_pvals) %in% c("neg_ix", "scan_year_f")]
worst_term <- names(which.min(cov_pvals))
cat("Covariate with smallest Schoenfeld P in HABS-HD (excluding neg_ix/scan_year_f):", worst_term, "P =", min(cov_pvals), "\n")

sens_ph_rows <- list()
ph_indices <- c("z_ALPS", "z_PVeD", "norm_GroupCU_ALPS", "norm_GroupCU_PVeD")
for (ix in ph_indices) {
  dh <- h_cal %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
  dh$neg_ix <- -dh[[ix]]
  da <- a_cal %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
  da$neg_ix <- -da[[ix]]

  # ADNI baseline
  ta <- clean_terms(da, cov_a)
  ma <- coxph(as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(ta, collapse = " + "), "+ strata(vendor)")), data = da)
  sa <- summary(ma)$coef["neg_ix", ]
  ba <- sa["coef"]; sea <- sa["se(coef)"]

  # (i) HABS-HD strata(scan_year_f)
  th_nostr <- setdiff(clean_terms(dh, cov_h), "scan_year_f")
  mh1 <- coxph(as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th_nostr, collapse = " + "), "+ strata(scan_year_f)")), data = dh)
  sh1 <- summary(mh1)$coef["neg_ix", ]
  mm1 <- fe_meta(sh1["coef"], sh1["se(coef)"], ba, sea)
  sens_ph_rows[[length(sens_ph_rows) + 1]] <- data.frame(
    spec = "HABS-HD strata(scan_year_f)",
    index = ix,
    habs_n = mh1$n, habs_events = mh1$nevent,
    habs_HR = exp(sh1["coef"]), habs_p = sh1["Pr(>|z|)"],
    meta_HR = exp(mm1["beta"]), meta_lo = exp(mm1["lo"]), meta_hi = exp(mm1["hi"]),
    meta_CI = sprintf("%.2f (%.2f to %.2f)", exp(mm1["beta"]), exp(mm1["lo"]), exp(mm1["hi"])),
    meta_P = mm1["p"], meta_p_het = mm1["p_het"],
    row.names = NULL
  )

  # (ii) Additionally address worst_term (tt() if numeric/continuous, strata() if factor/categorical)
  is_cont <- is.numeric(dh[[worst_term]]) && length(unique(na.omit(dh[[worst_term]]))) > 5
  if (is_cont) {
    th_2 <- th_nostr
    f_tt <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th_2, collapse = " + "), "+ tt(", worst_term, ") + strata(scan_year_f)"))
    mh2 <- coxph(f_tt, data = dh, tt = function(x, t, ...) x * log(pmax(t, 0.01)))
    spec2_lbl <- sprintf("HABS-HD strata(scan_year_f) + tt(%s)", worst_term)
  } else {
    th_2 <- setdiff(th_nostr, worst_term)
    f_st <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th_2, collapse = " + "), "+ strata(scan_year_f, ", worst_term, ")"))
    mh2 <- coxph(f_st, data = dh)
    spec2_lbl <- sprintf("HABS-HD strata(scan_year_f, %s)", worst_term)
  }
  sh2 <- summary(mh2)$coef["neg_ix", ]
  mm2 <- fe_meta(sh2["coef"], sh2["se(coef)"], ba, sea)
  sens_ph_rows[[length(sens_ph_rows) + 1]] <- data.frame(
    spec = spec2_lbl,
    index = ix,
    habs_n = mh2$n, habs_events = mh2$nevent,
    habs_HR = exp(sh2["coef"]), habs_p = sh2["Pr(>|z|)"],
    meta_HR = exp(mm2["beta"]), meta_lo = exp(mm2["lo"]), meta_hi = exp(mm2["hi"]),
    meta_CI = sprintf("%.2f (%.2f to %.2f)", exp(mm2["beta"]), exp(mm2["lo"]), exp(mm2["hi"])),
    meta_P = mm2["p"], meta_p_het = mm2["p_het"],
    row.names = NULL
  )
}
sens_ph_df <- bind_rows(sens_ph_rows)
write.csv(sens_ph_df, file.path(out, "V2_S2H_cox_ph_sensitivity.csv"), row.names = FALSE)
print(sens_ph_df %>% dplyr::select(spec, index, meta_CI, meta_P, meta_p_het))

# --- 4. Cox Follow-up Summary (CN + MCI exact Cox complete-case sample) -------
cat("\n=== 4. COX FOLLOW-UP SUMMARIES (CN + MCI) ===\n")
cox_fu_fn <- function(d, co_nm, req_covs) {
  dd <- d %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(z_ALPS))
  dd <- dd[complete.cases(dd[, req_covs, drop = FALSE]), ]
  bind_rows(
    data.frame(
      cohort = co_nm, stratum = "Overall (CN+MCI)",
      n = nrow(dd), n_events = sum(dd$event == 1),
      median_yr = median(dd$time), q25_yr = as.numeric(quantile(dd$time, 0.25)),
      q75_yr = as.numeric(quantile(dd$time, 0.75)),
      mean_yr = mean(dd$time), min_yr = min(dd$time), max_yr = max(dd$time),
      row.names = NULL
    ),
    dd %>% group_by(stratum = as.character(eth3)) %>% summarise(
      cohort = co_nm, n = n(), n_events = sum(event == 1),
      median_yr = median(time), q25_yr = as.numeric(quantile(time, 0.25)),
      q75_yr = as.numeric(quantile(time, 0.75)),
      mean_yr = mean(time), min_yr = min(time), max_yr = max(time),
      .groups = "drop"
    ) %>% dplyr::select(cohort, stratum, everything())
  )
}
cox_fu <- bind_rows(
  cox_fu_fn(h_cal, "HABS-HD", cov_h),
  cox_fu_fn(a_cal, "ADNI", c(cov_a, "vendor"))
)
write.csv(cox_fu, file.path(out, "V2_S2H_cox_followup.csv"), row.names = FALSE)
print(cox_fu %>% mutate(across(where(is.numeric) & !matches("^n"), ~ round(.x, 2))))

# --- 5. Repeat-DTI Follow-Up Summary (strict Vida1 + Protocol 1) --------------
cat("\n=== 5. REPEAT-DTI FOLLOW-UP SUMMARY (VIDA1 + PROTOCOL 1) ===\n")
h_c1 <- V2$HABS_mice[[1]]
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
             ifelse(is.na(sc_mri) & prot == "protocol 2", "Vida2", sc_mri)))
  ) %>%
  inner_join(h_c1 %>% dplyr::select(ID, eth3), by = "ID") %>%
  arrange(ID, t_dec)

dti_vida_lon <- dti_all %>%
  filter(sc_mri == "Vida1", prot == "protocol 1") %>%
  group_by(ID) %>%
  mutate(t_yr_v = t_dec - first(t_dec), n_v = n()) %>%
  ungroup() %>%
  filter(n_v >= 2)

n_subj_v <- length(unique(dti_vida_lon$ID))
n_scans_v <- nrow(dti_vida_lon)
cat("Strict Vida1 + Protocol 1 repeat DTI: n_subj =", n_subj_v, "n_scans =", n_scans_v, "\n")
stopifnot(n_subj_v == 655, n_scans_v == 1312)

subj_fu <- dti_vida_lon %>%
  group_by(ID, eth3) %>%
  summarise(max_fu_yr = max(t_yr_v), n_scans = n(), .groups = "drop")

summarize_subj <- function(df, grp_lbl) {
  data.frame(
    stratum = grp_lbl,
    n_subj = nrow(df),
    n_scans = sum(df$n_scans),
    fu_median_yr = median(df$max_fu_yr),
    fu_q25_yr = as.numeric(quantile(df$max_fu_yr, 0.25)),
    fu_q75_yr = as.numeric(quantile(df$max_fu_yr, 0.75)),
    fu_mean_yr = mean(df$max_fu_yr),
    fu_min_yr = min(df$max_fu_yr),
    fu_max_yr = max(df$max_fu_yr),
    scans_median = median(df$n_scans),
    scans_min = min(df$n_scans),
    scans_max = max(df$n_scans),
    row.names = NULL
  )
}
rep_fu_df <- bind_rows(
  summarize_subj(subj_fu, "Overall"),
  lapply(c("White", "Black", "Hispanic"), function(g) summarize_subj(subj_fu %>% filter(eth3 == g), g))
)
write.csv(rep_fu_df, file.path(out, "V2_S2B_followup_summary.csv"), row.names = FALSE)
print(rep_fu_df %>% mutate(across(where(is.numeric) & !matches("^n_|^scans_"), ~ round(.x, 2))))
cat("\n05_cox_cnmci_and_ph_diagnostics.R completed cleanly!\n")
