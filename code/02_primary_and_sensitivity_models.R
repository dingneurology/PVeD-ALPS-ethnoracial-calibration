# ==============================================================================
# 02_primary_and_sensitivity_models.R
# Step 1B: Rigorous re-estimation of sequential models, MICE Rubin's rules,
#          Propensity-Score Overlap Weighting + RCS age, ADNI LME (1|site) +
#          ComBat + vendor/Rank-INT/HC3, Vida-only biophysical variance
#          decomposition, slope invariance, and gap-free BH-FDR.
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(splines)
  library(nlme)
  library(nnet)
  library(MASS)
})

set.seed(2026)
base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
out  <- file.path(p, "revision_v3")

V2 <- readRDS(file.path(out, "analytic_v2.rds"))
H <- V2$HABS; A <- V2$ADNI
H_mice <- V2$HABS_mice; A_mice <- V2$ADNI_mice

# ---------------- Statistical Helpers (Exact nobs, HC3, Rubin's Rules) --------
hc3_vcov <- function(m, w = NULL) {
  X <- model.matrix(m)
  ok <- !is.na(coef(m))
  X <- X[, ok, drop = FALSE]
  e <- resid(m)
  if (!is.null(w)) {
    sw <- sqrt(w)
    Xw <- X * sw
    XtX_inv <- qr.solve(crossprod(Xw))
    # Weighted hat values: diag(Xw (Xw'Xw)^-1 Xw')
    h <- rowSums((Xw %*% XtX_inv) * Xw)
    h <- pmin(h, 0.99)
    meat <- crossprod(X * (w * e / (1 - h)))
    V <- XtX_inv %*% meat %*% XtX_inv
  } else {
    XtX_inv <- qr.solve(crossprod(X))
    h <- pmin(hatvalues(m), 0.99)
    meat <- crossprod(X * (e / (1 - h)))
    V <- XtX_inv %*% meat %*% XtX_inv
  }
  V
}

clean_terms <- function(d, terms) {
  keep <- sapply(terms, function(t) {
    # handle function terms like ns(age, 4)
    vname <- gsub("^ns\\(([^,]+),.*\\)$", "\\1", t)
    if (!vname %in% names(d)) return(FALSE)
    length(unique(na.omit(d[[vname]]))) > 1
  })
  terms[keep]
}

raw_vars <- function(terms) {
  unique(gsub("^ns\\(([^,]+),.*\\)$", "\\1", terms))
}

fit_ols_eth <- function(d, y, terms, label, hc3 = FALSE, weights_col = NULL) {
  rv <- c(y, "eth3", raw_vars(terms), weights_col)
  dd <- d[complete.cases(d[, rv, drop = FALSE]), ]
  dd <- droplevels(dd[dd$eth3 %in% names(which(table(dd$eth3) >= 15)), ])
  if (nlevels(dd$eth3) < 2) return(NULL)
  t2 <- clean_terms(dd, terms)
  f <- as.formula(paste(y, "~ eth3 +", paste(t2, collapse = " + ")))
  if (!is.null(weights_col)) {
    dd$.w_tmp <- dd[[weights_col]]
    m <- lm(f, data = dd, weights = .w_tmp)
    V <- hc3_vcov(m, w = dd$.w_tmp)
  } else {
    m <- lm(f, data = dd)
    V <- if (hc3) hc3_vcov(m) else vcov(m)
  }
  b <- coef(m); ok <- !is.na(b); b <- b[ok]
  se <- sqrt(diag(V)); names(se) <- names(b)
  df_r <- m$df.residual
  ks <- intersect(c("eth3Black", "eth3Hispanic"), names(b))
  if (length(ks) == 0) return(NULL)
  tval <- b[ks] / se[ks]
  pval <- 2 * pt(-abs(tval), df = df_r)
  crit <- qt(0.975, df = df_r)
  data.frame(
    model = label, outcome = y, group = sub("^eth3", "", ks),
    n = nobs(m),
    n_white = sum(dd$eth3 == "White"),
    n_group = as.vector(table(dd$eth3)[sub("^eth3", "", ks)]),
    beta = as.numeric(b[ks]), se = as.numeric(se[ks]),
    lo = as.numeric(b[ks] - crit * se[ks]), hi = as.numeric(b[ks] + crit * se[ks]),
    p = as.numeric(pval), rank_deficit = ncol(model.matrix(m)) - m$rank,
    row.names = NULL
  )
}

fit_lme_eth <- function(d, y, terms, rand_var, label) {
  rv <- c(y, "eth3", raw_vars(terms), rand_var)
  dd <- d[complete.cases(d[, rv, drop = FALSE]), ]
  dd <- droplevels(dd[dd$eth3 %in% names(which(table(dd$eth3) >= 15)), ])
  if (nlevels(dd$eth3) < 2) return(NULL)
  t2 <- clean_terms(dd, terms)
  f_fix <- as.formula(paste(y, "~ eth3 +", paste(t2, collapse = " + ")))
  f_rnd <- as.formula(paste("~ 1 |", rand_var))
  m <- tryCatch(
    nlme::lme(fixed = f_fix, random = f_rnd, data = dd, method = "REML",
              control = nlme::lmeControl(opt = "optim", maxIter = 200)),
    error = function(e) NULL
  )
  if (is.null(m)) return(NULL)
  tt <- summary(m)$tTable
  ks <- intersect(c("eth3Black", "eth3Hispanic"), rownames(tt))
  crit <- qt(0.975, df = tt[ks, "DF"])
  data.frame(
    model = label, outcome = y, group = sub("^eth3", "", ks),
    n = nrow(dd),
    n_white = sum(dd$eth3 == "White"),
    n_group = as.vector(table(dd$eth3)[sub("^eth3", "", ks)]),
    beta = as.numeric(tt[ks, "Value"]), se = as.numeric(tt[ks, "Std.Error"]),
    lo = as.numeric(tt[ks, "Value"] - crit * tt[ks, "Std.Error"]),
    hi = as.numeric(tt[ks, "Value"] + crit * tt[ks, "Std.Error"]),
    p = as.numeric(tt[ks, "p-value"]), rank_deficit = 0L,
    row.names = NULL
  )
}

# Rubin's Rules pooling across M=20 imputed datasets (Barnard & Rubin 1999 df)
pool_mice_eth <- function(imp_list, y, terms, label, subset_fn = NULL, use_lme = FALSE, rand_var = "site") {
  M <- length(imp_list)
  fits <- lapply(imp_list, function(dm) {
    if (!is.null(subset_fn)) dm <- subset_fn(dm)
    # Keep ONLY observed outcome y!
    dm <- dm[!is.na(dm[[y]]), ]
    if (use_lme) fit_lme_eth(dm, y, terms, rand_var, label) else fit_ols_eth(dm, y, terms, label)
  })
  grps <- unique(unlist(lapply(fits, function(x) x$group)))
  bind_rows(lapply(grps, function(g) {
    q_m <- sapply(fits, function(x) x$beta[x$group == g])
    u_m <- sapply(fits, function(x) (x$se[x$group == g])^2)
    n_obs <- fits[[1]]$n[fits[[1]]$group == g]
    n_w   <- fits[[1]]$n_white[fits[[1]]$group == g]
    n_g   <- fits[[1]]$n_group[fits[[1]]$group == g]
    q_bar <- mean(q_m)
    u_bar <- mean(u_m)
    b_var <- var(q_m)
    t_var <- u_bar + (1 + 1 / M) * b_var
    se_pool <- sqrt(t_var)
    # Barnard-Rubin adjusted degrees of freedom
    df_com <- max(n_obs - length(terms) - 3, 10)
    lambda <- ((1 + 1 / M) * b_var) / t_var
    df_old <- if (lambda > 1e-8) (M - 1) / (lambda^2) else 1e6
    df_obs <- ((df_com + 1) / (df_com + 3)) * df_com * (1 - lambda)
    df_adj <- (df_old * df_obs) / (df_old + df_obs)
    crit <- qt(0.975, df = df_adj)
    pval <- 2 * pt(-abs(q_bar / se_pool), df = df_adj)
    data.frame(
      model = label, outcome = y, group = g,
      n = n_obs, n_white = n_w, n_group = n_g,
      beta = q_bar, se = se_pool,
      lo = q_bar - crit * se_pool, hi = q_bar + crit * se_pool,
      p = pval, fmi = round(lambda, 4), rank_deficit = 0L,
      row.names = NULL
    )
  }))
}

markers <- c("z_ALPS", "z_GALPS", "z_PVeD")

cat("=== 1. RUNNING SEQUENTIAL & PRIMARY MICE MODELS (HABS-HD & ADNI) ===\n")
res_r1 <- list()

# 1A. HABS-HD Primary (MICE m=20, full rank scan_year_f, zero missing scanner) & Vida1 Co-Primary
h_m2s_terms <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc")
h_m3_terms  <- c(h_m2s_terms, "BMI", "diabetes", "htn")
for (y in markers) {
  res_r1[[length(res_r1)+1]] <- pool_mice_eth(H_mice, y, h_m2s_terms, "M2s_MICE (primary)") %>% mutate(cohort="HABS-HD", sample="HABS-HD all")
  res_r1[[length(res_r1)+1]] <- pool_mice_eth(H_mice, y, h_m2s_terms, "M2s_MICE (Vida1 co-primary)", subset_fn = function(d) d[d$scanner=="Vida1", ]) %>% mutate(cohort="HABS-HD", sample="HABS-HD Vida1")
  res_r1[[length(res_r1)+1]] <- pool_mice_eth(H_mice, y, h_m3_terms,  "M3_MICE (+ vascular)") %>% mutate(cohort="HABS-HD", sample="HABS-HD all")
  res_r1[[length(res_r1)+1]] <- fit_ols_eth(H, y, h_m2s_terms, "M2s_complete_SES") %>% mutate(cohort="HABS-HD", sample="HABS-HD all", fmi=NA_real_)
  res_r1[[length(res_r1)+1]] <- fit_ols_eth(H %>% filter(scanner=="Vida1"), y, h_m2s_terms, "M2s_complete_SES") %>% mutate(cohort="HABS-HD", sample="HABS-HD Vida1", fmi=NA_real_)
}

# HABS-HD Common-Sample Sequential M1 -> M5 (using MICE SES or complete-case M1-M5)
h_seq_spec <- list(
  M1 = c("age", "female", "edu"),
  M2 = c("z_ICV", "scan_year_f"),
  M2s = c("z_ADI", "z_inc"),
  M3 = c("BMI", "diabetes", "htn"),
  M4 = c("dx", "Apos"),
  M5 = c("z_hippo", "z_CSFfrac")
)
for (smp in c("all", "Vida1")) {
  # Use MICE for SES/vascular covariates on common biomarker/MRI sample (non-NA dx, Apos, z_hippo, z_CSFfrac)
  sub_fn <- if (smp == "all") {
    function(d) d[complete.cases(d[, c("dx", "Apos", "z_hippo", "z_CSFfrac", markers)]), ]
  } else {
    function(d) d[d$scanner == "Vida1" & complete.cases(d[, c("dx", "Apos", "z_hippo", "z_CSFfrac", markers)]), ]
  }
  acc_t <- character(0)
  for (mn in names(h_seq_spec)) {
    acc_t <- c(acc_t, h_seq_spec[[mn]])
    for (y in markers) {
      res_r1[[length(res_r1)+1]] <- pool_mice_eth(H_mice, y, acc_t, mn, subset_fn = sub_fn) %>%
        mutate(cohort = "HABS-HD", sample = paste("HABS-HD", smp, "(sequential)"))
    }
  }
  # Extended M5 with CorticalThickness_MetaROI + KING_MRI_SCALE
  for (y in markers) {
    res_r1[[length(res_r1)+1]] <- fit_ols_eth(
      if (smp=="all") H else H %>% filter(scanner=="Vida1"),
      y, c("age", "female", "edu", "z_ICV", "scan_year_f", "BMI", "diabetes", "htn", "dx", "Apos", "z_hippo", "z_CSFfrac", "z_ct_meta", "king_mri"),
      "M5_ext (+ cortical thickness + clinical MRI read)"
    ) %>% mutate(cohort = "HABS-HD", sample = paste("HABS-HD", smp), fmi = NA_real_)
  }
}

# 1B. ADNI Primary LME (1|site) + MICE, OLS fixed-site comparison, ComBat, Vendor, and Symmetric M5
a_m2_terms  <- c("age", "female", "edu", "z_ICV", "scan_year_f")
a_m2s_terms <- c(a_m2_terms, "z_ADI")
for (y in markers) {
  res_r1[[length(res_r1)+1]] <- pool_mice_eth(A_mice, y, a_m2_terms,  "M2_LME_MICE (primary, random site)", use_lme = TRUE, rand_var = "site") %>% mutate(cohort="ADNI", sample="ADNI all")
  res_r1[[length(res_r1)+1]] <- pool_mice_eth(A_mice, y, a_m2s_terms, "M2s_LME_MICE (+ ADI)", use_lme = TRUE, rand_var = "site") %>% mutate(cohort="ADNI", sample="ADNI all")
  res_r1[[length(res_r1)+1]] <- fit_lme_eth(A, y, a_m2_terms, "site", "M2_LME_complete") %>% mutate(cohort="ADNI", sample="ADNI all", fmi=NA_real_)
  res_r1[[length(res_r1)+1]] <- fit_ols_eth(A, y, c(a_m2_terms, "site"), "M2_OLS_fixed_site") %>% mutate(cohort="ADNI", sample="ADNI all", fmi=NA_real_)
  res_r1[[length(res_r1)+1]] <- fit_lme_eth(A, y, c(a_m2_terms, "vendor", "multiband"), "site", "M2_LME_vendor_protocol") %>% mutate(cohort="ADNI", sample="ADNI all", fmi=NA_real_)
  yc <- paste0(y, "_combat")
  res_r1[[length(res_r1)+1]] <- fit_ols_eth(A, yc, a_m2_terms, "M2_ComBat") %>% mutate(outcome = y, cohort="ADNI", sample="ADNI all", fmi=NA_real_)
}

# ADNI Sequential M1 -> M5_sym (BOTH WMH and CSFfrac!) and M5_vent (exact FreeSurfer7 lateral ventricles!)
a_seq_spec <- list(
  M1 = c("age", "female", "edu"),
  M2 = c("z_ICV", "scan_year_f"),
  M3 = c("BMI", "SBP"),
  M4 = c("dx", "Apos"),
  M5_WMH_only = c("z_hippo", "z_WM"),
  M5_sym = c("z_CSFfrac") # cumulative: z_hippo + z_WM + z_CSFfrac!
)
sub_a_seq <- function(d) d[complete.cases(d[, c("dx", "Apos", "z_hippo", "z_WM", "z_CSFfrac", markers)]), ]
acc_a <- character(0)
for (mn in names(a_seq_spec)) {
  acc_a <- c(acc_a, a_seq_spec[[mn]])
  for (y in markers) {
    res_r1[[length(res_r1)+1]] <- pool_mice_eth(A_mice, y, acc_a, mn, subset_fn = sub_a_seq, use_lme = TRUE, rand_var = "site") %>%
      mutate(cohort = "ADNI", sample = "ADNI all (sequential)")
  }
}
for (y in markers) {
  res_r1[[length(res_r1)+1]] <- fit_lme_eth(
    A, y, c(a_m2_terms, "BMI", "SBP", "dx", "Apos", "z_hippo", "z_WM", "z_lat_vent"), "site",
    "M5_FreeSurfer_LatVent (+ WMH + lateral ventricle vol)"
  ) %>% mutate(cohort = "ADNI", sample = "ADNI all", fmi = NA_real_)
}

R1_df <- bind_rows(res_r1) %>% mutate(outcome = sub("^z_", "", outcome))
write.csv(R1_df, file.path(out, "V2_R1_sequential_models.csv"), row.names = FALSE)

cat("Primary & Co-Primary Summary (Black vs White):\n")
print(as_tibble(R1_df) %>% filter(group == "Black", model %in% c("M2s_MICE (primary)", "M2s_MICE (Vida1 co-primary)", "M5", "M2_LME_MICE (primary, random site)", "M2_ComBat", "M5_WMH_only", "M5_sym", "M5_FreeSurfer_LatVent (+ WMH + lateral ventricle vol)")) %>%
        transmute(cohort, sample, model, outcome, n, est = sprintf("%+.2f [%+.2f, %+.2f]", beta, lo, hi), p = signif(p, 2)), n = 40)

cat("\n=== 2. GENERALIZED PROPENSITY SCORE OVERLAP WEIGHTING & SENSITIVITY SUITE ===\n")
# Generalized Overlap Weighting for J=3 groups (Li & Li AOAS 2019): w_i = (1 / e_{g_i}(X_i)) / sum_k (1 / e_k(X_i))
compute_ow <- function(df, ps_formula) {
  fit_ps <- nnet::multinom(ps_formula, data = df, trace = FALSE, maxit = 300)
  P <- as.matrix(predict(fit_ps, newdata = df, type = "probs"))
  P <- pmax(P, 1e-4); P <- sweep(P, 1, rowSums(P), "/")
  inv_sum <- rowSums(1 / P)
  g_idx <- match(as.character(df$eth3), colnames(P))
  e_gi <- P[cbind(seq_len(nrow(df)), g_idx)]
  w <- (1 / e_gi) / inv_sum
  w / mean(w, na.rm = TRUE)
}

w_smd <- function(x, g, w) {
  ok <- !is.na(x) & !is.na(g) & !is.na(w)
  x <- x[ok]; g <- droplevels(g[ok]); w <- w[ok]
  levs <- levels(g)
  means <- sapply(levs, function(l) weighted.mean(x[g == l], w[g == l]))
  vars  <- sapply(levs, function(l) {
    idx <- g == l
    wm <- weighted.mean(x[idx], w[idx])
    sum(w[idx] * (x[idx] - wm)^2) / sum(w[idx])
  })
  sd_pool <- sqrt(mean(vars))
  max(abs(outer(means, means, "-"))) / sd_pool
}

# 2A. Overlap Weighting on HABS-HD Vida1 (complete cases on PS covariates)
hv_ps_vars <- c("eth3", "age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc", "BMI", "diabetes", "htn")
hv_ow <- H_mice[[1]] %>% filter(scanner == "Vida1") %>% filter(complete.cases(across(all_of(hv_ps_vars)))) %>% mutate(eth3 = droplevels(eth3))
hv_ow$ow <- compute_ow(hv_ow, eth3 ~ ns(age, 4) + female + edu + z_ICV + scan_year_f + z_ADI + z_inc + BMI + diabetes + htn)
cat("HABS-HD Vida1 Age SMD before vs after Overlap Weighting:",
    round(w_smd(hv_ow$age, hv_ow$eth3, rep(1, nrow(hv_ow))), 4), "->",
    round(w_smd(hv_ow$age, hv_ow$eth3, hv_ow$ow), 4), "\n")
cat("HABS-HD Vida1 ADI SMD before vs after Overlap Weighting:",
    round(w_smd(hv_ow$z_ADI, hv_ow$eth3, rep(1, nrow(hv_ow))), 4), "->",
    round(w_smd(hv_ow$z_ADI, hv_ow$eth3, hv_ow$ow), 4), "\n")

# 2B. Overlap Weighting on ADNI
a_ps_vars <- c("eth3", "age", "female", "edu", "z_ICV", "vendor", "BMI", "SBP")
a_ow <- A_mice[[1]] %>% filter(complete.cases(across(all_of(a_ps_vars)))) %>% mutate(eth3 = droplevels(eth3), vendor = droplevels(vendor))
a_ow$ow <- compute_ow(a_ow, eth3 ~ ns(age, 4) + female + edu + z_ICV + vendor + BMI + SBP)
cat("ADNI Age SMD before vs after Overlap Weighting:",
    round(w_smd(a_ow$age, a_ow$eth3, rep(1, nrow(a_ow))), 4), "->",
    round(w_smd(a_ow$age, a_ow$eth3, a_ow$ow), 4), "\n")

sens_list <- list()
add_co <- function(x, co, y_override = NULL) {
  if (is.null(x)) return(NULL)
  x$cohort <- co
  if (!is.null(y_override)) x$outcome <- y_override
  x
}
# HABS-HD sensitivities (on MICE chain 1 / observed subsets)
h_c1 <- H_mice[[1]]
h_rcs_terms <- c("ns(age, 4)", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc")
for (y in markers) {
  y_nm <- sub("^z_", "", y)
  y_int <- paste0("int_", y_nm)
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(hv_ow, y, h_rcs_terms, "Propensity-score overlap weighting + RCS age (Vida1)", weights_col = "ow"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1, y, h_rcs_terms, "Nonlinear age (RCS df=4)", hc3 = TRUE), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1, y_int, h_m2s_terms, "Rank-INT outcome + HC3 SE", hc3 = TRUE), "HABS-HD", y)
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(abs(z_ALPS)<3, abs(z_PVeD)<3, abs(z_GALPS)<3), y, h_m2s_terms, "No outliers (|z|<3)"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(dx=="CN", Apos==0), y, h_m2s_terms, "CU amyloid-negative"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(age>=60, age<=80), y, h_m2s_terms, "Age 60-80"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(female==1), y, h_m2s_terms, "Women"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(female==0), y, h_m2s_terms, "Men"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(!is.na(hour), hour>=6, hour<=22), y, c(h_m2s_terms, "hour"), "Adjusted for scan time-of-day"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(eth3!="Hispanic" | spanish==0), y, h_m2s_terms, "English-primary Hispanic vs White"), "HABS-HD")
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(h_c1 %>% filter(eth3!="Hispanic" | spanish==1), y, h_m2s_terms, "Spanish-primary Hispanic vs White"), "HABS-HD")
}

# ADNI sensitivities
a_c1 <- A_mice[[1]]
a_rcs_terms <- c("ns(age, 4)", "female", "edu", "z_ICV", "scan_year_f")
for (y in markers) {
  y_nm <- sub("^z_", "", y)
  y_int <- paste0("int_", y_nm)
  sens_list[[length(sens_list)+1]] <- add_co(fit_ols_eth(a_ow, y, c(a_rcs_terms, "vendor"), "Propensity-score overlap weighting + RCS age", weights_col = "ow"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1, y, a_rcs_terms, "site", "Nonlinear age (RCS df=4, random site)"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1, y_int, a_m2_terms, "site", "Rank-INT outcome (random site)"), "ADNI", y)
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(abs(z_ALPS)<3, abs(z_PVeD)<3, abs(z_GALPS)<3), y, a_m2_terms, "site", "No outliers (|z|<3)"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(dx=="CN", Apos==0), y, a_m2_terms, "site", "CU amyloid-negative"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(age>=60, age<=80), y, a_m2_terms, "site", "Age 60-80"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(female==1), y, a_m2_terms, "site", "Women"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(female==0), y, a_m2_terms, "site", "Men"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(vendor=="Siemens"), y, a_m2_terms, "site", "Siemens scanners only"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(vendor=="GE"), y, a_m2_terms, "site", "GE scanners only"), "ADNI")
  sens_list[[length(sens_list)+1]] <- add_co(fit_lme_eth(a_c1 %>% filter(!is.na(hour), hour>=6, hour<=22), y, c(a_m2_terms, "hour"), "site", "Adjusted for scan time-of-day"), "ADNI")
  # Huber M-estimator (MASS::rlm) on ComBat-harmonized index
  yc <- paste0(y, "_combat")
  dd_r <- a_c1[complete.cases(a_c1[, c(yc, "eth3", a_m2_terms)]), ]
  mr <- MASS::rlm(as.formula(paste(yc, "~ eth3 +", paste(a_m2_terms, collapse = " + "))), data = dd_r, maxit = 100)
  sr <- summary(mr)$coef
  for (g in c("Black", "Hispanic")) {
    kn <- paste0("eth3", g)
    if (kn %in% rownames(sr)) {
      b_r <- sr[kn, 1]; se_r <- sr[kn, 2]; p_r <- 2 * pnorm(-abs(b_r / se_r))
      sens_list[[length(sens_list)+1]] <- data.frame(
        model = "Huber M-estimator (ComBat)", outcome = y, group = g,
        n = nrow(dd_r), n_white = sum(dd_r$eth3=="White"), n_group = sum(dd_r$eth3==g),
        beta = b_r, se = se_r, lo = b_r - 1.96 * se_r, hi = b_r + 1.96 * se_r,
        p = p_r, rank_deficit = 0L, cohort = "ADNI"
      )
    }
  }
}

R2_df <- bind_rows(sens_list) %>% mutate(outcome = sub("^z_", "", outcome))
write.csv(R2_df, file.path(out, "V2_R2_sensitivity_robust.csv"), row.names = FALSE)

cat("\n=== 3. BIOPHYSICAL TENSOR VARIANCE DECOMPOSITION (EXACT nobs, VIDA1 & ALL) ===\n")
# Replaces "causal mediation" with rigorous biophysical tensor variance decomposition,
# AND tests BOTH projection FA/RD AND projection AD / crossing-fibre ratio!
decomp_list <- list()
h_tracts9 <- c("FA_SCR", "FA_PCR", "FA_SLF", "RD_SCR", "RD_PCR", "RD_SLF", "AD_SCR", "AD_PCR", "AD_SLF")
t_outs <- c("z_ALPS", "z_ratio_proj", "z_ratio_assoc", "z_PVeD")

for (smp in c("HABS-HD Vida1", "HABS-HD all")) {
  dd <- if (smp == "HABS-HD Vida1") h_c1 %>% filter(scanner == "Vida1") else h_c1
  for (yo in t_outs) {
    decomp_list[[length(decomp_list)+1]] <- fit_ols_eth(dd, yo, h_m2s_terms, "Main model") %>% mutate(cohort="HABS-HD", sample=smp)
    decomp_list[[length(decomp_list)+1]] <- fit_ols_eth(dd, yo, c(h_m2s_terms, "FA_SCR", "FA_PCR", "RD_SCR", "RD_PCR"), "+ SCR/PCR FA+RD") %>% mutate(cohort="HABS-HD", sample=smp)
    decomp_list[[length(decomp_list)+1]] <- fit_ols_eth(dd, yo, c(h_m2s_terms, h_tracts9), "+ tract FA/RD/AD (SCR, PCR, SLF)") %>% mutate(cohort="HABS-HD", sample=smp)
    decomp_list[[length(decomp_list)+1]] <- fit_ols_eth(dd, yo, c(h_m2s_terms, "z_cross_proj", "z_MD_proj"), "+ projection crossing ratio (Dzz/Dyy) + ROI MD") %>% mutate(cohort="HABS-HD", sample=smp)
  }
}
for (yo in t_outs) {
  decomp_list[[length(decomp_list)+1]] <- fit_lme_eth(a_c1, yo, a_m2_terms, "site", "Main model") %>% mutate(cohort="ADNI", sample="ADNI all")
  decomp_list[[length(decomp_list)+1]] <- fit_lme_eth(a_c1, yo, c(a_m2_terms, "z_cross_proj", "z_MD_proj"), "site", "+ projection crossing ratio (Dzz/Dyy) + ROI MD") %>% mutate(cohort="ADNI", sample="ADNI all")
}
R6_df <- bind_rows(decomp_list)
write.csv(R6_df, file.path(out, "V2_R6_subratios_microstructure.csv"), row.names = FALSE)

# Bootstrap variance-sharing decomposition (including z_projAD alongside z_projFA, z_projRD, z_slfFA!)
# Run on BOTH Vida1 (unconfounded by scanner!) and All
run_tensor_boot <- function(dd, y, g = "Black", medset = c("z_projFA", "z_projRD", "z_projAD", "z_slfFA"), B = 1000) {
  d <- dd %>% filter(eth3 %in% c("White", g)) %>% mutate(G = as.integer(eth3 == g))
  req <- c(y, "G", medset, raw_vars(h_m2s_terms))
  d <- droplevels(d[complete.cases(d[, req]), ])
  cv <- paste(clean_terms(d, h_m2s_terms), collapse = " + ")
  f_tot <- as.formula(paste(y, "~ G +", cv))
  f_dir <- as.formula(paste(y, "~ G +", paste(medset, collapse = " + "), "+", cv))
  f_ms  <- lapply(medset, function(m) as.formula(paste(m, "~ G +", cv)))
  names(f_ms) <- medset
  est_fn <- function(dat_b) {
    m_tot <- lm(f_tot, dat_b)
    m_dir <- lm(f_dir, dat_b)
    cf <- coef(m_dir)
    ind <- sapply(medset, function(m) unname(coef(lm(f_ms[[m]], dat_b))["G"] * cf[m]))
    c(total = unname(coef(m_tot)["G"]), direct = unname(cf["G"]), shared_total = sum(ind), ind)
  }
  e0 <- est_fn(d)
  bs <- t(replicate(B, {
    # Stratified bootstrap preserving group sizes
    i0 <- which(d$G == 0); i1 <- which(d$G == 1)
    ix <- c(sample(i0, replace = TRUE), sample(i1, replace = TRUE))
    est_fn(d[ix, ])
  }))
  data.frame(
    marker = sub("^z_", "", y), group = g, n = nrow(d),
    term = names(e0), est = as.numeric(e0),
    lo = apply(bs, 2, quantile, 0.025, na.rm = TRUE),
    hi = apply(bs, 2, quantile, 0.975, na.rm = TRUE),
    row.names = NULL
  )
}

cat("Running 1000-bootstrap tensor variance decomposition on Vida1 and All...\n")
R4_list <- list()
for (smp in c("Vida1", "All")) {
  dd <- if (smp == "Vida1") h_c1 %>% filter(scanner == "Vida1") else h_c1
  for (y in c("z_ALPS", "z_PVeD")) {
    R4_list[[length(R4_list)+1]] <- run_tensor_boot(dd, y, "Black", c("z_projFA", "z_projRD", "z_projAD", "z_slfFA"), B = 1000) %>% mutate(sample = smp, spec = "FA+RD+AD")
    R4_list[[length(R4_list)+1]] <- run_tensor_boot(dd, y, "Black", c("z_projFA", "z_projRD", "z_slfFA"), B = 1000) %>% mutate(sample = smp, spec = "FA+RD_only")
  }
}
R4_df <- bind_rows(R4_list)
write.csv(R4_df, file.path(out, "V2_R4_tensor_decomposition_boot.csv"), row.names = FALSE)
print(R4_df %>% filter(spec == "FA+RD+AD") %>% mutate(across(c(est, lo, hi), ~ round(.x, 3))))

cat("\n=== 4. SLOPE INVARIANCE (VIDA1 ONLY & POOLED + SCANNER*X & ADNI LME) ===\n")
inv_test <- function(d, co, y, x, adj, label, add_scan_int = FALSE) {
  req <- unique(c(y, x, raw_vars(adj), "eth3", if (add_scan_int) "scanner" else NULL))
  dd <- droplevels(d[complete.cases(d[, req]), ])
  a2 <- clean_terms(dd, adj)
  extra_int <- if (add_scan_int && "scanner" %in% names(dd) && length(unique(dd$scanner)) > 1) paste("+", x, "* scanner") else ""
  m0 <- lm(as.formula(paste(y, "~ eth3 +", x, "+", paste(a2, collapse = " + "), extra_int)), dd)
  m1 <- lm(as.formula(paste(y, "~ eth3 *", x, "+", paste(a2, collapse = " + "), extra_int)), dd)
  p_int <- anova(m0, m1)$`Pr(>F)`[2]
  sl <- lapply(levels(dd$eth3), function(g) {
    dg <- droplevels(dd[dd$eth3 == g, ])
    ag <- clean_terms(dg, a2)
    mg <- lm(as.formula(paste(y, "~", x, "+", paste(ag, collapse = " + "))), dg)
    s <- summary(mg)$coef[x, ]
    data.frame(group = g, n = nobs(mg), slope = s[1], se = s[2], p = s[4])
  })
  bind_rows(sl) %>% mutate(cohort = co, sample = label, outcome = y, predictor = x, n_total = nobs(m1), p_interaction = p_int, .before = 1)
}

R3_list <- list()
h_adj_cog <- c(h_m2s_terms, "spanish")
for (mk in c("z_ALPS", "z_PVeD")) {
  for (yo in c("zmem", "zexf", "impaired")) {
    R3_list[[length(R3_list)+1]] <- inv_test(h_c1 %>% filter(scanner=="Vida1"), "HABS-HD", yo, mk, h_adj_cog, "Vida1 only (primary)")
    R3_list[[length(R3_list)+1]] <- inv_test(h_c1, "HABS-HD", yo, mk, h_adj_cog, "All (+ scanner*index)", add_scan_int = TRUE)
    R3_list[[length(R3_list)+1]] <- inv_test(a_c1, "ADNI", yo, mk, c(a_m2_terms, "site"), "ADNI all")
  }
  for (xo in c("z_hippo", "Apos", "z_CSFfrac")) {
    R3_list[[length(R3_list)+1]] <- inv_test(h_c1 %>% filter(scanner=="Vida1"), "HABS-HD", mk, xo, h_adj_cog, "Vida1 only (primary)")
    R3_list[[length(R3_list)+1]] <- inv_test(h_c1, "HABS-HD", mk, xo, h_adj_cog, "All (+ scanner*predictor)", add_scan_int = TRUE)
    xo_a <- if (xo == "z_CSFfrac") "z_WM" else xo
    R3_list[[length(R3_list)+1]] <- inv_test(a_c1, "ADNI", mk, xo_a, c(a_m2_terms, "site"), "ADNI all")
  }
}
R3_df <- bind_rows(R3_list)
# Compute BH-FDR across the 24 clinical/biomarker slope-invariance tests (12 HABS Vida1 + 12 ADNI)
r3_uniq <- R3_df %>%
  filter(sample %in% c("Vida1 only (primary)", "ADNI all")) %>%
  distinct(cohort, sample, outcome, predictor, p_interaction) %>%
  mutate(q_BH_24 = p.adjust(p_interaction, method = "BH"))
r3_uniq_pool <- R3_df %>%
  filter(sample %in% c("All (+ scanner*index)", "All (+ scanner*predictor)", "ADNI all")) %>%
  distinct(cohort, sample, outcome, predictor, p_interaction) %>%
  mutate(q_BH_24 = p.adjust(p_interaction, method = "BH"))
R3_df <- R3_df %>%
  left_join(bind_rows(r3_uniq, r3_uniq_pool) %>%
              dplyr::select(cohort, sample, outcome, predictor, q_BH_24) %>%
              distinct(cohort, sample, outcome, predictor, .keep_all = TRUE),
            by = c("cohort", "sample", "outcome", "predictor"))
write.csv(R3_df, file.path(out, "V2_R3_slope_invariance.csv"), row.names = FALSE)
cat("Minimum BH-FDR q across all 24 non-DTI clinical/cognitive/biomarker slope-invariance tests:\n")
cat("  Using HABS Vida1 + ADNI (24 tests): min q =", round(min(r3_uniq$q_BH_24, na.rm=TRUE), 3), "\n")
cat("  Using HABS All (+scanner*X) + ADNI (24 tests): min q =", round(min(r3_uniq_pool$q_BH_24, na.rm=TRUE), 3), "\n")

cat("\n=== 5. COMPLETE GAP-FREE BH-FDR HYPOTHESIS FAMILIES FOR TABLE 2 ===\n")
# Every single row in Table 2 belongs to an explicit pre-specified FDR family:
# Family 1 (Primary): Black vs White on DTI-ALPS & PVeD in primary models (HABS M2s_MICE, HABS Vida1 M2s_MICE, ADNI M2_LME_MICE) -> 6 tests
# Family 2 (Secondary Group Contrasts): G-ALPS Black vs White + All Hispanic vs White in primary/Vida1 models + All M5 models -> 24 tests
t2_models <- R1_df %>% filter(
  (cohort=="HABS-HD" & sample=="HABS-HD all" & model=="M2s_MICE (primary)") |
  (cohort=="HABS-HD" & sample=="HABS-HD Vida1" & model=="M2s_MICE (Vida1 co-primary)") |
  (cohort=="HABS-HD" & sample=="HABS-HD all (sequential)" & model=="M5") |
  (cohort=="ADNI" & sample=="ADNI all" & model=="M2_LME_MICE (primary, random site)") |
  (cohort=="ADNI" & sample=="ADNI all (sequential)" & model=="M5_sym")
) %>% mutate(
  family = ifelse(group == "Black" & outcome %in% c("ALPS", "PVeD") &
                    model %in% c("M2s_MICE (primary)", "M2s_MICE (Vida1 co-primary)", "M2_LME_MICE (primary, random site)"),
                  "Family 1: Primary Black-White contrasts (6 tests)",
                  "Family 2: Secondary indices, Hispanic contrasts & M5 (24 tests)")
) %>% group_by(family) %>%
  mutate(q_BH = p.adjust(p, method = "BH")) %>%
  ungroup()

write.csv(t2_models, file.path(out, "V2_R8_table2_fdr.csv"), row.names = FALSE)
cat("Table 2 rows with non-missing q_BH:", sum(!is.na(t2_models$q_BH)), "of", nrow(t2_models), "\n")
cat("\n02_primary_and_sensitivity_models.R completed successfully!\n")
