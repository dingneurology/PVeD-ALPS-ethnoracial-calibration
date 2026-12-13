#!/usr/bin/env Rscript
# ==============================================================================
# 10_apoe_sensitivity_models.R
# Sensitivity analyses adding APOE e4 carrier status (apoe4) to:
#   Part A: Cross-sectional ethnoracial contrasts in M4 & M5 (MICE m = 20)
#   Part B: Two-cohort Cox clinical progression in baseline CN + MCI
# Outputs:
#   revision_v3/V2_S3E_apoe_groupdiff.csv
#   revision_v3/V2_S3F_apoe_cox.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(nlme)
  library(survival)
  library(splines)
  library(MASS)
})

set.seed(2026)
base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
out  <- file.path(p, "revision_v3")

V2  <- readRDS(file.path(out, "analytic_v2.rds"))
H <- V2$HABS; A <- V2$ADNI
H_mice <- V2$HABS_mice; A_mice <- V2$ADNI_mice

CAL <- readRDS(file.path(out, "calibrated_v2.rds"))
h_cal <- CAL$HABS; a_cal <- CAL$ADNI

# ---------------- Statistical Helpers (shared HC3 / Rubin helpers) --------
hc3_vcov <- function(m, w = NULL) {
  X <- model.matrix(m)
  ok <- !is.na(coef(m))
  X <- X[, ok, drop = FALSE]
  e <- resid(m)
  if (!is.null(w)) {
    sw <- sqrt(w)
    Xw <- X * sw
    XtX_inv <- qr.solve(crossprod(Xw))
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

pool_mice_eth <- function(imp_list, y, terms, label, subset_fn = NULL, use_lme = FALSE, rand_var = "site") {
  M <- length(imp_list)
  fits <- lapply(imp_list, function(dm) {
    if (!is.null(subset_fn)) dm <- subset_fn(dm)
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

# Cox helpers (shared with 05_cox_cnmci_and_ph_diagnostics.R)
clean_terms_cox <- function(d, terms) {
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

# ==============================================================================
# Part A: Cross-sectional M4 / M5 before & after APOE e4 (MICE m = 20)
# ==============================================================================
cat("=== Part A: Cross-sectional APOE e4 Sensitivity (M4 & M5) ===\n")
markers <- c("z_ALPS", "z_GALPS", "z_PVeD")

h_M4_terms      <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc", "BMI", "diabetes", "htn", "dx", "Apos")
h_M4_apoe_terms <- c(h_M4_terms, "apoe4")
h_M5_terms      <- c(h_M4_terms, "z_hippo", "z_CSFfrac")
h_M5_apoe_terms <- c(h_M5_terms, "apoe4")

h_mods <- list(
  "M4"      = h_M4_terms,
  "M4+APOE" = h_M4_apoe_terms,
  "M5"      = h_M5_terms,
  "M5+APOE" = h_M5_apoe_terms
)

res_a <- list()
for (smp in c("all", "Vida1")) {
  sub_fn <- if (smp == "all") {
    function(d) d[complete.cases(d[, c("dx", "Apos", "z_hippo", "z_CSFfrac", "apoe4", markers)]), ]
  } else {
    function(d) d[d$scanner == "Vida1" & complete.cases(d[, c("dx", "Apos", "z_hippo", "z_CSFfrac", "apoe4", markers)]), ]
  }
  smp_lbl <- if (smp == "all") "HABS-HD all" else "HABS-HD Vida1"
  for (mn in names(h_mods)) {
    for (y in markers) {
      res_a[[length(res_a) + 1]] <- pool_mice_eth(H_mice, y, h_mods[[mn]], mn, subset_fn = sub_fn) %>%
        mutate(cohort = "HABS-HD", sample = smp_lbl)
    }
  }
}

a_M4_terms      <- c("age", "female", "edu", "z_ICV", "scan_year_f", "BMI", "SBP", "dx", "Apos")
a_M4_apoe_terms <- c(a_M4_terms, "apoe4")
a_M5_terms      <- c(a_M4_terms, "z_hippo", "z_WM", "z_CSFfrac")
a_M5_apoe_terms <- c(a_M5_terms, "apoe4")

a_mods <- list(
  "M4"      = a_M4_terms,
  "M4+APOE" = a_M4_apoe_terms,
  "M5"      = a_M5_terms,
  "M5+APOE" = a_M5_apoe_terms
)
sub_a_apoe <- function(d) d[complete.cases(d[, c("dx", "Apos", "z_hippo", "z_WM", "z_CSFfrac", "apoe4", markers)]), ]
for (mn in names(a_mods)) {
  for (y in markers) {
    res_a[[length(res_a) + 1]] <- pool_mice_eth(A_mice, y, a_mods[[mn]], mn, subset_fn = sub_a_apoe, use_lme = TRUE, rand_var = "site") %>%
      mutate(cohort = "ADNI", sample = "ADNI all")
  }
}

df_s3e <- bind_rows(res_a) %>%
  transmute(
    cohort, sample, model,
    outcome = sub("^z_", "", outcome),
    group, n, beta, se, lo, hi, p
  )
write.csv(df_s3e, file.path(out, "V2_S3E_apoe_groupdiff.csv"), row.names = FALSE)

cat("\nBlack vs White rows in V2_S3E_apoe_groupdiff.csv:\n")
print(df_s3e %>% filter(group == "Black") %>%
        mutate(b_ci = sprintf("%+.3f (%+.3f to %+.3f)", beta, lo, hi),
               p_str = formatC(p, format = "g", digits = 3)) %>%
        dplyr::select(cohort, sample, outcome, model, n, b_ci, p_str),
      row.names = FALSE)

# ==============================================================================
# Part B: Two-cohort Cox progression in baseline CN + MCI with !is.na(apoe4)
# ==============================================================================
cat("\n=== Part B: Cox Progression APOE e4 Sensitivity (Baseline CN + MCI) ===\n")
cov_h <- c("age", "female", "edu", "z_ICV", "scan_year_f", "z_ADI", "z_inc", "spanish")
cov_a <- c("age", "female", "edu", "z_ICV", "scan_year_f")
idx_list <- c("z_ALPS", "norm_GroupCU_ALPS", "z_PVeD", "norm_GroupCU_PVeD")

cox_apoe_rows <- list()
for (ix in idx_list) {
  dh <- h_cal %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]), !is.na(apoe4))
  dh$neg_ix <- -dh[[ix]]
  da <- a_cal %>% filter(dx %in% c("CN", "MCI"), !is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]), !is.na(apoe4))
  da$neg_ix <- -da[[ix]]

  th_base <- clean_terms_cox(dh, cov_h)
  ta_base <- clean_terms_cox(da, cov_a)

  for (spec_nm in c("base", "+APOE")) {
    th <- if (spec_nm == "+APOE") c(th_base, "apoe4") else th_base
    ta <- if (spec_nm == "+APOE") c(ta_base, "apoe4") else ta_base

    fh <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(th, collapse = " + ")))
    fa <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(ta, collapse = " + "), "+ strata(vendor)"))
    mh <- coxph(fh, data = dh)
    ma <- coxph(fa, data = da)

    sh <- summary(mh)$coef["neg_ix", ]
    sa <- summary(ma)$coef["neg_ix", ]
    bh <- sh["coef"]; seh <- sh["se(coef)"]; ph <- sh["Pr(>|z|)"]
    ba <- sa["coef"]; sea <- sa["se(coef)"]; pa <- sa["Pr(>|z|)"]
    mm <- fe_meta(bh, seh, ba, sea)

    if (spec_nm == "+APOE") {
      sah <- summary(mh)$coef["apoe4", ]
      saa <- summary(ma)$coef["apoe4", ]
      ah_b <- sah["coef"]; ah_se <- sah["se(coef)"]; ah_p <- sah["Pr(>|z|)"]
      aa_b <- saa["coef"]; aa_se <- saa["se(coef)"]; aa_p <- saa["Pr(>|z|)"]
    } else {
      ah_b <- NA_real_; ah_se <- NA_real_; ah_p <- NA_real_
      aa_b <- NA_real_; aa_se <- NA_real_; aa_p <- NA_real_
    }

    cox_apoe_rows[[length(cox_apoe_rows) + 1]] <- data.frame(
      spec = spec_nm,
      index = ix,
      habs_n = mh$n,
      habs_events = mh$nevent,
      adni_n = ma$n,
      adni_events = ma$nevent,
      habs_HR = exp(bh),
      habs_P = ph,
      adni_HR = exp(ba),
      adni_P = pa,
      meta_HR = exp(mm["beta"]),
      meta_lo = exp(mm["lo"]),
      meta_hi = exp(mm["hi"]),
      meta_P = mm["p"],
      meta_p_het = mm["p_het"],
      habs_apoe_HR = exp(ah_b),
      habs_apoe_lo = exp(ah_b - 1.96 * ah_se),
      habs_apoe_hi = exp(ah_b + 1.96 * ah_se),
      habs_apoe_P = ah_p,
      adni_apoe_HR = exp(aa_b),
      adni_apoe_lo = exp(aa_b - 1.96 * aa_se),
      adni_apoe_hi = exp(aa_b + 1.96 * aa_se),
      adni_apoe_P = aa_p,
      row.names = NULL
    )
  }
}

df_s3f <- bind_rows(cox_apoe_rows)
write.csv(df_s3f, file.path(out, "V2_S3F_apoe_cox.csv"), row.names = FALSE)
print(df_s3f %>% mutate(
  meta_CI = sprintf("%.3f (%.3f to %.3f)", meta_HR, meta_lo, meta_hi),
  meta_P_s = formatC(meta_P, format = "g", digits = 3),
  habs_apoe = ifelse(is.na(habs_apoe_HR), "—", sprintf("%.2f (p=%s)", habs_apoe_HR, formatC(habs_apoe_P, format="g", digits=2))),
  adni_apoe = ifelse(is.na(adni_apoe_HR), "—", sprintf("%.2f (p=%s)", adni_apoe_HR, formatC(adni_apoe_P, format="g", digits=2)))
) %>% dplyr::select(index, spec, habs_n, habs_events, adni_n, adni_events, meta_CI, meta_P_s, habs_apoe, adni_apoe),
row.names = FALSE)
