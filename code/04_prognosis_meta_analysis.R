# 53c (v3): non-Cox prognosis endpoints for standard and Group-CU indices WITHOUT QA covariate.
# Cox rows are subsequently replaced by 53b (baseline CN + MCI only).
suppressPackageStartupMessages({
  library(dplyr)
  library(nlme)
  library(survival)
})

out <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis", "revision_v3")
cal <- readRDS(file.path(out, "calibrated_v2.rds"))
h_cal <- cal$HABS; a_cal <- cal$ADNI
zs <- function(x) as.numeric(scale(x))
clean_terms <- function(d, terms) terms[sapply(terms, function(t) t %in% names(d) && length(unique(na.omit(d[[t]]))) > 1)]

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

outcomes_prog <- list(
  list(name = "Longitudinal memory slope (dmem)", var = "dmem", type = "lm"),
  list(name = "Incident clinical progression (Cox HR per -1 SD)", var = "cox", type = "cox"),
  list(name = "Longitudinal amyloid accumulation (dCL)", var = "dCL", type = "lm"),
  list(name = "Plasma p-tau217 (log z)", var = "z_log_ptau217", type = "lm"),
  list(name = "Plasma NfL (log z)", var = "z_log_nfl", type = "lm"),
  list(name = "Plasma GFAP (log z)", var = "z_log_gfap", type = "lm")
)

idx_specs <- c("z_ALPS", "norm_GroupCU_ALPS",
               "z_PVeD", "norm_GroupCU_PVeD")

prog_list <- list()
for (os in outcomes_prog) {
  for (ix in idx_specs) {
    cov_h <- c("age", "female", "edu", "z_ICV", "scanner", "z_ADI", "z_inc", "spanish")
    if (os$type == "cox") {
      dh <- h_cal %>% filter(!is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
      dh$neg_ix <- -dh[[ix]]
      f0 <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      f1 <- as.formula(paste("Surv(time, event) ~ neg_ix * eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      m0 <- coxph(f0, data = dh); m1 <- coxph(f1, data = dh)
      s0 <- summary(m0)$coef["neg_ix", ]
      p_int_h <- anova(m0, m1)$`Pr(>|Chi|)`[2]
      bh <- unname(s0["coef"]); seh <- unname(s0["se(coef)"]); ph <- unname(s0["Pr(>|z|)"]); nh <- m0$n; nevh <- m0$nevent
    } else {
      yv <- os$var
      dh <- h_cal[complete.cases(h_cal[, c(yv, ix, "eth3", cov_h)]), ]
      dh[[yv]] <- zs(dh[[yv]])
      f0 <- as.formula(paste(yv, "~", ix, "+ eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      f1 <- as.formula(paste(yv, "~", ix, "* eth3 +", paste(clean_terms(dh, cov_h), collapse = " + ")))
      m0 <- lm(f0, data = dh); m1 <- lm(f1, data = dh)
      s0 <- summary(m0)$coef[ix, ]
      p_int_h <- anova(m0, m1)$`Pr(>F)`[2]
      bh <- unname(s0[1]); seh <- unname(s0[2]); ph <- unname(s0[4]); nh <- nobs(m0); nevh <- NA_integer_
    }
    prog_list[[length(prog_list)+1]] <- data.frame(
      endpoint = os$name, type = os$type, index = ix, cohort = "HABS-HD",
      n = nh, n_events = nevh, beta = bh, se = seh, lo = bh - 1.96*seh, hi = bh + 1.96*seh,
      HR = if (os$type=="cox") exp(bh) else NA_real_,
      HR_lo = if (os$type=="cox") exp(bh - 1.96*seh) else NA_real_,
      HR_hi = if (os$type=="cox") exp(bh + 1.96*seh) else NA_real_,
      p = ph, p_eth_interaction = p_int_h, row.names = NULL
    )
    
    cov_a <- c("age", "female", "edu", "z_ICV")
    if (os$type == "cox") {
      da <- a_cal %>% filter(!is.na(time), time > 0, !is.na(event), !is.na(.data[[ix]]))
      da$neg_ix <- -da[[ix]]
      f0 <- as.formula(paste("Surv(time, event) ~ neg_ix + eth3 +", paste(clean_terms(da, cov_a), collapse = " + "), "+ strata(vendor)"))
      f1 <- as.formula(paste("Surv(time, event) ~ neg_ix * eth3 +", paste(clean_terms(da, cov_a), collapse = " + "), "+ strata(vendor)"))
      m0 <- coxph(f0, data = da); m1 <- coxph(f1, data = da)
      s0 <- summary(m0)$coef["neg_ix", ]
      p_int_a <- anova(m0, m1)$`Pr(>|Chi|)`[2]
      ba <- unname(s0["coef"]); sea <- unname(s0["se(coef)"]); pa <- unname(s0["Pr(>|z|)"]); na <- m0$n; neva <- m0$nevent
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
      ba <- unname(s0["Value"]); sea <- unname(s0["Std.Error"]); pa <- unname(s0["p-value"]); na <- nrow(da); neva <- NA_integer_
    }
    prog_list[[length(prog_list)+1]] <- data.frame(
      endpoint = os$name, type = os$type, index = ix, cohort = "ADNI",
      n = na, n_events = neva, beta = ba, se = sea, lo = ba - 1.96*sea, hi = ba + 1.96*sea,
      HR = if (os$type=="cox") exp(ba) else NA_real_,
      HR_lo = if (os$type=="cox") exp(ba - 1.96*sea) else NA_real_,
      HR_hi = if (os$type=="cox") exp(ba + 1.96*sea) else NA_real_,
      p = pa, p_eth_interaction = p_int_a, row.names = NULL
    )
    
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
cat("=== COMBINED META-ANALYSIS LONGITUDINAL & PLASMA ASSOCIATIONS ===\n")
print(as_tibble(S2D_df) %>% filter(cohort == "Combined Meta-Analysis") %>%
        transmute(endpoint, index, n, n_events,
                  effect = ifelse(type=="cox", sprintf("HR %.2f [%.2f, %.2f]", HR, HR_lo, HR_hi),
                                  sprintf("b %+.3f [%+.3f, %+.3f]", beta, lo, hi)),
                  p = signif(p, 2), p_het = round(p_eth_interaction, 3)), n = 40)

