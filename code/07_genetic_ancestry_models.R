# 07_genetic_ancestry_models.R
# Genetic ancestry vs self-identified ethnoracial group for DTI-ALPS, G-ALPS, and PVeD (HABS-HD).
# Inputs: revision_v1/analytic_rev.rds (HABS), ancestry/habs_ancestry.csv. Outputs: ancestry_v3/A*_*.csv.
# Covariates: age, sex, education, ICV, scanner, scan year, ADI, and household income (excluding QA_index).
# Ancestry proportions per 10 percentage points; European ancestry is the reference (AFR + EUR + NAT = 1).
#  A0 sample: ancestry by group; genotyped vs not genotyped; main group difference reproduced in the genotyped subset
#  A1 between-group: does continuous ancestry account for the Black-White / Hispanic-White difference? (bootstrap change in beta)
#  A2 within-group ancestry gradients (Black: AFR; Hispanic: AFR + NAT) -- the key test, not driven by group labels
#  A3 the same models for diffusivity components and projection-fibre microstructure (mechanism)
#  A4 exploratory: does the PVeD-memory slope change with AFR within Black participants?
suppressMessages({ library(dplyr); library(tidyr) })
p <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis"); w0 <- file.path(p, "ancestry"); w <- file.path(p, "ancestry_v3"); dir.create(w, showWarnings = FALSE); set.seed(2026)
H <- readRDS(file.path(p, "revision_v1", "analytic_rev.rds"))$HABS
anc <- read.csv(file.path(w0, "habs_ancestry.csv"))
cov <- c("age", "female", "edu", "z_ICV", "scanner", "scan_year", "z_ADI0", "ADI_mi", "z_inc0", "inc_mi")
zs <- function(x) as.numeric(scale(x))
H <- H %>% left_join(anc, by = c(ID = "MED_ID")) %>% mutate(genotyped = !is.na(AFR), AFR10 = 10 * AFR, NAT10 = 10 * NAT, EUR10 = 10 * EUR,
  z_Dxx_proj = zs((Dxx_L_proj + Dxx_R_proj) / 2), z_Dyy_proj = zs((Dyy_L_proj + Dyy_R_proj) / 2), z_Dzz_proj = zs((Dzz_L_proj + Dzz_R_proj) / 2),
  z_Dxx_assoc = zs((Dxx_L_assoc + Dxx_R_assoc) / 2), z_Dyy_assoc = zs((Dyy_L_assoc + Dyy_R_assoc) / 2), z_Dzz_assoc = zs((Dzz_L_assoc + Dzz_R_assoc) / 2))
markers <- c("z_ALPS", "z_GALPS", "z_PVeD")
clean <- function(d, terms) terms[sapply(terms, function(t) length(unique(na.omit(d[[t]]))) > 1)]
co <- function(m, k) { s <- summary(m)$coef; if (!k %in% rownames(s)) return(c(NA, NA, NA)); s[k, c(1, 2, 4)] }
row <- function(..., m, k) { r <- co(m, k); data.frame(..., term = k, n = nobs(m), beta = r[1], se = r[2], lo = r[1] - 1.96 * r[2], hi = r[1] + 1.96 * r[2], p = r[3], row.names = NULL) }

## ---------- A0 sample
G <- H %>% filter(genotyped)
A0a <- G %>% group_by(eth3) %>% summarise(n = n(), across(c(AFR, EUR, NAT), list(median = median, q25 = ~ quantile(.x, .25), q75 = ~ quantile(.x, .75), sd = sd)), .groups = "drop")
A0b <- H %>% group_by(eth3, genotyped) %>% summarise(n = n(), age = mean(age), female = mean(female), edu = mean(edu, na.rm = TRUE), ALPS = mean(z_ALPS), PVeD = mean(z_PVeD), Vida1 = mean(scanner == "Vida1", na.rm = TRUE), .groups = "drop")
A0c <- bind_rows(lapply(markers, function(y) { bind_rows(lapply(list(`all` = H, `genotyped` = G), function(d) { dd <- d[complete.cases(d[, c(y, cov, "eth3")]), ]
  m <- lm(as.formula(paste(y, "~ eth3 +", paste(clean(dd, cov), collapse = "+"))), dd); bind_rows(row(outcome = y, m = m, k = "eth3Black"), row(outcome = y, m = m, k = "eth3Hispanic")) }), .id = "sample") }))
write.csv(A0a, file.path(w, "A0a_ancestry_by_group.csv"), row.names = FALSE); write.csv(A0b, file.path(w, "A0b_genotyped_vs_not.csv"), row.names = FALSE); write.csv(A0c, file.path(w, "A0c_group_difference_genotyped.csv"), row.names = FALSE)
cat("=== A0a ancestry by self-identified group ===\n"); print(A0a %>% transmute(eth3, n, AFR = sprintf("%.2f [%.2f-%.2f]", AFR_median, AFR_q25, AFR_q75), EUR = sprintf("%.2f [%.2f-%.2f]", EUR_median, EUR_q25, EUR_q75), NAT = sprintf("%.2f [%.2f-%.2f]", NAT_median, NAT_q25, NAT_q75)))
cat("\n=== A0b genotyped vs not ===\n"); print(A0b %>% mutate(across(where(is.double), ~ round(.x, 2))))
cat("\n=== A0c group difference: all vs genotyped subset ===\n"); print(A0c %>% transmute(sample, outcome, term, n, b = sprintf("%+.3f [%+.3f,%+.3f]", beta, lo, hi)) %>% pivot_wider(names_from = sample, values_from = c(n, b)))

## ---------- A1 between-group: ethnicity with and without ancestry
A1 <- list(); BS <- list()
for (y in markers) { dd <- G[complete.cases(G[, c(y, cov, "eth3", "AFR10", "NAT10", paste0("PC", 1:5))]), ]; cv <- paste(clean(dd, cov), collapse = "+")
  mods <- list(`a: group` = paste(y, "~ eth3 +", cv), `b: group + ancestry` = paste(y, "~ eth3 + AFR10 + NAT10 +", cv), `c: ancestry only` = paste(y, "~ AFR10 + NAT10 +", cv),
               `d: group + PC1-5` = paste(y, "~ eth3 + PC1 + PC2 + PC3 + PC4 + PC5 +", cv))
  for (mn in names(mods)) { m <- lm(as.formula(mods[[mn]]), dd); for (k in c("eth3Black", "eth3Hispanic", "AFR10", "NAT10")) { r <- row(outcome = y, model = mn, m = m, k = k); if (!is.na(r$beta)) A1[[length(A1) + 1]] <- r } }
  # bootstrap: change in the Black / Hispanic coefficient when ancestry is added (a - b)
  f <- function(d) { a <- coef(lm(as.formula(mods[[1]]), d)); b <- coef(lm(as.formula(mods[[2]]), d)); c(Black = unname(a["eth3Black"] - b["eth3Black"]), Hispanic = unname(a["eth3Hispanic"] - b["eth3Hispanic"])) }
  e <- f(dd); bs <- t(replicate(1000, f(dd[sample(nrow(dd), replace = TRUE), ])))
  BS[[y]] <- data.frame(outcome = y, group = names(e), change = e, lo = apply(bs, 2, quantile, .025), hi = apply(bs, 2, quantile, .975), row.names = NULL) }
A1 <- bind_rows(A1); A1b <- bind_rows(BS)
write.csv(A1, file.path(w, "A1_group_vs_ancestry.csv"), row.names = FALSE); write.csv(A1b, file.path(w, "A1b_change_in_group_beta.csv"), row.names = FALSE)
cat("\n=== A1 group vs ancestry (genotyped subset) ===\n"); print(A1 %>% transmute(outcome, model, term, b = sprintf("%+.3f [%+.3f,%+.3f] p=%.2g", beta, lo, hi, p)) %>% pivot_wider(names_from = term, values_from = b), width = 220)
cat("\n=== A1b change in group coefficient when ancestry is added (a - b), bootstrap 95% CI ===\n"); print(A1b %>% mutate(across(c(change, lo, hi), ~ round(.x, 3))))
cat("VIF-type check: R2 of eth3 on AFR10 + NAT10 =", round(summary(lm(as.numeric(eth3 == "Black") ~ AFR10 + NAT10, G))$r.squared, 3), "(Black)\n")

## ---------- A2 + A3 within-group ancestry gradients
outs <- c(markers, "z_Dxx_proj", "z_Dyy_proj", "z_Dzz_proj", "z_Dxx_assoc", "z_Dyy_assoc", "z_Dzz_assoc", "z_projFA", "z_projRD", "z_projAD", "z_slfFA")
within <- list(Black = c("AFR10"), Hispanic = c("AFR10", "NAT10"))
A2 <- list()
for (g in names(within)) for (y in outs) { dd <- G %>% filter(eth3 == g); dd <- droplevels(dd[complete.cases(dd[, c(y, cov, within[[g]])]), ])
  for (adj in c("main", "main + PC3-5")) { extra <- if (adj == "main") NULL else c("PC3", "PC4", "PC5")
    m <- lm(as.formula(paste(y, "~", paste(c(within[[g]], clean(dd, c(cov, extra))), collapse = "+"))), dd)
    for (k in within[[g]]) A2[[length(A2) + 1]] <- row(group = g, outcome = y, adjustment = adj, sd_ancestry10 = sd(dd[[k]]), m = m, k = k) } }
A2 <- bind_rows(A2); write.csv(A2, file.path(w, "A2_within_group_gradients.csv"), row.names = FALSE)
cat("\n=== A2/A3 within-group ancestry gradients (per 10 percentage points; EUR reference) ===\n")
print(A2 %>% filter(adjustment == "main") %>% transmute(group, term, outcome, n, b = sprintf("%+.3f [%+.3f,%+.3f] p=%.2g", beta, lo, hi, p)) %>% pivot_wider(names_from = c(group, term), values_from = b) %>% as.data.frame())
cat("\n(sensitivity: + PC3-5)\n"); print(A2 %>% filter(adjustment != "main", outcome %in% markers) %>% transmute(group, term, outcome, b = sprintf("%+.3f (p=%.2g)", beta, p)) %>% as.data.frame())

## ---------- A4 exploratory: PVeD-memory slope by AFR within Black participants
A4 <- list()
for (mk in c("z_PVeD", "z_ALPS")) { dd <- G %>% filter(eth3 == "Black"); dd <- droplevels(dd[complete.cases(dd[, c("zmem", mk, cov, "AFR10")]), ])
  m <- lm(as.formula(paste("zmem ~", mk, "* AFR10 +", paste(clean(dd, c(cov, "spanish")), collapse = "+"))), dd)
  A4[[mk]] <- bind_rows(row(marker = mk, m = m, k = mk), row(marker = mk, m = m, k = paste0(mk, ":AFR10"))) }
A4 <- bind_rows(A4); write.csv(A4, file.path(w, "A4_memory_slope_by_AFR_black.csv"), row.names = FALSE)
cat("\n=== A4 within Black: marker x AFR on memory ===\n"); print(A4 %>% mutate(across(c(beta, se, lo, hi), ~ round(.x, 3)), p = signif(p, 2)))
