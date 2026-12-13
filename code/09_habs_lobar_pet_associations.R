# 09_habs_lobar_pet_associations.R
# HABS-HD bilateral JHU tract reference check (R9) and regional lobar amyloid ([18F]florbetaben)
# and tau ([18F]PI-2620, including median MTL/PCC and eroded parietal) PET associations (R10).
suppressMessages({ library(dplyr); library(tidyr); library(readxl) }); options(width = 200)
p <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis"); S <- file.path(Sys.getenv("PROJECT_DIR", "."), "HABS_HD_studydata"); o <- file.path(p, "revision_v1"); o3 <- file.path(p, "revision_v3"); dir.create(o3, recursive = TRUE, showWarnings = FALSE)
H <- readRDS(file.path(o, "analytic_rev.rds"))$HABS; zs <- function(x) as.numeric(scale(x))
cv <- "age + female + edu + z_ICV + scanner + scan_year + z_ADI0 + ADI_mi + z_inc0 + inc_mi"; cvV <- sub(" \\+ scanner", "", cv)
dd <- read.csv(file.path(p, "habs_alps_analytic.csv")) %>% transmute(ID = MED_ID, d = as.Date(dti_date), yr = as.integer(format(d, "%Y")), mon = as.integer(format(d, "%m")), dt = yr + mon / 12)
## ---------------- (A) tracts
roi <- read_excel(file.path(S, "HABS_HD_RP_8_DTI_ROI_Results.xlsx"), col_types = "text") %>% mutate(ID = as.integer(as.numeric(Med_ID)), yr = as.integer(as.numeric(Year)), mon = as.integer(as.numeric(Month))) %>%
  semi_join(dd, by = c("ID", "yr", "mon")) %>% distinct(ID, .keep_all = TRUE)
cat("tract data matched to baseline DTI:", nrow(roi), "of", nrow(dd), "\n")
tr <- c(CST = "Corticospinal_tract", ALIC = "Anterior_limb_of_internal_capsule", PLIC = "Posterior_limb_of_internal_capsule", PTR = "Posterior_thalamic_radiation", ACR = "Anterior_corona_radiata",
  SCR = "Superior_corona_radiata", PCR = "Posterior_corona_radiata", `CG-cing` = "Cingulum_(cingulate_gyrus)", `CG-hipp` = "Cingulum_(hippocampus)", SLF = "Superior_longitudinal_fasciculus",
  SFOF = "Superior_fronto-occipital_fasciculus", IFOF = "Inferior_fronto-occipital_fasciculus", UF = "Uncinate_fasciculus", GCC = "Genu_of_corpus_callosum", BCC = "Body_of_corpus_callosum", SCC = "Splenium_of_corpus_callosum")
cls <- c(CST = "Projection", ALIC = "Projection", PLIC = "Projection", PTR = "Projection", ACR = "Projection", SCR = "Projection", PCR = "Projection", `CG-cing` = "Limbic", `CG-hipp` = "Limbic",
  SLF = "Association", SFOF = "Association", IFOF = "Association", UF = "Association", GCC = "Commissural", BCC = "Commissural", SCC = "Commissural")
col <- function(m, t, s) { n <- names(roi); k <- n[startsWith(n, paste0(m, "_", t)) & grepl(paste0("_", s, "$"), n)]; stopifnot(length(k) == 1); as.numeric(roi[[k]]) }
TT <- roi %>% select(ID); for (m in c("FA", "MD", "RD", "AD")) for (a in names(tr)) TT[[paste(m, a, sep = ".")]] <- zs((col(m, tr[[a]], "left") + col(m, tr[[a]], "right")) / 2)
HT <- H %>% inner_join(TT, by = "ID")
TA <- list()
for (smp in c("All", "Vida1")) { d <- if (smp == "All") HT else HT %>% filter(scanner == "Vida1"); rhs <- if (smp == "All") cv else cvV
  for (v in setdiff(names(TT), "ID")) { s <- summary(lm(as.formula(paste0("`", v, "` ~ eth3 + ", rhs)), d))$coef
    for (g in c("Black", "Hispanic")) TA[[length(TA) + 1]] <- data.frame(sample = smp, metric = sub("\\..*", "", v), tract = sub("^[A-Z]+\\.", "", v), group = g, n = nrow(d), beta = s[paste0("eth3", g), 1], se = s[paste0("eth3", g), 2], p = s[paste0("eth3", g), 4]) } }
TA <- bind_rows(TA) %>% group_by(sample, metric, group) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>% mutate(class = cls[tract])
write.csv(TA, file.path(o3, "R9_tract_differences_legacy.csv"), row.names = FALSE)
cat("\n=== R9 Black vs White by tract (All; * q<.05) ===\n"); print(TA %>% filter(sample == "All", group == "Black") %>% mutate(b = sprintf("%+.2f%s", beta, ifelse(q < .05, "*", ""))) %>% select(class, tract, metric, b) %>% pivot_wider(names_from = metric, values_from = b) %>% arrange(class) %>% as.data.frame())
cat("\nVida1 check (Black, FA):\n"); print(TA %>% filter(group == "Black", metric == "FA") %>% select(sample, tract, beta) %>% pivot_wider(names_from = sample, values_from = beta) %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>% as.data.frame())
## ---------------- (B) PET checks
rdx <- function(f) { x <- file.path(S, f); bind_rows(lapply(grep("Inclusion", excel_sheets(x), value = TRUE), function(s) read_excel(x, sheet = s, col_types = "text"))) }
fbb <- rdx("HABS_HD_RP_8_FBB_PET_data_BraskieLab_20260501.xlsx") %>% transmute(ID = as.integer(as.numeric(Med_ID)), t = as.numeric(FBB_PET_year) + as.numeric(FBB_PET_month) / 12, pet_scanner_A = Scanner_PET,
  `Amyloid: cingulate` = as.numeric(AntPostCingulate_FBB_SUVR), `Amyloid: frontal` = as.numeric(Frontal_FBB_SUVR), `Amyloid: parietal` = as.numeric(LatParietal_FBB_SUVR), `Amyloid: temporal` = as.numeric(LatTemporal_FBB_SUVR), `Amyloid: global` = as.numeric(Global_FBB_SUVR))
pit <- rdx("HABS_HD_RP_8_PI2620_PET_Data_BraskieLab_20260501.xlsx") %>% transmute(ID = as.integer(as.numeric(Med_ID)), t = as.numeric(PI2620_PET_year) + as.numeric(PI2620_PET_month) / 12, pet_scanner_T = Scanner_PET,
  `Tau: MTL (mean)` = as.numeric(Medial_Temporal_PI2620_SUVR), `Tau: MTL (median)` = as.numeric(Median_Medial_Temporal_PI2620_SUVR), `Tau: PCC (mean)` = as.numeric(Posterior_Cingulate_PI2620_SUVR),
  `Tau: PCC (median)` = as.numeric(Median_Posterior_Cingulate_PI2620_SUVR), `Tau: parietal (mean)` = as.numeric(Lateral_Parietal_PI2620_SUVR), `Tau: parietal (eroded)` = as.numeric(Eroded_Lateral_Parietal_PI2620_SUVR))
nearest <- function(x, win = 1.5) inner_join(dd %>% select(ID, dt), x, by = "ID") %>% mutate(g = abs(t - dt)) %>% filter(g <= win) %>% group_by(ID) %>% slice_min(g, n = 1, with_ties = FALSE) %>% ungroup() %>% select(-t, -dt, -g)
HP <- H %>% left_join(nearest(fbb), by = "ID") %>% left_join(nearest(pit), by = "ID")
preds <- c(grep("^Amyloid", names(HP), value = TRUE), grep("^Tau", names(HP), value = TRUE))
for (x in preds) HP[[x]] <- zs(HP[[x]])
ok <- function(d, e) { t <- trimws(strsplit(e, "\\+")[[1]]); t <- t[t != ""]; paste(t[sapply(t, function(v) length(unique(na.omit(d[[v]]))) > 1)], collapse = " + ") }
strat <- function(d, y, x, extra) { d <- d[complete.cases(d[, c(y, x, all.vars(as.formula(paste("~", extra))))]), ]; d$X <- d[[x]]; d <- droplevels(d)
  r <- bind_rows(lapply(levels(d$eth3), function(g) { dg <- droplevels(d[d$eth3 == g, ]); if (nrow(dg) < 30) return(NULL)
    s <- summary(lm(as.formula(paste(y, "~ X +", ok(dg, extra))), dg))$coef["X", ]; data.frame(group = g, n = nrow(dg), b = s[1], se = s[2], p = s[4]) }))
  e <- ok(d, extra); r$p_int <- anova(lm(as.formula(paste(y, "~ X + eth3 +", e)), d), lm(as.formula(paste(y, "~ X * eth3 +", e)), d))$`Pr(>F)`[2]; r }
PB <- list()
for (mk in c("z_ALPS", "z_PVeD")) for (x in preds) { ps <- if (startsWith(x, "Amyloid")) "pet_scanner_A" else "pet_scanner_T"
  for (adj in c("main", "main + projection FA/RD")) { e <- paste(cv, "+", ps, if (adj != "main") "+ z_projFA + z_projRD" else "")
    PB[[length(PB) + 1]] <- strat(HP, mk, x, e) %>% mutate(marker = sub("z_", "", mk), predictor = x, adjustment = adj, .before = 1) } }
PB <- bind_rows(PB); write.csv(PB, file.path(o3, "R10_pet_associations.csv"), row.names = FALSE)
cat("\n=== R10 HABS-HD index ~ PET by group ===\n"); print(PB %>% mutate(s = sprintf("%+.3f%s", b, ifelse(p < .05, "*", ""))) %>% select(marker, adjustment, predictor, group, s, p_int) %>% pivot_wider(names_from = group, values_from = s) %>% mutate(p_int = signif(p_int, 2)) %>% as.data.frame())
