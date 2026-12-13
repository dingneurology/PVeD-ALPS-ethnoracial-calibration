# 08_adni_dk_regional_pet.R
# ADNI cortical Desikan-Killiany (34 bilateral regions / 68 parcels) amyloid and tau PET associations
# by ethnoracial group with group x SUVR interaction and BH-FDR correction.
# Output: $PROJECT_DIR/analysis/paperA_enrich_v3/E11_adni_dk_regional.csv.
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggseg) })
p <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis"); e <- file.path(p, "paperA_enrich")
cv <- list(HABS = "age + female + edu + z_ICV + scan_year", ADNI = "age + female + edu + z_ICV + scan_year + site")
cvg <- function(co, dg) { r <- cv[[co]]; if (nlevels(droplevels(dg$site)) < 2) r <- sub(" \\+ site", "", r); if (nlevels(droplevels(dg$scan_year)) < 2) r <- sub(" \\+ scan_year", "", r); r }
strat <- function(co, d, y, x, extra = "", min_n = 30) { d <- d[!is.na(d[[y]]) & !is.na(d[[x]]), ]; d <- droplevels(d); d$X <- d[[x]]; d$Y <- d[[y]]
  res <- list(); for (g in levels(d$eth3)) { dg <- droplevels(d[d$eth3 == g, ]); if (nrow(dg) < min_n) next
    s <- summary(lm(as.formula(paste("Y ~ X +", cvg(co, dg), extra)), dg))$coef["X", ]; res[[g]] <- data.frame(group = g, n = nrow(dg), b = s[1], se = s[2], p = s[4]) }
  ok <- names(res); dd <- droplevels(d[d$eth3 %in% ok, ]); pint <- if (length(ok) > 1) anova(lm(as.formula(paste("Y ~ X + eth3 +", cv[[co]], extra)), dd), lm(as.formula(paste("Y ~ X * eth3 +", cv[[co]], extra)), dd))$`Pr(>F)`[2] else NA
  bind_rows(res) %>% mutate(p_int = pint) }
atl <- ggseg::dk();regs_dk <- setdiff(sort(unique(atl$core$region)), "corpus callosum")
key <- toupper(gsub(" ", "", regs_dk)); key[regs_dk == "banks of superior temporal sulcus"] <- "BANKSSTS"; col_dk <- setNames(paste0("CTX_", key, "_SUVR"), regs_dk)

## ADNI tables: read CSV snapshot ($PROJECT_DIR/ADNI/ADNIMERGE2_snapshot/, ADNIMERGE2 v0.1.4)
## when it is present; otherwise fall back to the installed ADNIMERGE2 package.
adni_snap <- file.path(Sys.getenv("PROJECT_DIR", "."), "ADNI", "ADNIMERGE2_snapshot")
adni_tab <- function(t) {
  f <- file.path(adni_snap, paste0(t, ".csv.gz"))
  if (file.exists(f)) {
    message("ADNI table ", t, ": snapshot ", f)
    return(utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE))
  }
  message("ADNI table ", t, ": installed ADNIMERGE2 ", as.character(utils::packageVersion("ADNIMERGE2")))
  e <- new.env(); utils::data(list = t, package = "ADNIMERGE2", envir = e)
  as.data.frame(get(t, envir = e))
}

## ---------- E11: ADNI DK-level associations
dA <- readRDS(file.path(e, "analytic_with_regional.rds"))$ADNI %>% mutate(ID = as.character(ID))
ad <- readRDS("./ADNI/adni_alps_merged.rds") %>% transmute(ID = as.character(PTID), dt = as.numeric(dti_date) / 365.25)
near <- function(x, win = 1) inner_join(ad, x, by = "ID") %>% mutate(g = abs(t - dt)) %>% filter(g <= win) %>% group_by(ID) %>% slice_min(g, n = 1, with_ties = FALSE) %>% ungroup() %>% select(-t, -dt, -g)
am <- adni_tab("UCBERKELEY_AMY_6MM") %>% filter(TRACER %in% c("FBP", "FBB")) %>% mutate(ID = as.character(PTID), t = as.numeric(as.Date(SCANDATE)) / 365.25) %>%
  select(ID, t, TRACER, all_of(unname(col_dk))) %>% group_by(TRACER) %>% mutate(across(all_of(unname(col_dk)), ~ as.numeric(scale(.x)))) %>% ungroup() %>% select(-TRACER)
ta <- adni_tab("UCBERKELEY_TAU_6MM") %>% mutate(ID = as.character(PTID), t = as.numeric(as.Date(SCANDATE)) / 365.25) %>% select(ID, t, all_of(unname(col_dk))) %>%
  mutate(across(all_of(unname(col_dk)), ~ as.numeric(scale(.x))))
PET <- list(Amyloid = near(am), Tau = near(ta))
E11 <- list()
for (pt in names(PET)) { dd <- dA %>% filter(eth3 %in% c("White", "Black")) %>% droplevels() %>% inner_join(PET[[pt]], by = "ID")
  for (mk in c("PVeD", "ALPS")) for (r in regs_dk) { res <- strat("ADNI", dd, paste0("z_", mk), col_dk[[r]]); if (nrow(res)) E11[[length(E11) + 1]] <- cbind(pet = pt, marker = mk, region = r, res) } }
E11 <- bind_rows(E11) %>% group_by(pet, marker, group) %>% mutate(q = p.adjust(p, "fdr")) %>% group_by(pet, marker) %>% mutate(q_int = p.adjust(ifelse(duplicated(region), NA, p_int), "fdr")) %>%
  group_by(pet, marker, region) %>% mutate(q_int = first(na.omit(q_int))) %>% ungroup()
e3 <- file.path(p, "paperA_enrich_v3"); dir.create(e3, showWarnings = FALSE)
write.csv(E11, file.path(e3, "E11_adni_dk_regional.csv"), row.names = FALSE)
cat("ADNI DK: regions with FDR q<0.05 by group\n"); print(E11 %>% group_by(pet, marker, group) %>% summarise(n_sig = sum(q < 0.05), n_p05 = sum(p < 0.05), min_q_int = round(min(q_int), 3), .groups = "drop"))
