# ==============================================================================
# 06_jhu_tracts_29regions_16tracts.R
# Computes v2 HABS-HD JHU-ICBM white-matter tract differences (exact nobs,
# 100% rescued scanners, MICE covariates, both Vida1 same-scanner and All):
#   1) Hemisphere-specific (29 JHU-ICBM 3D atlas regions: 13 L/R pairs + 3 CC)
#      exported with jhu_icbm48_lut.csv for VisualTract 3D rendering
#   2) Bilateral 16 JHU tracts x 4 metrics (FA, MD, RD, AD) for v2 heatmap
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
})

base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
S    <- file.path(base, "HABS_HD_studydata")
o2   <- file.path(p, "revision_v3")
at   <- file.path(p, "atlas")

V2   <- readRDS(file.path(o2, "analytic_v2.rds"))
h_c1 <- V2$HABS_mice[[1]]
zs   <- function(x) as.numeric(scale(x))

# Match baseline DTI_ROI scan to our 3,946 HABS-HD participants (using rescued yr_v2, or earliest baseline scan)
dd_dates <- read.csv(file.path(p, "habs_alps_analytic.csv")) %>%
  transmute(ID = MED_ID, d = as.Date(dti_date),
            yr = as.integer(format(d, "%Y")), mon = as.integer(format(d, "%m")))

roi_raw <- read_excel(file.path(S, "HABS_HD_RP_8_DTI_ROI_Results.xlsx"), col_types = "text") %>%
  mutate(ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
         yr = suppressWarnings(as.integer(as.numeric(Year))),
         mon = suppressWarnings(as.integer(as.numeric(Month)))) %>%
  filter(!is.na(ID), !is.na(yr))

# Exact (ID, yr, mon) match where dti_date exists; earliest baseline scan for the 62 rescued subjects!
roi_exact <- roi_raw %>%
  inner_join(dd_dates %>% filter(!is.na(yr)) %>% dplyr::select(ID, yr, mon), by = c("ID", "yr", "mon")) %>%
  distinct(ID, .keep_all = TRUE)

missing_ids <- setdiff(h_c1$ID, roi_exact$ID)
roi_rescued <- roi_raw %>%
  filter(ID %in% missing_ids) %>%
  arrange(ID, yr, mon) %>%
  distinct(ID, .keep_all = TRUE)

roi <- bind_rows(roi_exact, roi_rescued) %>% distinct(ID, .keep_all = TRUE)
cat("Matched baseline JHU tract scans:", nrow(roi), "of", nrow(h_c1), "(rescued +", nrow(roi_rescued), ")\n")

# Build JHU-ICBM-48 LUT matching atlas/JHU_1mm.nii.gz & atlas/JHU_labels.csv
jhu_raw_lut <- read.csv(file.path(at, "JHU_labels.csv"), header = FALSE, col.names = c("id", "atlas_name"))

# Map the 16 HABS-HD tracts (13 bilateral -> 26 L/R labels + 3 midline CC labels = 29 labels in JHU_1mm.nii.gz)
tract_defs <- tribble(
  ~tract_bi, ~class,         ~roi_stem,                              ~id_L, ~id_R, ~short_L,    ~short_R,
  "CST",     "Projection",   "Corticospinal_tract",                   8L,    7L,   "CST_L",     "CST_R",
  "ALIC",    "Projection",   "Anterior_limb_of_internal_capsule",    18L,   17L,   "ALIC_L",    "ALIC_R",
  "PLIC",    "Projection",   "Posterior_limb_of_internal_capsule",   20L,   19L,   "PLIC_L",    "PLIC_R",
  "PTR",     "Projection",   "Posterior_thalamic_radiation",         30L,   29L,   "PTR_L",     "PTR_R",
  "ACR",     "Projection",   "Anterior_corona_radiata",              24L,   23L,   "ACR_L",     "ACR_R",
  "SCR",     "Projection",   "Superior_corona_radiata",              26L,   25L,   "SCR_L",     "SCR_R",
  "PCR",     "Projection",   "Posterior_corona_radiata",             28L,   27L,   "PCR_L",     "PCR_R",
  "CG-cing", "Limbic",       "Cingulum_(cingulate_gyrus)",           36L,   35L,   "CGcing_L",  "CGcing_R",
  "CG-hipp", "Limbic",       "Cingulum_(hippocampus)",               38L,   37L,   "CGhipp_L",  "CGhipp_R",
  "SLF",     "Association",  "Superior_longitudinal_fasciculus",     42L,   41L,   "SLF_L",     "SLF_R",
  "SFOF",    "Association",  "Superior_fronto-occipital_fasciculus", 44L,   43L,   "SFOF_L",    "SFOF_R",
  "IFOF",    "Association",  "Inferior_fronto-occipital_fasciculus", 32L,   31L,   "IFOF_L",    "IFOF_R",
  "UF",      "Association",  "Uncinate_fasciculus",                  46L,   45L,   "UF_L",      "UF_R",
  "GCC",     "Commissural",  "Genu_of_corpus_callosum",               3L,    3L,   "GCC",       "GCC",
  "BCC",     "Commissural",  "Body_of_corpus_callosum",               4L,    4L,   "BCC",       "BCC",
  "SCC",     "Commissural",  "Splenium_of_corpus_callosum",           5L,    5L,   "SCC",       "SCC"
)

lut_aliases <- bind_rows(
  tract_defs %>% filter(id_L != id_R) %>% transmute(id = id_L, short = short_L, tract_bi, hemi = "L", class),
  tract_defs %>% filter(id_L != id_R) %>% transmute(id = id_R, short = short_R, tract_bi, hemi = "R", class),
  tract_defs %>% filter(id_L == id_R) %>% transmute(id = id_L, short = short_L, tract_bi, hemi = "Midline", class)
)

jhu48_lut <- jhu_raw_lut %>%
  left_join(lut_aliases, by = "id") %>%
  mutate(short = ifelse(is.na(short), paste0("JHU_", id), short),
         name = gsub("_", " ", atlas_name)) %>%
  dplyr::select(id, short, name, atlas_name, tract_bi, hemi, class)

write.csv(jhu48_lut, file.path(at, "jhu_icbm48_lut.csv"), row.names = FALSE)
cat("Saved atlas/jhu_icbm48_lut.csv (48 labels,", sum(!is.na(jhu48_lut$tract_bi)), "measured HABS-HD regions)\n")

get_col <- function(m, stem, side) {
  nms <- names(roi)
  hit <- nms[startsWith(nms, paste0(m, "_", stem)) & grepl(paste0("_", side, "$"), nms)]
  stopifnot(length(hit) == 1)
  v <- suppressWarnings(as.numeric(roi[[hit]]))
  v[!is.na(v) & v <= 0] <- NA_real_
  v
}

# Extract both hemisphere-specific (29 regions) and bilateral (16 tracts) values
TT_lr <- roi %>% dplyr::select(ID)
TT_bi <- roi %>% dplyr::select(ID)

for (m in c("FA", "MD", "RD", "AD")) {
  for (i in seq_len(nrow(tract_defs))) {
    rw <- tract_defs[i, ]
    vL <- get_col(m, rw$roi_stem, "left")
    vR <- get_col(m, rw$roi_stem, "right")
    vB <- (vL + vR) / 2
    TT_bi[[paste0(m, "__", rw$tract_bi)]] <- zs(vB)
    if (rw$id_L == rw$id_R) {
      TT_lr[[paste0(m, "__", rw$id_L)]] <- zs(vB)
    } else {
      TT_lr[[paste0(m, "__", rw$id_L)]] <- zs(vL)
      TT_lr[[paste0(m, "__", rw$id_R)]] <- zs(vR)
    }
  }
}

HT_bi <- h_c1 %>% inner_join(TT_bi, by = "ID")
HT_lr <- h_c1 %>% inner_join(TT_lr, by = "ID")

cov_rhs <- "age + female + edu + z_ICV + scan_year_f + z_ADI + z_inc"

run_tract_regs <- function(df_in, cols_vec, is_lr = FALSE) {
  out_l <- list()
  for (smp in c("Vida1", "All")) {
    d <- if (smp == "Vida1") df_in %>% filter(scanner == "Vida1") else df_in
    for (cn in cols_vec) {
      f <- as.formula(paste0("`", cn, "` ~ eth3 + ", cov_rhs))
      mod <- lm(f, data = d)
      s <- summary(mod)$coef
      pts <- strsplit(cn, "__")[[1]]
      for (g in c("Black", "Hispanic")) {
        kn <- paste0("eth3", g)
        out_l[[length(out_l)+1]] <- data.frame(
          sample = smp, metric = pts[1],
          region = pts[2], group = g,
          n = nobs(mod),
          beta = s[kn, 1], se = s[kn, 2], p = s[kn, 4],
          row.names = NULL
        )
      }
    }
  }
  bind_rows(out_l) %>%
    group_by(sample, metric, group) %>%
    mutate(q = p.adjust(p, method = "BH")) %>%
    ungroup()
}

res_bi <- run_tract_regs(HT_bi, setdiff(names(TT_bi), "ID"), is_lr = FALSE) %>%
  rename(tract = region) %>%
  left_join(tract_defs %>% dplyr::select(tract = tract_bi, class), by = "tract")

res_lr <- run_tract_regs(HT_lr, setdiff(names(TT_lr), "ID"), is_lr = TRUE) %>%
  mutate(id = as.integer(region)) %>%
  left_join(jhu48_lut %>% dplyr::select(id, short, name, tract_bi, hemi, class), by = "id") %>%
  mutate(beta_sig = ifelse(q < 0.05, beta, 0))

write.csv(res_bi, file.path(o2, "V2_R9_tract_differences_bilateral16.csv"), row.names = FALSE)
write.csv(res_lr, file.path(o2, "V2_R9_tract_differences_hemisphere29.csv"), row.names = FALSE)

cat("Saved V2_R9_tract_differences_bilateral16.csv (n Vida1 =", res_bi$n[res_bi$sample=="Vida1"][1],
    "| n All =", res_bi$n[res_bi$sample=="All"][1], ")\n")
cat("Summary of Vida1 Black vs White hemisphere-specific effects (29 JHU regions):\n")
print(res_lr %>% filter(sample == "Vida1", group == "Black") %>%
        group_by(metric) %>%
        summarise(n = first(n), n_sig_q05 = sum(q < 0.05), min_beta = round(min(beta), 3), max_beta = round(max(beta), 3)))
