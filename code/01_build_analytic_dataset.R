# ==============================================================================
# 01_build_analytic_dataset.R
# Build harmonized HABS-HD + ADNI analytic dataset (N = 5124), ComBat harmonization,
# and FCS-PMM multiple imputation (m = 20; seed 2026). Writes to analysis/revision_v3/.
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
})

set.seed(2026)
base <- Sys.getenv("PROJECT_DIR", ".")
p    <- file.path(base, "analysis")
S    <- file.path(base, "HABS_HD_studydata")
out  <- file.path(p, "revision_v3")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

zs <- function(x) as.numeric(scale(x))
r_int <- function(x) {
  ok <- !is.na(x)
  res <- rep(NA_real_, length(x))
  res[ok] <- qnorm((rank(x[ok], ties.method = "average") - 0.5) / sum(ok))
  res
}
num_clean <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.na(x) & x < -900] <- NA_real_
  x
}

R1 <- readRDS(file.path(p, "revision_v1", "analytic_rev.rds"))
H  <- R1$HABS
A  <- R1$ADNI

# Strictly retain missing ADNI clinical diagnosis and APOE genotype as NA
A$impaired[is.na(A$dx)] <- NA
f_adni_merged <- file.path(base, "ADNI", "adni_alps_merged.rds")
if (file.exists(f_adni_merged)) {
  merged_adni <- readRDS(f_adni_merged)
  geno_adni <- merged_adni$geno[match(A$ID, merged_adni$PTID)]
  A$apoe4[is.na(geno_adni) | geno_adni == ""] <- NA
}

cat("=== 1. RESCUING HABS-HD SCANNER & SCAN_YEAR (69 MISSING IN V1) ===\n")
cat("v1 missing scanner:", sum(is.na(H$scanner)), "| v1 missing yr:", sum(is.na(H$yr)), "\n")

# Load official Release 8 DTI_ROI and Whole_Brain_Volume to rescue the 62 missing-date rows + 7 2024 rows
dti_roi <- read_excel(file.path(S, "HABS_HD_RP_8_DTI_ROI_Results.xlsx"), col_types = "text") %>%
  transmute(ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
            roi_yr = suppressWarnings(as.integer(as.numeric(Year))),
            roi_mo = suppressWarnings(as.integer(as.numeric(Month))),
            roi_prot = Protocol) %>%
  filter(!is.na(ID), !is.na(roi_yr)) %>%
  arrange(ID, roi_yr, roi_mo) %>%
  distinct(ID, .keep_all = TRUE)

wbv_f <- file.path(S, "HABS_HD_RP_8_Whole_Brain_Volume_Data_BraskieLab_20260501.xlsx")
wbv <- bind_rows(lapply(grep("Included", excel_sheets(wbv_f), value = TRUE), function(sh) {
  read_excel(wbv_f, sheet = sh, col_types = "text")
})) %>%
  transmute(ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
            tp = Time_point_MRI,
            wbv_yr = suppressWarnings(as.integer(as.numeric(MRI_year))),
            wbv_sc = sub("Vida1a", "Vida1", Scanner_MRI),
            BrainSegNotVent = suppressWarnings(as.numeric(BrainSegNotVent)),
            ICV_WBV = suppressWarnings(as.numeric(ICV_HD))) %>%
  filter(!is.na(ID)) %>%
  arrange(ID, tp) %>%
  distinct(ID, .keep_all = TRUE)

# Raw HABS-HD DTI file for acquisition hour
raw_h_dti <- read_excel(file.path(base, "HABS_HD/HABS-HD_PVeD_DTI-ALPS_G-ALPS.xlsx"), sheet = 1) %>%
  transmute(ID = suppressWarnings(as.integer(as.numeric(Subject_ID))),
            t_str = as.character(`DTI_采集时刻`)) %>%
  mutate(hour = suppressWarnings({
    hh <- as.numeric(substr(t_str, 1, 2))
    mm <- as.numeric(substr(t_str, 4, 5))
    ifelse(!is.na(hh) & !is.na(mm), hh + mm / 60, NA_real_)
  })) %>%
  distinct(ID, .keep_all = TRUE)

# Clinical MRI read (KING_MRI_SCALE at Visit 1)
cr <- read.csv(file.path(S, "clinicalreads_04Nov2026.csv")) %>%
  filter(VISIT_ID == 1) %>%
  transmute(ID = MED_ID, king_mri = num_clean(KING_MRI_SCALE)) %>%
  filter(!is.na(king_mri)) %>%
  distinct(ID, .keep_all = TRUE)

# Cortical thickness Meta-ROI (Scan 1 Included)
ct_f <- file.path(S, "HABS_HD_RP_8_CorticalThickness_ATN_MetaROI_Data_BraskieLab_20260501.xlsx")
ct_df <- read_excel(ct_f, sheet = "Scan 1 - Inclusions", col_types = "text") %>%
  transmute(ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
            ct_meta = suppressWarnings(as.numeric(CorticalThickness_MetaROI))) %>%
  filter(!is.na(ID), !is.na(ct_meta)) %>%
  distinct(ID, .keep_all = TRUE)

# Plasma biomarkers (Visit 1 preferred, else earliest valid) from RP_HD_7_Biomarkers.xlsx
bio_raw <- read_excel(file.path(S, "RP_HD_7_Biomarkers.xlsx"), sheet = 1)
coalesce_num <- function(df, cols) {
  res <- rep(NA_real_, nrow(df))
  for (cc in intersect(cols, names(df))) {
    v <- num_clean(df[[cc]])
    v[!is.na(v) & v <= 0] <- NA_real_
    idx <- is.na(res) & !is.na(v)
    res[idx] <- v[idx]
  }
  res
}
bio_df <- bio_raw %>%
  transmute(ID = suppressWarnings(as.integer(as.numeric(Med_ID))),
            VISIT_ID = suppressWarnings(as.integer(as.numeric(Visit_ID))),
            pl_ptau217 = coalesce_num(bio_raw, c("r7_QTX_Plasma_pTau217_V2", "r7_QTX_Plasma_pTau217_PLUS")),
            pl_gfap    = coalesce_num(bio_raw, c("r7_QTX_Plasma_GFAP", "r7_QTX_Plasma_GFAP_PLUS", "r5_QTX_Plasma_GFAP")),
            pl_nfl     = coalesce_num(bio_raw, c("r7_QTX_Plasma_NfL_V2", "r5_QTX_Plasma_NfL", "r3_QTX_Plasma_NfL")),
            pl_ab42    = coalesce_num(bio_raw, c("r7_QTX_Plasma_Abeta42", "r5_QTX_Plasma_Abeta42")),
            pl_ab40    = coalesce_num(bio_raw, c("r7_QTX_Plasma_Abeta40", "r5_QTX_Plasma_Abeta40"))) %>%
  mutate(pl_ab42_40 = ifelse(!is.na(pl_ab42) & !is.na(pl_ab40) & pl_ab40 > 0, pl_ab42 / pl_ab40, NA_real_)) %>%
  filter(!is.na(ID)) %>%
  arrange(ID, VISIT_ID)

pick_first_non_na <- function(df, col) {
  df %>% filter(!is.na(.data[[col]])) %>% distinct(ID, .keep_all = TRUE) %>% select(ID, all_of(col))
}

H <- H %>%
  left_join(dti_roi, by = "ID") %>%
  left_join(wbv %>% select(ID, wbv_yr, wbv_sc), by = "ID") %>%
  left_join(raw_h_dti %>% select(ID, hour), by = "ID") %>%
  left_join(cr, by = "ID") %>%
  left_join(ct_df, by = "ID") %>%
  left_join(pick_first_non_na(bio_df, "pl_gfap"), by = "ID") %>%
  left_join(pick_first_non_na(bio_df, "pl_nfl"), by = "ID") %>%
  left_join(pick_first_non_na(bio_df, "pl_ab42_40"), by = "ID") %>%
  left_join(pick_first_non_na(bio_df, "pl_ptau217"), by = "ID") %>%
  mutate(
    # Rescue yr and scanner cleanly:
    yr_v2 = ifelse(!is.na(yr), yr, ifelse(!is.na(roi_yr), roi_yr, wbv_yr)),
    scanner_chr = as.character(scanner),
    scanner_chr = ifelse(is.na(scanner_chr) & !is.na(wbv_sc) & wbv_sc %in% c("Skyra", "Vida1"), wbv_sc, scanner_chr),
    scanner_chr = ifelse(is.na(scanner_chr) & yr_v2 <= 2020, "Skyra",
                  ifelse(is.na(scanner_chr) & yr_v2 >= 2021, "Vida1", scanner_chr)),
    scanner = factor(scanner_chr, levels = c("Skyra", "Vida1")),
    scan_year_f = factor(yr_v2),
    dti_protocol = ifelse(is.na(dti_protocol), roi_prot, dti_protocol),
    ptau217 = ifelse(!is.na(ptau217) & ptau217 > 0, ptau217, pl_ptau217),
    z_log_ptau217 = zs(log(ifelse(!is.na(ptau217) & ptau217 > 0, ptau217, NA_real_))),
    z_log_gfap    = zs(log(pl_gfap)),
    z_log_nfl     = zs(log(pl_nfl)),
    z_ab42_40     = zs(pl_ab42_40),
    z_ct_meta     = zs(ct_meta)
  )

cat("v2 missing scanner:", sum(is.na(H$scanner)), "| v2 missing scan_year_f:", sum(is.na(H$scan_year_f)), "\n")
print(table(H$scan_year_f, H$scanner, useNA = "ifany"))

cat("\n=== 2. ENRICHING ADNI (SCANNER VENDOR/SHELL, ADI, FREESURFER VENTRICLES, PLASMA, COMBAT) ===\n")
raw_a_dti <- read_excel(file.path(base, "ADNI/PVeD_DTI-ALPS_G-ALPS.xlsx"), sheet = 1) %>%
  transmute(ID = PTID,
            image_id = suppressWarnings(as.integer(as.numeric(ADNI_ImageDataID))),
            dti_dt = as.Date(substr(as.character(`DTI_扫描日期`), 1, 10))) %>%
  distinct(ID, .keep_all = TRUE)

am_raw <- readRDS(file.path(base, "ADNI/adni_alps_merged.rds")) %>%
  transmute(ID = PTID,
            dti_dt_am = as.Date(dti_date),
            pl_gfap = ifelse(!is.na(GFAP_Q) & GFAP_Q > 0, GFAP_Q, NA_real_),
            pl_nfl  = ifelse(!is.na(NfL_Q) & NfL_Q > 0, NfL_Q, NA_real_),
            pl_ab42_40 = ifelse(!is.na(AB42_AB40_F) & AB42_AB40_F > 0, AB42_AB40_F, NA_real_),
            hour = hour,
            dEXF = dEXF,
            fu_yrs = fu_yrs) %>%
  distinct(ID, .keep_all = TRUE)

## ADNI tables: read the frozen CSV snapshot (ADNIMERGE2 0.1.4, 06_Raw_and_Reference_Data/ADNI/ADNIMERGE2_snapshot/)
## when it is present; otherwise fall back to the installed ADNIMERGE2 package.
adni_snap <- file.path(base, "ADNI", "ADNIMERGE2_snapshot")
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
e_adni <- list(ADI = adni_tab("ADI"), MRIQC = adni_tab("MRIQC"), UCSFFSX7 = adni_tab("UCSFFSX7"))

# 2a. ADNI Neighborhood ADI
adni_adi <- e_adni$ADI %>%
  transmute(ID = PTID, adi = suppressWarnings(as.numeric(ADINATIONAL))) %>%
  filter(!is.na(ID), !is.na(adi), adi >= 0) %>%
  distinct(ID, .keep_all = TRUE)

# 2b. ADNI Scanner Manufacturer & Protocol from MRIQC
mriqc_dti <- e_adni$MRIQC %>%
  filter(SeriesType == "dMRI" | grepl("DTI|Diff|Axial MB", SeriesDescription, ignore.case = TRUE)) %>%
  transmute(image_id = suppressWarnings(as.integer(as.numeric(image_id))),
            ID = ParticipantID,
            qc_dt = as.Date(StudyDate),
            vendor_raw = ScannerManufacturer,
            scanner_model = ScannerModel,
            prot_phase = MRIProtocolPhase,
            ser_desc = SeriesDescription,
            acq_type = AcquisitionType)

# Match first by exact image_id, then by nearest StudyDate within 60 days
m_img <- raw_a_dti %>%
  left_join(mriqc_dti %>% filter(!is.na(image_id)) %>% distinct(image_id, .keep_all = TRUE) %>%
              select(image_id, vendor_1 = vendor_raw, phase_1 = prot_phase, desc_1 = ser_desc),
            by = "image_id")
m_dt <- raw_a_dti %>%
  inner_join(mriqc_dti %>% filter(!is.na(ID), !is.na(qc_dt)), by = "ID", relationship = "many-to-many") %>%
  mutate(gap = abs(as.numeric(dti_dt - qc_dt))) %>%
  filter(gap <= 60) %>%
  arrange(ID, gap) %>%
  distinct(ID, .keep_all = TRUE) %>%
  select(ID, vendor_2 = vendor_raw, phase_2 = prot_phase, desc_2 = ser_desc)

adni_sc <- m_img %>%
  left_join(m_dt, by = "ID") %>%
  transmute(ID,
            vendor = coalesce(vendor_1, vendor_2),
            vendor = case_when(
              grepl("Siemens", vendor, ignore.case = TRUE) ~ "Siemens",
              grepl("GE", vendor, ignore.case = TRUE) ~ "GE",
              grepl("Philips", vendor, ignore.case = TRUE) ~ "Philips",
              TRUE ~ NA_character_
            ),
            prot_phase = coalesce(phase_1, phase_2),
            ser_desc = coalesce(desc_1, desc_2),
            multiband = as.integer(grepl("MB|Multiband|Advanced", coalesce(ser_desc, ""), ignore.case = TRUE)))

# 2c. ADNI FreeSurfer 7 Bilateral Lateral Ventricle, Choroid Plexus & Corpus Callosum volumes
fs7 <- e_adni$UCSFFSX7 %>%
  transmute(ID = PTID,
            fs_dt = as.Date(EXAMDATE),
            lat_vent = suppressWarnings(as.numeric(ST37SV) + as.numeric(ST96SV)),
            inf_lat_vent = suppressWarnings(as.numeric(ST30SV) + as.numeric(ST89SV)),
            choroid_plexus = suppressWarnings(as.numeric(ST21SV) + as.numeric(ST80SV)),
            cc_vol = suppressWarnings(as.numeric(ST2SV) + as.numeric(ST3SV) + as.numeric(ST4SV) + as.numeric(ST5SV) + as.numeric(ST6SV))) %>%
  filter(!is.na(ID), !is.na(fs_dt), !is.na(lat_vent))

adni_fs <- raw_a_dti %>%
  inner_join(fs7, by = "ID", relationship = "many-to-many") %>%
  mutate(gap = abs(as.numeric(dti_dt - fs_dt))) %>%
  filter(gap <= 270) %>%
  arrange(ID, gap) %>%
  distinct(ID, .keep_all = TRUE) %>%
  select(ID, lat_vent, inf_lat_vent, choroid_plexus, cc_vol)

A <- A %>%
  left_join(am_raw, by = "ID") %>%
  left_join(adni_adi, by = "ID") %>%
  left_join(adni_sc, by = "ID") %>%
  left_join(adni_fs, by = "ID") %>%
  mutate(
    scan_year_f = factor(scan_year),
    vendor = factor(vendor),
    z_ADI = zs(adi),
    z_lat_vent = zs(log(lat_vent / ICV)),
    z_choroid  = zs(log(choroid_plexus / ICV)),
    z_cc_vol   = zs(cc_vol / ICV),
    z_log_ptau217 = zs(log(ifelse(!is.na(ptau217) & ptau217 > 0, ptau217, NA_real_))),
    z_log_gfap    = zs(log(pl_gfap)),
    z_log_nfl     = zs(log(pl_nfl)),
    z_ab42_40     = zs(pl_ab42_40)
  )

cat("ADNI matched ADI:", sum(!is.na(A$adi)), "of", nrow(A),
    "| matched vendor:", sum(!is.na(A$vendor)),
    "| matched FreeSurfer7 lat_vent:", sum(!is.na(A$z_lat_vent)),
    "| matched CSFfrac:", sum(!is.na(A$z_CSFfrac)),
    "| matched WMH:", sum(!is.na(A$z_WM)), "\n")
print(table(A$vendor, A$eth3, useNA = "ifany"))

cat("\n=== 3. TENSOR GEOMETRY, CROSSING-FIBRE RATIOS, ROI MD & RANK-INT ===\n")
add_tensor_features <- function(d) {
  d %>% mutate(
    Dxx_proj  = (Dxx_L_proj  + Dxx_R_proj)  / 2,
    Dyy_proj  = (Dyy_L_proj  + Dyy_R_proj)  / 2,
    Dzz_proj  = (Dzz_L_proj  + Dzz_R_proj)  / 2,
    Dxx_assoc = (Dxx_L_assoc + Dxx_R_assoc) / 2,
    Dyy_assoc = (Dyy_L_assoc + Dyy_R_assoc) / 2,
    Dzz_assoc = (Dzz_L_assoc + Dzz_R_assoc) / 2,
    ratio_proj  = (Dxx_L_proj / Dyy_L_proj + Dxx_R_proj / Dyy_R_proj) / 2,
    ratio_assoc = (Dxx_L_assoc / Dzz_L_assoc + Dxx_R_assoc / Dzz_R_assoc) / 2,
    # Biophysical crossing-fibre directional dominance in projection ROI (z-fibres vs y-crossing SLF fibres)
    cross_Dzz_Dyy_proj = (Dzz_L_proj / Dyy_L_proj + Dzz_R_proj / Dyy_R_proj) / 2,
    # Local ROI Mean Diffusivity (isotropic diffusivity control per Chen et al. 2025)
    MD_proj  = (Dxx_proj  + Dyy_proj  + Dzz_proj)  / 3,
    MD_assoc = (Dxx_assoc + Dyy_assoc + Dzz_assoc) / 3,
    # Standardized tensor metrics
    z_Dxx_proj  = zs(Dxx_proj),  z_Dyy_proj  = zs(Dyy_proj),  z_Dzz_proj  = zs(Dzz_proj),
    z_Dxx_assoc = zs(Dxx_assoc), z_Dyy_assoc = zs(Dyy_assoc), z_Dzz_assoc = zs(Dzz_assoc),
    z_ratio_proj  = zs(ratio_proj),
    z_ratio_assoc = zs(ratio_assoc),
    z_cross_proj  = zs(log(cross_Dzz_Dyy_proj)),
    z_MD_proj     = zs(MD_proj),
    z_MD_assoc    = zs(MD_assoc),
    # Rank-based inverse normal transformed outcomes (Huang et al. Nat Commun 2025)
    int_ALPS  = r_int(ALPS),
    int_GALPS = r_int(GALPS),
    int_PVeD  = r_int(PVeD)
  )
}
H <- add_tensor_features(H)
A <- add_tensor_features(A)

# Empirical Bayes ComBat harmonization across ADNI sites for ALPS, GALPS, PVeD (Johnson, Li & Rabinovic 2007)
eb_combat_1d <- function(Y, batch, X) {
  # Y: n x p matrix (complete rows), batch: factor, X: design matrix (with intercept)
  batch <- droplevels(as.factor(batch))
  tab <- table(batch)
  # Pool singleton sites into "Other_small" so variance is identifiable
  small <- names(tab[tab < 3])
  b_chr <- as.character(batch)
  if (length(small) > 0) b_chr[b_chr %in% small] <- "Pooled_Small_Site"
  b <- droplevels(as.factor(b_chr))
  B <- model.matrix(~ b - 1)
  n_b <- colSums(B); N <- nrow(Y); p <- ncol(Y)
  # Step 1: Standardize data removing covariate effects X (excluding intercept, absorbed by batch means)
  X_noy <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  XZ <- cbind(B, X_noy)
  coef_all <- qr.solve(XZ, Y)
  alpha_b <- coef_all[seq_len(ncol(B)), , drop = FALSE]
  beta_x  <- coef_all[-seq_len(ncol(B)), , drop = FALSE]
  grand_mean <- as.numeric( (n_b / N) %*% alpha_b )
  resid_mat <- Y - XZ %*% coef_all
  var_pooled <- colSums(resid_mat^2) / (N - ncol(XZ))
  sd_pooled  <- sqrt(var_pooled)
  S_data <- sweep(Y - X_noy %*% beta_x, 2, grand_mean, "-")
  S_data <- sweep(S_data, 2, sd_pooled, "/")
  # Step 2: OLS batch location gamma_hat and scale delta_hat^2
  gamma_hat <- qr.solve(B, S_data) # M x p
  delta_hat2 <- matrix(1, nrow = ncol(B), ncol = p)
  for (i in seq_len(ncol(B))) {
    idx <- which(b == levels(b)[i])
    if (length(idx) > 1) {
      delta_hat2[i, ] <- apply(S_data[idx, , drop = FALSE], 2, var)
    }
  }
  delta_hat2[delta_hat2 < 1e-4] <- 1
  # Step 3: Empirical Bayes shrinkage across markers/batches
  gamma_bar <- mean(gamma_hat); tau2 <- max(var(as.numeric(gamma_hat)), 1e-4)
  m_d <- mean(delta_hat2); s2_d <- max(var(as.numeric(delta_hat2)), 1e-4)
  a_prior <- (2 * s2_d + m_d^2) / s2_d
  b_prior <- (m_d * s2_d + m_d^3) / s2_d
  gamma_star <- gamma_hat; delta_star2 <- delta_hat2
  for (i in seq_len(ncol(B))) {
    idx <- which(b == levels(b)[i]); ni <- length(idx)
    # Iterative EB solution
    g_old <- gamma_hat[i, ]; d_old <- delta_hat2[i, ]
    for (it in 1:15) {
      g_new <- (ni * tau2 * gamma_hat[i, ] + d_old * gamma_bar) / (ni * tau2 + d_old)
      ss <- colSums(sweep(S_data[idx, , drop = FALSE], 2, g_new, "-")^2)
      d_new <- (b_prior + 0.5 * ss) / (ni / 2 + a_prior - 1)
      g_old <- g_new; d_old <- d_new
    }
    gamma_star[i, ] <- g_old; delta_star2[i, ] <- d_old
  }
  # Step 4: Adjust data
  S_adj <- S_data
  for (i in seq_len(ncol(B))) {
    idx <- which(b == levels(b)[i])
    S_adj[idx, ] <- sweep(sweep(S_data[idx, , drop = FALSE], 2, gamma_star[i, ], "-"), 2, sqrt(delta_star2[i, ]), "/")
  }
  Y_combat <- sweep(S_adj, 2, sd_pooled, "*")
  Y_combat <- sweep(Y_combat, 2, grand_mean, "+") + X_noy %*% beta_x
  Y_combat
}

cc_cb <- complete.cases(A[, c("z_ALPS", "z_GALPS", "z_PVeD", "eth3", "age", "female", "edu", "z_ICV", "site")])
X_cb <- model.matrix(~ eth3 + age + female + edu + z_ICV, data = A[cc_cb, ])
Y_cb <- as.matrix(A[cc_cb, c("ALPS", "GALPS", "PVeD")])
Y_cb_out <- eb_combat_1d(Y_cb, A$site[cc_cb], X_cb)
A$z_ALPS_combat  <- NA_real_; A$z_ALPS_combat[cc_cb]  <- zs(Y_cb_out[, 1])
A$z_GALPS_combat <- NA_real_; A$z_GALPS_combat[cc_cb] <- zs(Y_cb_out[, 2])
A$z_PVeD_combat  <- NA_real_; A$z_PVeD_combat[cc_cb]  <- zs(Y_cb_out[, 3])
cat("ADNI ComBat harmonized non-NA:", sum(!is.na(A$z_ALPS_combat)), "\n")

cat("\n=== 4. CHAINED-EQUATION MULTIPLE IMPUTATION (FCS-PMM, m = 20) ===\n")
# Exact FCS with Bayesian linear regression + Predictive Mean Matching (k=5 donors) for continuous,
# and Bayesian/MLE logistic draw for binary variables. Outcomes included as predictors (Sterne et al. BMJ 2009),
# while missing outcomes themselves are NEVER overwritten in analysis!
fcs_pmm_impute <- function(df, imp_vars, bin_vars, aux_vars, M = 20, maxit = 10, k_donors = 5) {
  all_v <- unique(c(imp_vars, aux_vars))
  work <- df[, all_v, drop = FALSE]
  miss_map <- lapply(imp_vars, function(v) is.na(work[[v]]))
  names(miss_map) <- imp_vars
  
  # Initial marginal random draw
  init <- work
  for (v in all_v) {
    na_i <- is.na(init[[v]])
    if (any(na_i)) {
      obs <- init[[v]][!na_i]
      init[[v]][na_i] <- sample(obs, sum(na_i), replace = TRUE)
    }
  }
  
  imp_list <- vector("list", M)
  for (m in seq_len(M)) {
    cur <- init
    # Re-randomize initial missing draws per chain
    for (v in imp_vars) {
      na_i <- miss_map[[v]]
      if (any(na_i)) cur[[v]][na_i] <- sample(work[[v]][!na_i], sum(na_i), replace = TRUE)
    }
    for (it in seq_len(maxit)) {
      for (v in imp_vars) {
        na_i <- miss_map[[v]]
        if (!any(na_i)) next
        obs_i <- !na_i
        preds <- setdiff(all_v, v)
        f_imp <- as.formula(paste(v, "~", paste(preds, collapse = " + ")))
        if (v %in% bin_vars) {
          fit <- suppressWarnings(glm(f_imp, data = cur[obs_i, ], family = binomial()))
          b_hat <- coef(fit); V_b <- suppressWarnings(vcov(fit))
          ok_b <- !is.na(b_hat)
          b_hat <- b_hat[ok_b]; V_b <- V_b[ok_b, ok_b, drop = FALSE]
          # Posterior draw of beta
          b_star <- as.numeric(MASS::mvrnorm(1, mu = b_hat, Sigma = V_b + diag(1e-8, nrow(V_b))))
          mm_mis <- model.matrix(as.formula(paste("~", paste(preds, collapse = " + "))), data = cur[na_i, ])[, names(b_hat), drop = FALSE]
          p_mis <- 1 / (1 + exp(-as.numeric(mm_mis %*% b_star)))
          cur[[v]][na_i] <- rbinom(sum(na_i), 1, pmin(pmax(p_mis, 1e-4), 1 - 1e-4))
        } else {
          fit <- lm(f_imp, data = cur[obs_i, ])
          b_hat <- coef(fit); ok_b <- !is.na(b_hat)
          X_obs <- model.matrix(fit)[, ok_b, drop = FALSE]
          b_hat <- b_hat[ok_b]
          df_r <- max(nrow(X_obs) - ncol(X_obs), 10)
          s2_hat <- sum(resid(fit)^2) / rchisq(1, df_r)
          XtX_inv <- qr.solve(crossprod(X_obs) + diag(1e-6, ncol(X_obs)))
          b_star <- as.numeric(MASS::mvrnorm(1, mu = b_hat, Sigma = s2_hat * XtX_inv))
          # Type-1 PMM (Schenker & Taylor 1996 / Stef van Buuren mice): match X_mis %*% b_star to X_obs %*% b_hat
          yhat_obs <- as.numeric(X_obs %*% b_hat)
          X_mis <- model.matrix(as.formula(paste("~", paste(preds, collapse = " + "))), data = cur[na_i, ])[, names(b_hat), drop = FALSE]
          yhat_mis <- as.numeric(X_mis %*% b_star)
          y_obs_val <- cur[[v]][obs_i]
          drawn <- numeric(length(yhat_mis))
          for (j in seq_along(yhat_mis)) {
            d_abs <- abs(yhat_obs - yhat_mis[j])
            donors <- order(d_abs)[seq_len(min(k_donors, length(y_obs_val)))]
            drawn[j] <- y_obs_val[sample(donors, 1)]
          }
          cur[[v]][na_i] <- drawn
        }
      }
    }
    # Copy ONLY the imputed covariates back into a copy of df (leaving outcomes untouched!)
    out_m <- df
    for (v in imp_vars) out_m[[v]] <- cur[[v]]
    imp_list[[m]] <- out_m
  }
  imp_list
}

cat("Running MICE (FCS-PMM, m=20) for HABS-HD...\n")
H_imp_vars <- c("edu", "z_ICV", "z_ADI", "z_inc", "BMI", "diabetes", "htn")
H_aux_vars <- c("eth3", "age", "female", "scan_year_f", "spanish", "impaired", "z_ALPS", "z_GALPS", "z_PVeD")
cat("HABS missing counts before MICE:\n")
print(sapply(H[, H_imp_vars], function(x) sum(is.na(x))))
H_mice <- fcs_pmm_impute(H, imp_vars = H_imp_vars, bin_vars = c("diabetes", "htn"), aux_vars = H_aux_vars, M = 20, maxit = 10)

cat("Running MICE (FCS-PMM, m=20) for ADNI...\n")
A_imp_vars <- c("edu", "z_ICV", "z_ADI", "BMI", "SBP")
A_aux_vars <- c("eth3", "age", "female", "scan_year_f", "impaired", "z_ALPS", "z_GALPS", "z_PVeD")
cat("ADNI missing counts before MICE:\n")
print(sapply(A[, A_imp_vars], function(x) sum(is.na(x))))
A_mice <- fcs_pmm_impute(A, imp_vars = A_imp_vars, bin_vars = character(0), aux_vars = A_aux_vars, M = 20, maxit = 10)

# Verify imputed distributions match observed distributions closely
cat("HABS z_ADI mean/SD observed:", round(mean(H$z_ADI, na.rm=TRUE), 3), round(sd(H$z_ADI, na.rm=TRUE), 3),
    "| MICE chain 1:", round(mean(H_mice[[1]]$z_ADI), 3), round(sd(H_mice[[1]]$z_ADI), 3), "\n")
cat("ADNI z_ADI mean/SD observed:", round(mean(A$z_ADI, na.rm=TRUE), 3), round(sd(A$z_ADI, na.rm=TRUE), 3),
    "| MICE chain 1:", round(mean(A_mice[[1]]$z_ADI), 3), round(sd(A_mice[[1]]$z_ADI), 3), "\n")

v2_obj <- list(HABS = H, ADNI = A, HABS_mice = H_mice, ADNI_mice = A_mice)
dir.create(out, showWarnings = FALSE)
saveRDS(v2_obj, file.path(out, "analytic_v2.rds"))
cat("\nSaved revision_v3/analytic_v2.rds successfully!\n")
