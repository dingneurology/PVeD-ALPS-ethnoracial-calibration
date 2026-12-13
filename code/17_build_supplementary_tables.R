#!/usr/bin/env Rscript
# Build synced Supplementary_Tables_Source.xlsx matching Supplementary Tables 1-8F (22 sheets!)
suppressPackageStartupMessages(library(openxlsx))

base     <- file.path(Sys.getenv("PROJECT_DIR", "."), "analysis")
r3       <- file.path(base, "revision_v3")
f3       <- file.path(base, "final_v3")
rev      <- Sys.getenv("REV_OUT_DIR", file.path(base, "validation"))
supp_dir <- Sys.getenv("TABLE_OUT_DIR", file.path(base, "tables"))
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
old_xlsx <- file.path(supp_dir, "Supporting_Tables_Source.xlsx")
if (file.exists(old_xlsx)) file.remove(old_xlsx)
out_xlsx <- file.path(supp_dir, "Supplementary_Tables_Source.xlsx")

wb <- createWorkbook()
add_sheet <- function(name, df) {
  addWorksheet(wb, name)
  writeData(wb, name, df)
  setColWidths(wb, name, cols = seq_len(ncol(df)), widths = "auto")
}

# Supp Table 1: STROBE screening flow + analytic sample sizes (synced with Word Supplementary Table 1)
ss <- read.csv(file.path(f3, "SampleSizes.csv"), check.names = FALSE, stringsAsFactors = FALSE)
ss$Note <- gsub("fixed v1 bug", "cognitively impaired subset only", ss$Note)
ss$Note <- gsub("(?<![0-9,])([0-9]),([0-9]{3})(?![0-9])", "\\1\\2", ss$Note, perl = TRUE)
ss$N <- as.character(ss$N)
strobe_rows <- data.frame(
  Analysis = c("STROBE screening: HABS-HD QC-passed baseline DTI",
               "STROBE screening: ADNI QC-passed baseline DTI"),
  Cohort   = c("HABS-HD", "ADNI"),
  N        = c("3951 -> 3946", "1238 -> 1178"),
  Note     = c("Excluded 5 missing self-reported ethnoracial group (yielding 1300 White, 1108 Black, 1538 Hispanic; valid PVeD n = 3945, 1 QSDR registration failure)",
               "Excluded 59 outside 3 analytic groups (37 Asian, 17 multiracial, 3 AI/AN, 2 NH/PI) and 1 White missing age/scan year (yielding 918 White, 159 Black, 101 Hispanic; valid PVeD n = 1169)"),
  stringsAsFactors = FALSE
)
apoe_rows <- data.frame(
  Analysis = c("APOE e4 cross-sectional sensitivity (M4-M5)", "APOE e4 Cox progression sensitivity"),
  Cohort   = c("HABS-HD / ADNI", "HABS-HD + ADNI"),
  N        = c("2675 / 897", "2742"),
  Note     = c("Genotyped M5 complete-case subsets (HABS-HD Vida n = 1786; ADNI n = 897 of 1032 genotyped)",
               "415 progression events (n = 1971, 285 events HABS-HD; n = 771, 130 events ADNI; n = 2736, 413 for PVeD)"),
  stringsAsFactors = FALSE
)
ss <- rbind(strobe_rows, ss, apoe_rows)
add_sheet("SuppTable_1_SampleSizes", ss)

# Supp Table 2: Acquisition protocols
s2 <- data.frame(
  Cohort_Epoch = c("HABS-HD Epoch 1 (2017-2020)", "HABS-HD Epoch 2 (2020-July 2024)", "HABS-HD Epoch 3 (August 1, 2024-present)",
                   "ADNI Siemens", "ADNI GE", "ADNI Philips"),
  Platform_N = c("3 T Siemens Magnetom Skyra E11c (n = 1728 baseline)",
                 "3 T Siemens Magnetom Vida Protocol 1 (n = 2218 baseline)",
                 "3 T Siemens Magnetom Vida Protocol 2 (follow-up only)",
                 "3 T Siemens (n = 688; ADNIGO/2 3, ADNI3 630, ADNI4 55)",
                 "3 T GE (n = 317; ADNIGO/2 41, ADNI3 142, ADNI4 134)",
                 "3 T Philips (n = 172; ADNI3 123, ADNI4 49)"),
  TR_TE_ms = c("4000/92", "4000/92", "6200/101", "Phase-specific", "Phase-specific", "Phase-specific"),
  Voxel_mm = c("1.7 x 1.7 x 2.5", "1.7 x 1.7 x 2.5", "2.0 x 2.0 x 2.0", "Phase-specific", "Phase-specific", "Phase-specific"),
  Acceleration_MB = c("SMS 2 / 90 deg", "SMS 2 / 90 deg", "SMS 3 / 90 deg", "517 non-MB / 171 MB", "317 non-MB / 0 MB", "128 non-MB / 44 MB"),
  Directions_b_Pipeline = c("64 dirs; b=0 (2 avg), b=1000 (3 avg); 13:57 min",
                            "64 dirs; b=0 (12 avg), b=1000 (3 avg); 13:57 min",
                            "99 dirs; b=0 (12 avg), b=2000 (1 avg); 11:54 min",
                            "2010-2025; QSDR DSI Studio (version Chen, May 17, 2024)",
                            "2010-2025; QSDR DSI Studio (version Chen, May 17, 2024)",
                            "2017-2025; QSDR DSI Studio (version Chen, May 17, 2024)"),
  stringsAsFactors = FALSE
)
add_sheet("SuppTable_2_Protocols", s2)

# Supp Table 3A-D
add_sheet("SuppTable_3A_PrimaryM5", read.csv(file.path(f3, "Table2.csv"), check.names = FALSE))
add_sheet("SuppTable_3B_Sensitivity", read.csv(file.path(f3, "TableS1_Sensitivity.csv"), check.names = FALSE))
add_sheet("SuppTable_3C_APOE_M4M5", read.csv(file.path(r3, "V2_S3E_apoe_groupdiff.csv"), check.names = FALSE))
add_sheet("SuppTable_3D_4Quadrant", read.csv(file.path(rev, "check5_4quadrant_stratification.csv"), check.names = FALSE))
add_sheet("SuppTable_3D_Interactions", read.csv(file.path(rev, "check5_stage_amyloid_interactions.csv"), check.names = FALSE))

# Supp Table 4: Tensor components
add_sheet("SuppTable_4_TensorComp", read.csv(file.path(f3, "TableS2_Components.csv"), check.names = FALSE))

# Supp Table 5A-D
add_sheet("SuppTable_5A_VentCSFDiff", read.csv(file.path(r3, "V2_S3B_ventricle_group_diff.csv"), check.names = FALSE))
add_sheet("SuppTable_5A_ADNI_CSF", read.csv(file.path(rev, "check2_ventricular_vs_csf_contrast.csv"), check.names = FALSE))
add_sheet("SuppTable_5B_VentCoupl", read.csv(file.path(r3, "V2_S2_ventricular_coupling.csv"), check.names = FALSE))
add_sheet("SuppTable_5C_Atten", read.csv(file.path(f3, "Table3a.csv"), check.names = FALSE))
add_sheet("SuppTable_5D_MICE20Check", read.csv(file.path(rev, "check6b_mice20_vs_chain1.csv"), check.names = FALSE))

# Supp Table 6A-C
add_sheet("SuppTable_6A_Tracts29", read.csv(file.path(r3, "V2_R9_tract_differences_hemisphere29.csv"), check.names = FALSE))
add_sheet("SuppTable_6B_Tracts16", read.csv(file.path(f3, "TableS4_Tracts16.csv"), check.names = FALSE))
add_sheet("SuppTable_6C_Bootstrap", read.csv(file.path(f3, "Table3b.csv"), check.names = FALSE))

# Supp Table 7: Repeat DTI
add_sheet("SuppTable_7_RepeatDTI", read.csv(file.path(f3, "TableS3_LongitudinalDTI.csv"), check.names = FALSE))

# Supp Table 8A-F
add_sheet("SuppTable_8A_TOST", read.csv(file.path(r3, "V2_S3C_equivalence.csv"), check.names = FALSE))
add_sheet("SuppTable_8B_CoxPH", read.csv(file.path(r3, "V2_S2H_cox_ph_sensitivity.csv"), check.names = FALSE))
add_sheet("SuppTable_8B_CoxStage", read.csv(file.path(rev, "check6a_cox_baseline_stage_stratified.csv"), check.names = FALSE))
add_sheet("SuppTable_8C_CoxAPOE", read.csv(file.path(r3, "V2_S3F_apoe_cox.csv"), check.names = FALSE))
add_sheet("SuppTable_8D_AUC", read.csv(file.path(r3, "V2_S3A_auc.csv"), check.names = FALSE))
add_sheet("SuppTable_8E_RiskDiff", read.csv(file.path(r3, "V2_S3D_flag_risk_diff.csv"), check.names = FALSE))
add_sheet("SuppTable_8F_RaceNeutral", read.csv(file.path(rev, "check3_raceneutral_benchmark_10pct.csv"), check.names = FALSE))
add_sheet("SuppTable_8F_RN_Prognosis", read.csv(file.path(rev, "check3_raceneutral_prognosis_auc.csv"), check.names = FALSE))
add_sheet("SuppTable_8F_10FoldCV", read.csv(file.path(rev, "check4_10fold_cv_calibration.csv"), check.names = FALSE))
add_sheet("SuppTable_8F_CrossTransfer", read.csv(file.path(rev, "check4_cross_cohort_transfer.csv"), check.names = FALSE))

saveWorkbook(wb, out_xlsx, overwrite = TRUE)
cat("WROTE", out_xlsx, "(", length(names(wb)), "sheets )\n")
