# Anatomical Confounding of Periventricular Diffusion Indices Across Ethnoracial Groups

Analysis, normative-calibration, and figure-generation code for:

> Zhang G, Wang L, Guo Y, Ding W; for the Alzheimer's Disease Neuroimaging Initiative and the HABS-HD Study Team.  
> **Anatomical confounding of periventricular diffusion indices across ethnoracial groups.**  
> Submitted to *Alzheimer's & Dementia*.

**This repository contains analysis code only.** No raw, derived, or individual participant-level HABS-HD or ADNI datasets are included.

## Repository Structure

```text
.
├── code/
│   ├── run_all.sh                           # End-to-end execution script
│   ├── 00_genetic_ancestry_sNMF.R           # HABS-HD GWAS QC, PCA, and LEA::snmf (K = 3)
│   ├── 01_build_analytic_dataset.R          # Harmonized dataset (N = 5124), ComBat, FCS-PMM MICE (m = 20)
│   ├── 02_primary_and_sensitivity_models.R  # Primary M2s/M2, sequential M1-M5, overlap weighting, slope invariance
│   ├── 03_mechanism_and_calibration.R       # Tensor decomposition, ventricular/CSF coupling, repeat DTI, CU calibration
│   ├── 04_prognosis_meta_analysis.R         # Two-cohort longitudinal & plasma biomarker meta-analyses
│   ├── 05_cox_cnmci_and_ph_diagnostics.R    # Baseline CU+MCI Cox progression & Schoenfeld PH diagnostics
│   ├── 06_jhu_tracts_29regions_16tracts.R   # 29-region / 16-tract JHU-ICBM white-matter models
│   ├── 07_genetic_ancestry_models.R         # Within-group & adjusted genetic ancestry models
│   ├── 08_adni_dk_regional_pet.R            # 68-parcel Desikan-Killiany ADNI amyloid & tau PET models
│   ├── 09_habs_lobar_pet_associations.R     # HABS-HD lobar amyloid & tau PET associations
│   ├── 10_apoe_sensitivity_models.R         # APOE e4 cross-sectional & Cox sensitivity models
│   ├── 11_render_3d_tracts.py               # 3D JHU-ICBM white-matter mesh rendering (PyVista)
│   ├── 12_compile_summary_tables.R          # Core summary tables with sample-size & FDR checks
│   ├── 13_auc_ventricle_tost_riskdiff.R     # AUC, FreeSurfer 7 ventricles, TOST equivalence, risk differences
│   ├── 14_validation_and_cv_calibration.R   # 4-quadrant Aβ x diagnosis, label-free benchmarks, 10-fold CV, transfer, stage-stratified Cox, m = 20 check
│   ├── 15_render_3d_panels.py               # 3D glass-brain panels for Figure 4A & Supplementary Fig. 1A
│   ├── 16_make_figures.R                    # Main Figures 1-6 & Supplementary Figures 1-3
│   ├── 17_build_supplementary_tables.R      # Multi-sheet Supplementary Tables workbook
│   ├── 18_export_tiffs.py                   # 300-DPI RGB LZW TIFF export
│   └── plot_wm_atlas_3d_pdf.py              # Glass-brain 3D tract rendering helper imported by step 11
├── environment/
│   ├── R_packages.txt                       # R 4.6.1 package versions
│   └── requirements.txt                     # Python >= 3.11 dependencies
├── CITATION.cff
└── LICENSE
```

## Upstream Diffusion Reconstruction

Periventricular diffusion indices (`DTI-ALPS`, `G-ALPS`, and `PVeD`) were reconstructed identically across HABS-HD and ADNI using:
- **DSI Studio** (version Chen, May 17, 2024; QSDR, `dti_no_high_b = 1`, 2 mm isotropic ICBM152) with bilateral 3 × 3 × 3 mm cubic ROIs in projection (`-27, -16, 29` / `26, -16, 29` mm) and association (`-38, -16, 29` / `38, -16, 29` mm) fibers.
- **EstPVeD** (<https://github.com/ChangleChen/EstPVeD>; MATLAB/SPM12). `QA_index` was used solely for upstream quality screening and excluded from all regression models.
- Independent whole-brain **JHU-ICBM-DTI-81** tract metrics (FA, MD, RD, AD) were obtained from the official HABS-HD Release 8 FSL-preprocessed DTI ROI release.

## Data Access

Individual-level data cannot be redistributed under study data-use agreements. Qualified researchers may apply directly through the official portals:
- **HABS-HD**: <https://apps.unthsc.edu/itr/> and <https://ida.loni.usc.edu/> (Releases 1–3 GWAS genotypes via NIAGADS accession `sa000061`: <https://dss.niagads.org/studies/sa000061/>).
- **ADNI**: <https://adni.loni.usc.edu/> (`ADNIMERGE2` v0.1.4).

## Usage

1. Obtain authorized HABS-HD and ADNI data and organize them under a local restricted directory (`PROJECT_DIR`, excluded from git):
   ```text
   $PROJECT_DIR/
     HABS_HD_studydata/   # HABS-HD clinical, biomarker, PET, WBV, and Release 8 DTI ROI tables
     HABS_HD/             # HABS-HD periventricular DTI indices
     HABS-HDGWAS/         # HABS-HD Releases 1-3 PLINK files (.bed/.bim/.fam; optional for step 00)
     ADNI/                # ADNI periventricular DTI indices and ADNIMERGE2 tables
     analysis/            # Prebuilt cohort intermediates and MNI152/JHU atlas files
   ```
2. Install R (4.6.1) packages listed in `environment/R_packages.txt` and (for optional 3D rendering / TIFF export) Python packages in `environment/requirements.txt`.
3. Run the pipeline (all stochastic steps fix random seed `2026`):
   ```bash
   export PROJECT_DIR=/path/to/restricted_data_root
   bash code/run_all.sh                    # Core statistical, calibration, & validation tables
   RUN_FIGURES=1 bash code/run_all.sh      # Include 3D glass-brain renders, Figures 1-6, Supp Figs 1-3, & TIFFs
   ```

## License

Source code is released under the MIT License (see `LICENSE`).
