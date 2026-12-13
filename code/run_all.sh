#!/usr/bin/env bash
# End-to-end reproduction pipeline for:
#   Anatomical confounding of periventricular diffusion indices across ethnoracial groups
#
# Usage:
#   export PROJECT_DIR=/path/to/restricted_data_root
#   bash code/run_all.sh
#
# Optional flags:
#   RUN_ANCESTRY=1   Re-estimate HABS-HD sNMF K = 3 genetic ancestry from GWAS .bed (hours)
#   RUN_FIGURES=1    Also run 3D tract rendering, Main Figures 1-6, Supp Figures 1-3, and TIFF export
set -euo pipefail
: "${PROJECT_DIR:?Set PROJECT_DIR to your local restricted data directory (see README.md)}"

HERE=$(cd "$(dirname "$0")" && pwd)
RSCRIPT=${RSCRIPT:-Rscript}
PY=${PY:-python3}
LOG="${PROJECT_DIR}/run_logs"
mkdir -p "$LOG"

run() {
  echo "[$(date +%T)] $1"
  "${@:2}" > "$LOG/$1.log" 2>&1 || { echo "FAILED: $1 (see $LOG/$1.log)"; exit 1; }
}

[ "${RUN_ANCESTRY:-0}" = 1 ] && run 00_genetic_ancestry_sNMF "$RSCRIPT" "$HERE/00_genetic_ancestry_sNMF.R"

for step in   01_build_analytic_dataset   02_primary_and_sensitivity_models   03_mechanism_and_calibration   04_prognosis_meta_analysis   05_cox_cnmci_and_ph_diagnostics   06_jhu_tracts_29regions_16tracts   07_genetic_ancestry_models   08_adni_dk_regional_pet   09_habs_lobar_pet_associations   10_apoe_sensitivity_models; do
  run "$step" "$RSCRIPT" "$HERE/$step.R"
done

run 12_compile_summary_tables         "$RSCRIPT" "$HERE/12_compile_summary_tables.R"
run 13_auc_ventricle_tost_riskdiff    "$RSCRIPT" "$HERE/13_auc_ventricle_tost_riskdiff.R"
run 14_validation_and_cv_calibration  "$RSCRIPT" "$HERE/14_validation_and_cv_calibration.R"
run 17_build_supplementary_tables     "$RSCRIPT" "$HERE/17_build_supplementary_tables.R"

if [ "${RUN_FIGURES:-0}" = 1 ]; then
  run 11_render_3d_tracts  "$PY"      "$HERE/11_render_3d_tracts.py"
  run 15_render_3d_panels  "$PY"      "$HERE/15_render_3d_panels.py"
  run 16_make_figures      "$RSCRIPT" "$HERE/16_make_figures.R"
  run 18_export_tiffs      "$PY"      "$HERE/18_export_tiffs.py"
fi

echo "Pipeline completed. Outputs written under $PROJECT_DIR/analysis/."
