#!/usr/bin/env bash
set -euo pipefail

scripts=(
  scripts/00_download.R
  scripts/00_sanity.R
  scripts/01_prepare.R
  scripts/02_perturbome.R
  scripts/03_metrics.R
  scripts/04_topology.R
  scripts/05_comp_null.R
  scripts/06_sensitivity.R
  scripts/07_1_sources_to_del.R
  scripts/07_2_del_source.R
  scripts/07_3_del_source_res.R
  scripts/08_figures.R
  scripts/09_summary.R
  scripts/10_1_rho_grid.R
  scripts/10_2_rho_breakpoint.R
  scripts/10_3_supplementary_3.R
)

for script in "${scripts[@]}"; do
  printf '\n===== %s =====\n' "$script"
  Rscript "$script"
done
