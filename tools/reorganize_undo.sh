#!/usr/bin/env bash
# tools/reorganize_undo.sh -- reverse tools/reorganize.sh.
# Puts every moved file back at the project root and restores the old output
# folder names. data/raw/directions_aligned_svd.csv was a COPY, so it is left
# in place (delete it by hand if you want it gone).
set -euo pipefail
cd "$(dirname "$0")/.."

say() { printf '%s\n' "$*"; }
mv_if() { [ -e "$1" ] && { mkdir -p "$(dirname "$2")"; mv "$1" "$2"; say "  mv   $1 -> $2"; } || say "  skip $1 (absent)"; }

for f in pgird_viz.py plane_viz.py; do
  mv_if "diagnostics/$f" "$f"
done
for d in pgird_viz plane_viz; do
  [ -d "diagnostics/$d" ] && { mv "diagnostics/$d" "$d"; say "  mv   diagnostics/$d/ -> $d/"; } || say "  skip diagnostics/$d/ (absent)"
done
for f in spharm_analysis.R psi_pd_test.py psi_pd_focused.py alpha_theta_map.py \
         alpha_validity.py param_matrix.py axis_choice_sdg.py; do
  mv_if "archive/$f" "$f"
done
for d in psi_output psi_focused alpha_theta_map alpha_validity param_matrix axis_output; do
  [ -d "archive/$d" ] && { mv "archive/$d" "$d"; say "  mv   archive/$d/ -> $d/"; } || say "  skip archive/$d/ (absent)"
done

mv_if data/raw/Scar_orientation_data.xlsx Scar_orientation_data.xlsx
mv_if data/raw/SPHARM_direction.csv       SPHARM_direction.csv
mv_if data/raw/SPHARM_morphology.csv      SPHARM_morphology.csv

mv_if R/bispectrum/01_bispectrum_features.R spharm_bispectrum_analysis.R
mv_if R/bispectrum/02_bispectrum_tests.R    bispectrum_plus_startpoint.R

for f in results/bispectrum/* figures/bispectrum/*; do
  [ -e "$f" ] && mv_if "$f" "bispectrum_output/$(basename "$f")"
done
for f in results/combined/* figures/combined/*; do
  [ -e "$f" ] && mv_if "$f" "combined_output/$(basename "$f")"
done

for f in r_ax_test.R r_ax_noise_diagnostic.py r_ax_split.py \
         deff_fdom_test.py fdom_test.py ax_test.R \
         p_block_test.py p_block_followup.py scar_level_map.py; do
  mv_if "archive/$f" "$f"
done
for d in r_ax_output deff_fdom fdom_test ax_test p_block_output scar_level; do
  [ -d "archive/$d" ] && { mv "archive/$d" "$d"; say "  mv   archive/$d/ -> $d/"; } || say "  skip archive/$d/ (absent)"
done
say "undo complete (files written by the new R scripts are NOT removed)"
