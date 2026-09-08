#!/usr/bin/env bash
# tools/reorganize.sh -- one-off restructuring of SPHARM_bispectrum_analysis.
#
# Auditable and reversible: every action is a move or a copy, nothing is deleted.
# `tools/reorganize_undo.sh` puts every moved file back where it came from.
#
# Run from the project root:   bash tools/reorganize.sh
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="$PWD"
SIB="/h/SPHARM_analysis"          # sibling project, read-only source of two data files

say() { printf '%s\n' "$*"; }
mv_if()  { [ -e "$1" ] && { mkdir -p "$(dirname "$2")"; mv "$1" "$2"; say "  mv   $1 -> $2"; } || say "  skip $1 (absent)"; }
cp_if()  { [ -e "$1" ] && { mkdir -p "$(dirname "$2")"; cp -p "$1" "$2"; say "  cp   $1 -> $2"; } || say "  skip $1 (absent)"; }

say "== 1. directory skeleton =="
mkdir -p data/raw data/derived \
         R/utils R/debitage_params R/bispectrum R/diagnostics R/verify \
         figures results archive tools
say "  created"

say ""
say "== 2. raw data -> data/raw =="
mv_if Scar_orientation_data.xlsx data/raw/Scar_orientation_data.xlsx
mv_if SPHARM_direction.csv       data/raw/SPHARM_direction.csv
mv_if SPHARM_morphology.csv      data/raw/SPHARM_morphology.csv
# not previously present in this project; copied in (never moved) from the sibling
cp_if "$SIB/analysis/data/derived_data/directions_aligned_svd.csv" data/raw/directions_aligned_svd.csv

say ""
say "== 3. bispectrum module -> R/bispectrum =="
mv_if spharm_bispectrum_analysis.R R/bispectrum/01_bispectrum_features.R
mv_if bispectrum_plus_startpoint.R R/bispectrum/02_bispectrum_tests.R

say ""
say "== 4. existing bispectrum outputs -> results/ + figures/ =="
mkdir -p results/bispectrum figures/bispectrum results/combined figures/combined
for f in bispectrum_output/*; do
  [ -e "$f" ] || continue
  case "$f" in
    *.png|*.pdf) mv_if "$f" "figures/bispectrum/$(basename "$f")" ;;
    *)           mv_if "$f" "results/bispectrum/$(basename "$f")" ;;
  esac
done
for f in combined_output/*; do
  [ -e "$f" ] || continue
  case "$f" in
    *.png|*.pdf) mv_if "$f" "figures/combined/$(basename "$f")" ;;
    *)           mv_if "$f" "results/combined/$(basename "$f")" ;;
  esac
done
rmdir bispectrum_output combined_output 2>/dev/null || true

say ""
say "== 5. DROP scripts + their outputs -> archive/ (original layout, nothing deleted) =="
for f in r_ax_test.R r_ax_noise_diagnostic.py r_ax_split.py \
         deff_fdom_test.py fdom_test.py ax_test.R \
         p_block_test.py p_block_followup.py scar_level_map.py; do
  mv_if "$f" "archive/$f"
done
for d in r_ax_output deff_fdom fdom_test ax_test p_block_output scar_level; do
  [ -d "$d" ] && { mkdir -p archive; mv "$d" "archive/$d"; say "  mv   $d/ -> archive/$d/"; } || say "  skip $d/ (absent)"
done

say ""
say "== 6. the 2026-09-05 ruling on the nine scripts left UNKNOWN by the inventory =="
say "   keep: pgird_viz.py, plane_viz.py -> diagnostics/;  the other seven -> archive/"
mkdir -p diagnostics
for f in pgird_viz.py plane_viz.py; do
  mv_if "$f" "diagnostics/$f"
done
for d in pgird_viz plane_viz; do
  [ -d "$d" ] && { mv "$d" "diagnostics/$d"; say "  mv   $d/ -> diagnostics/$d/"; } || say "  skip $d/ (absent)"
done
for f in spharm_analysis.R psi_pd_test.py psi_pd_focused.py alpha_theta_map.py \
         alpha_validity.py param_matrix.py axis_choice_sdg.py; do
  mv_if "$f" "archive/$f"
done
for d in psi_output psi_focused alpha_theta_map alpha_validity param_matrix axis_output; do
  [ -d "$d" ] && { mv "$d" "archive/$d"; say "  mv   $d/ -> archive/$d/"; } || say "  skip $d/ (absent)"
done

say ""
say "== done."
