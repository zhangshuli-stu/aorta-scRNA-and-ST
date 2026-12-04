#!/usr/bin/env bash
# Re-render every figure PDF with the showtext-based save_fig (PNG files are left untouched).
set -euo pipefail
R=/home/data/t080553/aorta/spatial_aorta
V=$R/standardized_reanalysis/paper_cluster_audit_v2
cd "$R"
export SAVE_FIG_PDF_ONLY=1
run() { local only=$1; shift; echo "### $* | only=$only"; SAVE_FIG_ONLY="$only" Rscript "$@"; }

run '^(Fig2_|Fig3_|Fig4_Visium_sections_and_depth$|FigS2_|FigS3_|FigS4_)' $V/scripts/make_figures.R $R $V
run '^Fig4a_' $V/scripts/fig4_section_panels.R $R $V
run '^Fig5' $V/scripts/fig5_visium_cell_types.R $R $V
run '^(Fig1_MERSCOPE$|Fig1a_|Fig1b_|Fig1d_|FigS1_MERSCOPE_all_sections_r5_transitional$)' $V/scripts/fig1_lineages_r5.R $R $V transitional
run '' $V/scripts/fig1c_vertical.R $R $V
run '' $V/scripts/fig1c_horizontal.R $R $V
# FigS1_MERSCOPE_all_sections is a copy of the r5 transitional figure (identical PNG)
cp $V/figures/FigS1_MERSCOPE_all_sections_r5_transitional.pdf $V/figures/FigS1_MERSCOPE_all_sections.pdf
echo "### ALL DONE"
