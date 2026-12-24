#!/usr/bin/env bash
# run_all.sh -- makes every figure, table and data file of the paper from the data in this repository, and
# prints the numbers quoted in the text. Run it from anywhere:
#
#     bash run_all.sh          about half an hour on a laptop; everything printed is also saved in run_all.log
#     bash run_all.sh clean    deletes everything this script made
#
# Each section says which items of the paper it makes. At the end, all figures and tables are copied into
# output/ under their names in the manuscript (figure1.pdf ... FigS13.pdf, S1_Table.csv ... S6_Table.csv,
# S1_Data.csv.gz); figures/ holds the published versions for comparison. Set PYTHON to use another
# interpreter.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}

# everything this script makes (removed by 'bash run_all.sh clean')
OUTPUTS="output run_all.log
  Tabula_Sapiens/analysis_TS Tabula_Sapiens/analysis_TS_tertiles
  Tabula_Muris_Senis/analysis_TMS Tabula_Microcebus/analysis_TMC
  cross_species p_sensitivity bootstrap_parametric/summary
  go_expression_control/out go_expression_control/term_comparison.csv go_expression_control/selected_terms_by_mode.csv
  go_expression_control/fig_GO_expression_control.pdf go_expression_control/fig_GO_expression_control.png
  fig1_simulation/figure1.pdf fig1_simulation/figure1.png
  theory/figure2.pdf theory/figure2.png theory/FigS1.pdf theory/FigS1.png theory/FigS2.pdf theory/FigS2.png
  synthetic_validation/figures alpha_beta_distribution.pdf s1_data/S1_Data.csv.gz"

if [ "${1:-}" = "clean" ]; then
    rm -rf $OUTPUTS
    find . -name __pycache__ -type d -prune -exec rm -rf {} +
    echo "removed everything made by run_all.sh"
    exit 0
fi

$PY -c "import numpy, scipy, pandas, matplotlib, statsmodels, mpmath" 2>/dev/null || {
    echo "missing Python packages: run  pip install -r requirements.txt"; exit 1; }

exec > >(tee run_all.log) 2>&1
T0=$SECONDS
section() { echo; echo "=================== $1   [$((SECONDS - T0)) s]"; }

section "Fig 3, S7 Fig, S1-S2 Tables: Tabula Sapiens"
(cd Tabula_Sapiens && $PY main_figure_TS.py && $PY sex_age_TS.py && $PY si_figure_tex_TS.py)

section "Fig 4, S8 Fig, S3-S4 Tables: Tabula Muris Senis"
(cd Tabula_Muris_Senis && $PY main_figure_TMS.py && $PY si_figure_TMS.py)

section "Fig 5, S9 Fig, S5-S6 Tables: Tabula Microcebus"
(cd Tabula_Microcebus && $PY main_figure_TMC.py && $PY si_figure_TMC.py)

section "Fig 6: the three atlases compared"
$PY cross_species.py

section "Fig 7, S10 Fig: GO enrichment of the f2 tertiles"
$PY go_tertile_enrichment.py --atlas TS

section "S11 Fig: dependence on the capture efficiency"
$PY p_sensitivity.py

section "S12 Fig: GO enrichment at matched expression"
bash go_expression_control/make_figS12.sh

section "S13 Fig: bootstrap uncertainty of f2"
bash bootstrap_parametric/make_figS13.sh

section "S1 Data"
(cd s1_data && $PY make_S1_data.py)

section "Fig 1, from the stored simulations (fig1_simulation/fig1_reference.npz)"
(cd fig1_simulation && $PY fig1_plot.py fig1_reference.npz)

section "Fig 2, S1 and S2 Figs"
(cd theory && $PY fig2_phase_diagram.py && $PY unimodality.py)

section "S4-S6 Figs, from the stored fits to synthetic data (synthetic_validation/estimate/)"
(cd synthetic_validation && $PY plot_recovery_thinned.py)

section "S3 Fig"
if [ -f 41586_2018_836_MOESM3_ESM.xlsx ]; then
    $PY alpha_beta_range.py 41586_2018_836_MOESM3_ESM.xlsx
else
    echo "skipped: needs 41586_2018_836_MOESM3_ESM.xlsx, a supplementary table of Larsson et al., Nature 2019 (see README)"
fi

section "Numbers quoted in the text"
$PY numbers_in_text/fit_param_stat.py
$PY numbers_in_text/ts_number.py
$PY numbers_in_text/tms_number.py
(cd Tabula_Sapiens && $PY check.py)
$PY numbers_in_text/kummer_check.py      # 600 points, up to 10 minutes; Methods used 3600 (python numbers_in_text/kummer_check.py 3600)

section "Collecting the figures and tables in output/"
mkdir -p output
copy() { if [ -f "$1" ]; then cp "$1" "output/$2"; else echo "not made: $2"; fi; }
copy fig1_simulation/figure1.pdf                                    figure1.pdf
copy theory/figure2.pdf                                             figure2.pdf
copy Tabula_Sapiens/analysis_TS/fig_TS_overview.pdf                 figure3.pdf
copy Tabula_Muris_Senis/analysis_TMS/fig_TMS_overview.pdf           figure4.pdf
copy Tabula_Microcebus/analysis_TMC/fig_TMC_overview.pdf            figure5.pdf
copy cross_species/fig_cross_overview.pdf                           figure6.pdf
copy Tabula_Sapiens/analysis_TS/GO_tertiles/fig_TS_GO_main.pdf      figure7.pdf
copy theory/FigS1.pdf                                               FigS1.pdf
copy theory/FigS2.pdf                                               FigS2.pdf
copy alpha_beta_distribution.pdf                                    FigS3.pdf
copy synthetic_validation/figures/recovery_bursty.png              FigS4.png
copy synthetic_validation/figures/recovery_fast_switching.png      FigS5.png
copy synthetic_validation/figures/recovery_intermediate_switching.pdf FigS6.pdf
copy Tabula_Sapiens/analysis_TS/SI_fig_TS.pdf                       FigS7.pdf
copy Tabula_Muris_Senis/analysis_TMS/SI_fig_TMS.pdf                 FigS8.pdf
copy Tabula_Microcebus/analysis_TMC/SI_fig_TMC.pdf                  FigS9.pdf
copy Tabula_Sapiens/analysis_TS/GO_tertiles/fig_TS_GO_heatmap_supp.pdf FigS10.pdf
copy p_sensitivity/fig_p_sensitivity.pdf                            FigS11.pdf
copy go_expression_control/fig_GO_expression_control.pdf            FigS12.pdf
copy bootstrap_parametric/summary/fig_bootstrap_f2.pdf              FigS13.pdf
for ext in csv tex; do
    copy Tabula_Sapiens/analysis_TS/S_table_TS_groups.$ext          S1_Table.$ext
    copy Tabula_Sapiens/analysis_TS/S_table_TS_pairs.$ext           S2_Table.$ext
    copy Tabula_Muris_Senis/analysis_TMS/S_table_TMS_groups.$ext    S3_Table.$ext
    copy Tabula_Muris_Senis/analysis_TMS/S_table_TMS_pairs.$ext     S4_Table.$ext
    copy Tabula_Microcebus/analysis_TMC/S_table_TMC_groups.$ext     S5_Table.$ext
    copy Tabula_Microcebus/analysis_TMC/S_table_TMC_pairs.$ext      S6_Table.$ext
done
copy s1_data/S1_Data.csv.gz                                         S1_Data.csv.gz
section "Done: output/ holds $(ls output | wc -l) files; the numbers printed above are in run_all.log"
