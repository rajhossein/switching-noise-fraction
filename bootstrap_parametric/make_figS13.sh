#!/usr/bin/env bash
# S13 Fig: bootstrap standard errors of f2 for three Tabula Sapiens groups (G19, G20 and G39 of S1 Table), from the
# replicates stored in pboot/ (50 per group, made on the Eddie cluster with run_pboot_eddie.sh).
# Needs Tabula_Sapiens/analysis_TS/TS_pair_comparisons.csv (made by main_figure_TS.py).
# Usage, from the repository root:  bash bootstrap_parametric/make_figS13.sh
#
# To remake the replicates themselves, put Tabula_Sapiens_metadata.csv into Tabula_Sapiens/ (see README) and, on a
# Grid Engine cluster, follow the header of run_pboot_eddie.sh (one array task per replicate). Without a cluster,
# in this folder (G39 has 8,530 cells and is by far the slowest):
#     gcc -O3 -fopenmp -o pbfit pbfit.c -lm
#     python run_pboot.py 50 --groups TS__Blood__cd4_positive_alpha_beta_t_cell__TSP1 \
#         TS__Blood__cd4_positive_alpha_beta_t_cell__TSP2 TS__Lung__macrophage__TSP1
# Replicates already in pboot/ are skipped; empty it first to redo them all.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
$PY summarise_bootstrap.py --boot "pboot/*.csv" \
    --estimates ../Tabula_Sapiens/estimate_TS --pairs ../Tabula_Sapiens/analysis_TS/TS_pair_comparisons.csv \
    --p 0.2 --label "parametric bootstrap, 50 replicates per group" --out summary \
    --names "TS__Blood__cd4_positive_alpha_beta_t_cell__TSP1=G19: CD4+, αβ T cells, blood, TSP1" \
            "TS__Blood__cd4_positive_alpha_beta_t_cell__TSP2=G20: CD4+, αβ T cells, blood, TSP2" \
            "TS__Lung__macrophage__TSP1=G39: macrophages, lung, TSP1"
# -> summary/fig_bootstrap_f2.pdf and summary/boot_numbers.txt (the numbers quoted in the text)
