#!/usr/bin/env bash
# S12 Fig: GO enrichment of the f2 tertiles, with the tertiles formed among genes of similar mean expression.
# Needs the outputs of main_figure_TS.py and of go_tertile_enrichment.py --atlas TS (run_all.sh makes them first).
# Usage, from the repository root:  bash go_expression_control/make_figS12.sh
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
$PY go_expr_control.py --go-script ../go_tertile_enrichment.py --go-data ../GO_data \
    --gene-file ../Tabula_Sapiens/analysis_TS/TS_gene_f2.csv.gz --out out
$PY compare_terms.py ../go_tertile_enrichment.py
$PY select_terms.py ../go_tertile_enrichment.py ../Tabula_Sapiens/analysis_TS/GO_tertiles/TS_GO_term_genes.csv.gz
$PY fig_go_expr.py                     # -> fig_GO_expression_control.pdf
