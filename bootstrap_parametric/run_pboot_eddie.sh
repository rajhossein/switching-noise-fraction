#!/bin/bash
# Parametric bootstrap of f2 on Eddie (Grid Engine): G19 and G20 (blood CD4+ alpha-beta T cells of TSP1 and TSP2)
# and the lung macrophages of TSP1, 50 replicates each, one array task per replicate (150 tasks).
#
# Copy the repository to the cluster's scratch space and put Tabula_Sapiens_metadata.csv into its Tabula_Sapiens/
# folder (the file that step 1 of fitting/Tabula_Sapiens/run_TS_pipeline.sh downloads). Then, from this folder:
#   cd /exports/eddie/scratch/$USER/switching-noise-fraction/bootstrap_parametric
#   bash run_pboot_eddie.sh 1    # check the inputs, compile pbfit, write boot_tasks.txt
#   bash run_pboot_eddie.sh 2    # submit the array job (job_pboot.sh)
#   bash run_pboot_eddie.sh 3    # progress: replicates finished per group
# Finished replicates are kept in pboot/ and skipped, so step 2 can be run again to redo tasks that failed.
# pboot/ already holds the replicates of the paper (all 150, made with this script), so as it stands nothing is run.
# To make them again, first rename the folder (mv pboot pboot_stored): the seeds are fixed, so the new files should
# match the stored ones, with f2 differing by at most about 1e-3 where the compiler differs.
set -euo pipefail

GROUP_LIST="TS__Blood__cd4_positive_alpha_beta_t_cell__TSP1
TS__Blood__cd4_positive_alpha_beta_t_cell__TSP2
TS__Lung__macrophage__TSP1"
B=50

case "${1:-}" in
1)  # inputs, fitter and task list
    test -f ../Tabula_Sapiens/Tabula_Sapiens_metadata.csv \
        || { echo "missing ../Tabula_Sapiens/Tabula_Sapiens_metadata.csv"; exit 1; }
    for g in $GROUP_LIST; do
        test -f "../Tabula_Sapiens/estimate_TS/mle_sizefactor_estimates_${g}.csv" || { echo "missing fits of $g"; exit 1; }
    done
    gcc -O3 -fopenmp -o pbfit pbfit.c -lm         # if gcc is not found: module load gcc, then run this step again
    for g in $GROUP_LIST; do for b in $(seq 1 $B); do echo "$g $b"; done; done > boot_tasks.txt
    echo "boot_tasks.txt: $(wc -l < boot_tasks.txt) tasks; already in pboot/ (these tasks will be skipped):"
    for g in $GROUP_LIST; do echo "  $g: $(ls pboot/"${g}"__b*.csv 2>/dev/null | wc -l) of $B"; done
    ;;
2)  # one array task per line of boot_tasks.txt
    qsub -t 1-"$(wc -l < boot_tasks.txt)" job_pboot.sh
    ;;
3)  # progress
    for g in $GROUP_LIST; do
        echo "$g: $(ls pboot/"${g}"__b*.csv 2>/dev/null | wc -l) of $B replicates"
    done
    ;;
*)  echo "usage: bash run_pboot_eddie.sh 1|2|3"; exit 1 ;;
esac
