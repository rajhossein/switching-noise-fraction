#!/bin/bash
# =====================================================================
# Tabula Muris Senis pipeline (droplet data, 10x 3' v2, p = 0.15): from the public atlas file to the fitted
# rates of the age-pooled (estimate_TMS_age/) and single-mouse (estimate_TMS_mouse/) groups.
# Before step 1, once: the Python packages of ../requirements.txt, and  julia ../install_julia_packages.jl
# Run from fitting/Tabula_Muris_Senis, one step at a time:   bash run_TMS_pipeline.sh <step>
# On a Grid Engine cluster (as for the paper) steps 1, 5 and 6 are queued with qsub: wait until 'qstat' is
# empty before the next step. Without qsub they run on this machine (step 5 needs about 64 GB of memory).
# Steps 2-4 read only the cell table of the file (backed mode): seconds to minutes.
# =====================================================================
set -e
if [ -f /etc/profile.d/modules.sh ]; then source /etc/profile.d/modules.sh; module load anaconda; fi   # Eddie
have_qsub() { command -v qsub >/dev/null 2>&1; }
H5=h5ad/tabula-muris-senis-droplet-official-raw-obj.h5ad

case "$1" in
1)  # download -> h5ad/ (check log/tms_download_*.log afterwards when queued)
    mkdir -p log
    if have_qsub; then qsub job_download_TMS.sh; else bash job_download_TMS.sh; fi
    ;;
2)  # inspect: obs columns, tissues/ages/sexes/mice, where the raw counts are
    python inspect_h5ad.py "$H5" | tee inspect_TMS.txt
    ;;
3)  # inventory, two groupings (nothing written except manifest.csv):
    #   a) tissue x cell type x mouse   (biological replicates within age)
    #   b) tissue x cell type x age     (mice of one age pooled)
    python tabula_extract.py --h5ad "$H5" --prefix TMS --dry-run --split-donor \
           --donor-col mouse.id --meta-cols age sex --outdir inventory_TMS_mouse | tee inventory_TMS_mouse.txt
    python tabula_extract.py --h5ad "$H5" --prefix TMS --dry-run --split-donor \
           --donor-col age --meta-cols sex mouse.id --outdir inventory_TMS_age | tee inventory_TMS_age.txt
    ;;
4)  # selection -> coverage_TMS.csv, selected_groups_TMS_{age,mouse}.csv, excluded_groups_TMS.csv
    python make_selected_groups_TMS.py --min-cells 1000 --min-ages 3 | tee selection_TMS.txt
    ;;
5)  # extract matrices -> prepared_TMS_age/, prepared_TMS_mouse/, groups_TMS_{age,mouse}.txt
    mkdir -p log
    if have_qsub; then qsub job_extract_TMS.sh; else bash job_extract_TMS.sh; fi
    ;;
6)  # fit both lists of groups -> estimate_TMS_age/, estimate_TMS_mouse/
    mkdir -p log
    for g in age mouse; do
      if have_qsub; then
        qsub -t 1-$(wc -l < groups_TMS_$g.txt) \
             -v LIST=groups_TMS_$g.txt,ROOT=prepared_TMS_$g,EST=estimate_TMS_$g job_fit_TMS.sh
      else
        TG_DATA_ROOT=prepared_TMS_$g TG_ESTIMATE_DIR=estimate_TMS_$g julia -t auto ../mle_telegraph_batch.jl
      fi
    done
    ;;
7)  # results: copy them into the repository, where run_all.sh makes the figures from them
    echo "copy selected_groups_TMS_age.csv, selected_groups_TMS_mouse.csv and the folders estimate_TMS_age/"
    echo "and estimate_TMS_mouse/ into Tabula_Muris_Senis/ of the repository"
    ;;
status)
    for g in age mouse; do
      echo "$g: to fit $(wc -l < groups_TMS_$g.txt 2>/dev/null || echo 0), fitted $(ls estimate_TMS_$g 2>/dev/null | wc -l)"
    done
    ls -lh h5ad 2>/dev/null || true; tail -n 5 log/tms_download_*.log 2>/dev/null || true
    if have_qsub; then qstat -u "$USER"; fi
    ;;
*)  echo "usage: bash run_TMS_pipeline.sh {1|2|3|4|5|6|7|status}"; exit 1 ;;
esac
