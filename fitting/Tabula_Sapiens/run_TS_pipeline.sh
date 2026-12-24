#!/bin/bash
# =====================================================================
# Tabula Sapiens pipeline: from the public atlas files to the fitted rates (estimate_TS/).
# Before step 1, once: the Python packages of ../requirements.txt, and  julia ../install_julia_packages.jl
# Run from fitting/Tabula_Sapiens, one step at a time:   bash run_TS_pipeline.sh <step>
# On a Grid Engine cluster (as for the paper) steps 3-5 are queued with qsub: wait until 'qstat' is
# empty before the next step. Without qsub they run on this machine (step 4 needs about 64 GB of memory).
# =====================================================================
set -e
if [ -f /etc/profile.d/modules.sh ]; then source /etc/profile.d/modules.sh; module load anaconda; fi   # Eddie
have_qsub() { command -v qsub >/dev/null 2>&1; }

case "$1" in
1)  # inventory of all (tissue, cell type, donor) groups -> inventory_donor/manifest.csv
    # needs only the 67 MB cell metadata table, not the counts
    [ -f Tabula_Sapiens_metadata.csv ] || wget -O Tabula_Sapiens_metadata.csv https://ndownloader.figshare.com/files/40066912
    python tabula_extract.py --h5ad Tabula_Sapiens_metadata.csv --dry-run --split-donor --outdir inventory_donor
    ;;
2)  # selection -> selected_groups.csv, excluded_groups.csv, TS_donors.csv
    python make_selected_groups.py --manifest inventory_donor/manifest.csv --min-cells 1000
    ;;
3)  # download the 22 organ files (about 17 GB zipped) -> h5ad/
    mkdir -p log
    if have_qsub; then qsub job_download.sh; else bash download_TS.sh; fi
    ;;
4)  # extract one count matrix per selected group -> prepared_TS/, groups.txt
    echo "organ files: $(ls h5ad/*.h5ad | wc -l) (22 expected)"
    mkdir -p log
    if have_qsub; then qsub job_extract.sh; else bash job_extract.sh; fi
    ;;
5)  # fit every gene of every group -> estimate_TS/ (one array task per group, or all groups here)
    mkdir -p log
    if have_qsub; then qsub -t 1-$(wc -l < groups.txt) job_fit.sh
    else TG_DATA_ROOT=prepared_TS TG_ESTIMATE_DIR=estimate_TS julia -t auto ../mle_telegraph_batch.jl; fi
    ;;
6)  # results: copy them into the repository, where run_all.sh makes the figures from them
    echo "copy selected_groups.csv and the folder estimate_TS/ into Tabula_Sapiens/ of the repository"
    ;;
status)
    echo "groups to fit : $(wc -l < groups.txt 2>/dev/null || echo 0)"
    echo "groups fitted : $(ls estimate_TS 2>/dev/null | wc -l)"
    if have_qsub; then qstat -u "$USER"; fi
    ;;
*)  echo "usage: bash run_TS_pipeline.sh {1|2|3|4|5|6|status}"; exit 1 ;;
esac
