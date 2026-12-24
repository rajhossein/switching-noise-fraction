#!/bin/bash
# =====================================================================
# Tabula Microcebus v1.0 pipeline (mouse lemur; 10x 3' v2 -> p = 0.15; Smart-seq2 cells not used): from the
# public atlas file to the fitted rates (estimate_TMC/).
# Individuals: L1 male 9 y, L2 female 10 y, L3 female 11 y, L4 male 11 y (from obs age/sex)
# Before step 1, once: the Python packages of ../requirements.txt, and  julia ../install_julia_packages.jl
# Run from fitting/Tabula_Microcebus, one step at a time:   bash run_TMC_pipeline.sh <step>
# On a Grid Engine cluster (as for the paper) steps 1, 5 and 6 are queued with qsub: wait until 'qstat' is
# empty before the next step. Without qsub they run on this machine (step 5 needs about 64 GB of memory).
# =====================================================================
set -e
if [ -f /etc/profile.d/modules.sh ]; then source /etc/profile.d/modules.sh; module load anaconda; fi   # Eddie
have_qsub() { command -v qsub >/dev/null 2>&1; }
H5=h5ad/LCA_complete_wRaw_toPublish.h5ad

case "$1" in
1)  # download 9 GB (md5-checked) -> h5ad/ (check log/tmc_download_*.log afterwards when queued)
    mkdir -p log
    if have_qsub; then qsub job_download_TMC.sh; else bash job_download_TMC.sh; fi
    ;;
2)  # inspect: obs columns, individuals, tissues, method, 10x chemistry, where raw counts are
    python inspect_h5ad.py "$H5" | tee inspect_TMC.txt
    ;;
3)  # inventory: 10x cells only, tissue x cell_ontology_class_v1 x individual (L1-L4); manifest only.
    #   all four lemurs are 10x 3' v2 (barcodes all on the 737K-august-2016 list) -> p = 0.15
    #   cell QC: drop consortium-flagged low-quality cells and mix/hybrid labels. The selection (step 4)
    #   uses this inventory, without the filter for barcodes flagged as possibly contaminated.
    python tabula_extract.py --h5ad "$H5" --prefix TMC --dry-run --split-donor \
           --donor-col individual --celltype-col cell_ontology_class_v1 --meta-cols age sex \
           --exclude low_quality=low_quality mix_hybrid=mix,hybrid \
           --outdir inventory_TMC_nocontamfilter 2>&1 | tee inventory_TMC_nocontamfilter.txt
    # the same with the contamination filter, only to see how many groups it would cost
    python tabula_extract.py --h5ad "$H5" --prefix TMC --dry-run --split-donor \
           --donor-col individual --celltype-col cell_ontology_class_v1 --meta-cols age sex \
           --exclude low_quality=low_quality mix_hybrid=mix,hybrid possibly_contaminated_barcode_10x=True \
           --outdir inventory_TMC 2>&1 | tee inventory_TMC.txt
    ;;
4)  # selection -> selected_groups_TMC.csv, excluded_groups_TMC.csv, TMC_individuals.csv
    python make_selected_groups_TMC.py --manifest inventory_TMC_nocontamfilter/manifest.csv \
           --min-cells 1000 | tee selection_TMC.txt
    ;;
5)  # extract -> prepared_TMC/, groups_TMC.txt
    mkdir -p log
    if have_qsub; then qsub job_extract_TMC.sh; else bash job_extract_TMC.sh; fi
    ;;
6)  # fit every gene of every group -> estimate_TMC/ (one array task per group, or all groups here)
    mkdir -p log
    if have_qsub; then qsub -t 1-$(wc -l < groups_TMC.txt) job_fit_TMC.sh
    else TG_DATA_ROOT=prepared_TMC TG_ESTIMATE_DIR=estimate_TMC julia -t auto ../mle_telegraph_batch.jl; fi
    ;;
7)  # results: copy them into the repository, where run_all.sh makes the figures from them
    echo "copy selected_groups_TMC.csv and the folder estimate_TMC/ into Tabula_Microcebus/ of the repository"
    ;;
status)
    echo "groups to fit: $(wc -l < groups_TMC.txt 2>/dev/null || echo 0), fitted: $(ls estimate_TMC 2>/dev/null | wc -l)"
    ls -lh h5ad 2>/dev/null || true; tail -n 5 log/tmc_download_*.log 2>/dev/null || true
    if have_qsub; then qstat -u "$USER"; fi
    ;;
*)  echo "usage: bash run_TMC_pipeline.sh {1|2|3|4|5|6|7|status}"; exit 1 ;;
esac
