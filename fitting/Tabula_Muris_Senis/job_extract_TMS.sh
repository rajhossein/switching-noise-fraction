#!/bin/bash
# Grid Engine job: write the count matrices of the selected Tabula Muris Senis groups (age-pooled and
# per-mouse). Submitted by step 5 of run_TMS_pipeline.sh (or run directly with bash where there is no qsub).
#$ -N tms_extract
#$ -cwd
#$ -l h_rt=12:00:00
#$ -pe sharedmem 4
#$ -l h_vmem=16G             # per core (4 x 16G = 64G): one tissue is loaded at a time
#$ -o log/tms_extract_$JOB_ID.log
#$ -e log/tms_extract_$JOB_ID.err
mkdir -p log
echo "Job started at: $(date) on $(hostname)"
if [ -f /etc/profile.d/modules.sh ]; then      # Eddie: Python with the packages of ../requirements.txt
    source /etc/profile.d/modules.sh; module purge; module load anaconda
fi
H5=h5ad/tabula-muris-senis-droplet-official-raw-obj.h5ad

# age-pooled groups (ageing series + 3m young-adult)
python tabula_extract.py --h5ad $H5 --prefix TMS --split-donor --donor-col age \
       --meta-cols sex mouse.id --select selected_groups_TMS_age.csv --outdir prepared_TMS_age
ls -d prepared_TMS_age/TMS__* > groups_TMS_age.txt

# per-mouse replicate groups
python tabula_extract.py --h5ad $H5 --prefix TMS --split-donor --donor-col mouse.id \
       --meta-cols age sex --select selected_groups_TMS_mouse.csv --outdir prepared_TMS_mouse
ls -d prepared_TMS_mouse/TMS__* > groups_TMS_mouse.txt

echo "groups written: age $(wc -l < groups_TMS_age.txt), mouse $(wc -l < groups_TMS_mouse.txt)"
echo "Job finished at: $(date)"
