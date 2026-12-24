#!/bin/bash
# Grid Engine job: write the count matrix of every selected group (one per donor) into prepared_TS/.
# Submitted by step 4 of run_TS_pipeline.sh (or run directly with bash where there is no qsub).
#$ -N ts_extract
#$ -cwd
#$ -l h_rt=12:00:00
#$ -pe sharedmem 4
#$ -l h_vmem=16G             # per core (4 x 16G = 64G): one organ is loaded at a time
#$ -o log/ts_extract_$JOB_ID.log
#$ -e log/ts_extract_$JOB_ID.err

mkdir -p log
echo "Job started at: $(date) on $(hostname)"

if [ -f /etc/profile.d/modules.sh ]; then      # Eddie: Python with the packages of ../requirements.txt
    source /etc/profile.d/modules.sh; module purge; module load anaconda
fi

python tabula_extract.py --h5ad h5ad/TS_*.h5ad --select selected_groups.csv \
       --split-donor --outdir prepared_TS

ls -d prepared_TS/TS__* > groups.txt
echo "groups written: $(wc -l < groups.txt)"
echo "Job finished at: $(date)"
