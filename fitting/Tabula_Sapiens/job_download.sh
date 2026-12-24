#!/bin/bash
# Grid Engine job on a staging node: download + unzip the 22 Tabula Sapiens organs
#     qsub job_download.sh
#$ -N ts_download
#$ -cwd
#$ -q staging
#$ -l h_rt=06:00:00
#$ -o log/ts_download_$JOB_ID.log
#$ -e log/ts_download_$JOB_ID.err

mkdir -p log
echo "Job started at: $(date) on $(hostname)"
bash download_TS.sh
echo "Job finished at: $(date)"
