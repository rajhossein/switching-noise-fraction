#!/bin/bash
# Grid Engine array job: one task = one Tabula Sapiens group (tissue x cell type x donor).
# Submitted by step 5 of run_TS_pipeline.sh, after job_extract.sh has written groups.txt:
#     qsub -t 1-$(wc -l < groups.txt) job_fit.sh
# Needs the Julia packages installed once with  julia ../install_julia_packages.jl
#$ -N ts_fit
#$ -cwd
#$ -l h_rt=20:00:00
#$ -pe sharedmem 8           # 8 cores on one node -> $NSLOTS = 8
#$ -l h_vmem=2G              # per core (8 x 2G = 16G in total; one group needs less than 2G)
#$ -o log/ts_fit_$JOB_ID.$TASK_ID.log
#$ -e log/ts_fit_$JOB_ID.$TASK_ID.err

mkdir -p log estimate_TS
GROUP=$(basename "$(sed -n "${SGE_TASK_ID}p" groups.txt)")
echo "Job started at: $(date) on $(hostname)"
echo "Task ${SGE_TASK_ID}: ${GROUP}, slots ${NSLOTS}"

if [ -f /etc/profile.d/modules.sh ]; then      # Eddie's module system; change for another cluster
    source /etc/profile.d/modules.sh; module purge; module load julia
fi
julia --version

export JULIA_NUM_THREADS=$NSLOTS
export TG_DATA_ROOT="prepared_TS"
export TG_ESTIMATE_DIR="estimate_TS"
export TG_GROUP="$GROUP"      # exact folder name: fits this one group only
julia ../mle_telegraph_batch.jl
echo "Job finished at: $(date)"
