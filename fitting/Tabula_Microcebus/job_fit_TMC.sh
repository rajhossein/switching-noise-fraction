#!/bin/bash
# Grid Engine array job: one task = one Tabula Microcebus group (tissue x cell type x individual).
# Submitted by step 6 of run_TMC_pipeline.sh, after job_extract_TMC.sh has written groups_TMC.txt:
#     qsub -t 1-$(wc -l < groups_TMC.txt) job_fit_TMC.sh
# Needs the Julia packages installed once with  julia ../install_julia_packages.jl
#$ -N tmc_fit
#$ -cwd
#$ -l h_rt=06:00:00
#$ -pe sharedmem 8
#$ -l h_vmem=2G              # per core (8 x 2G = 16G in total)
#$ -o log/tmc_fit_$JOB_ID.$TASK_ID.log
#$ -e log/tmc_fit_$JOB_ID.$TASK_ID.err

mkdir -p log estimate_TMC
GROUP=$(basename "$(sed -n "${SGE_TASK_ID}p" groups_TMC.txt)")
echo "Job started at: $(date) on $(hostname)"
echo "Task ${SGE_TASK_ID}: ${GROUP}, slots ${NSLOTS}"

if [ -f /etc/profile.d/modules.sh ]; then      # Eddie's module system; change for another cluster
    source /etc/profile.d/modules.sh; module purge; module load julia
fi
julia --version

export JULIA_NUM_THREADS=$NSLOTS
export TG_DATA_ROOT="prepared_TMC"
export TG_ESTIMATE_DIR="estimate_TMC"
export TG_GROUP="$GROUP"
julia ../mle_telegraph_batch.jl
echo "Job finished at: $(date)"
