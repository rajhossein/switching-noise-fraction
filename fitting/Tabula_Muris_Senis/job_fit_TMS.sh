#!/bin/bash
# Grid Engine array job: one task = one Tabula Muris Senis group. Submitted twice by step 6 of
# run_TMS_pipeline.sh, once per list of groups, which is passed with -v:
#   qsub -t 1-$(wc -l < groups_TMS_age.txt) \
#        -v LIST=groups_TMS_age.txt,ROOT=prepared_TMS_age,EST=estimate_TMS_age job_fit_TMS.sh
#   qsub -t 1-$(wc -l < groups_TMS_mouse.txt) \
#        -v LIST=groups_TMS_mouse.txt,ROOT=prepared_TMS_mouse,EST=estimate_TMS_mouse job_fit_TMS.sh
# Needs the Julia packages installed once with  julia ../install_julia_packages.jl
#$ -N tms_fit
#$ -cwd
#$ -l h_rt=20:00:00
#$ -pe sharedmem 8
#$ -l h_vmem=2G              # per core (8 x 2G = 16G in total)
#$ -o log/tms_fit_$JOB_ID.$TASK_ID.log
#$ -e log/tms_fit_$JOB_ID.$TASK_ID.err
: "${LIST:?pass -v LIST=...}" "${ROOT:?pass -v ROOT=...}" "${EST:?pass -v EST=...}"
mkdir -p log "$EST"
GROUP=$(basename "$(sed -n "${SGE_TASK_ID}p" "$LIST")")
echo "Job started at: $(date) on $(hostname)"
echo "Task ${SGE_TASK_ID}: ${GROUP}  (root $ROOT -> $EST), slots $NSLOTS"

if [ -f /etc/profile.d/modules.sh ]; then      # Eddie's module system; change for another cluster
    source /etc/profile.d/modules.sh; module purge; module load julia
fi

export JULIA_NUM_THREADS=$NSLOTS
export TG_DATA_ROOT="$ROOT" TG_ESTIMATE_DIR="$EST" TG_GROUP="$GROUP"
julia ../mle_telegraph_batch.jl
echo "Job finished at: $(date)"
