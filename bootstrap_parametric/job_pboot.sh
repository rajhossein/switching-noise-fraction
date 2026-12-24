#!/bin/bash
# Grid Engine array job: one task = one bootstrap replicate of one group (a line "GROUP REPLICATE" of boot_tasks.txt)
# Submit from bootstrap_parametric/ after step 1 of run_pboot_eddie.sh has written boot_tasks.txt:
#     qsub -t 1-$(wc -l < boot_tasks.txt) job_pboot.sh
#$ -N ts_pboot
#$ -cwd
#$ -l h_rt=03:00:00          # a lung-macrophage replicate: well under an hour on 4 cores; a G19 or G20 one: minutes
#$ -pe sharedmem 4           # 4 cores on one node -> $NSLOTS = 4 (pbfit's threads)
#$ -l h_vmem=4G              # PER-CORE memory (4 x 4G = 16G total; the largest group needs well under 2G)
#$ -o log/ts_pboot_$JOB_ID.$TASK_ID.log
#$ -e log/ts_pboot_$JOB_ID.$TASK_ID.err

mkdir -p log pboot

read -r GROUP REP <<< "$(sed -n "${SGE_TASK_ID}p" boot_tasks.txt)"

echo "Job started at: $(date)"
echo "Running on host: $(hostname)"
echo "Task ${SGE_TASK_ID}: ${GROUP}, replicate ${REP}"
echo "Slots (NSLOTS): $NSLOTS"
echo "-------------------------------"

source /etc/profile.d/modules.sh
module purge
module load anaconda          # <- CHANGE to how you get python with numpy and pandas on Eddie
                              #    (e.g. 'module load anaconda' + 'conda activate <env>', as in job_extract.sh)

python run_pboot.py --groups "$GROUP" --rep "$REP"

echo "-------------------------------"
echo "Job finished at: $(date)"
