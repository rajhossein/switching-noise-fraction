#!/bin/bash
# Grid Engine job: write the count matrices of the selected Tabula Microcebus groups into prepared_TMC/.
# Submitted by step 5 of run_TMC_pipeline.sh (or run directly with bash where there is no qsub).
#$ -N tmc_extract
#$ -cwd
#$ -l h_rt=12:00:00
#$ -pe sharedmem 4
#$ -l h_vmem=16G             # per core (4 x 16G = 64G): one tissue loaded at a time (X + raw_counts + raw)
#$ -o log/tmc_extract_$JOB_ID.log
#$ -e log/tmc_extract_$JOB_ID.err
mkdir -p log
echo "Job started at: $(date) on $(hostname)"
if [ -f /etc/profile.d/modules.sh ]; then      # Eddie: Python with the packages of ../requirements.txt
    source /etc/profile.d/modules.sh; module purge; module load anaconda
fi

# the contamination flag is carried into <group>_cells.csv so a filtered refit is possible later
python tabula_extract.py --h5ad h5ad/LCA_complete_wRaw_toPublish.h5ad --prefix TMC --split-donor \
       --donor-col individual --celltype-col cell_ontology_class_v1 \
       --meta-cols age sex channel_10x possibly_contaminated_barcode_10x \
       --exclude low_quality=low_quality mix_hybrid=mix,hybrid \
       --select selected_groups_TMC.csv --outdir prepared_TMC

ls -d prepared_TMC/TMC__* > groups_TMC.txt
echo "groups written: $(wc -l < groups_TMC.txt)"
echo "Job finished at: $(date)"
