#!/bin/bash
# Grid Engine job on a staging node: download the Tabula Muris Senis droplet raw-count object into h5ad/.
# Submitted by step 1 of run_TMS_pipeline.sh (or run directly with bash where there is no qsub).
#$ -N tms_download
#$ -cwd
#$ -q staging
#$ -l h_rt=06:00:00
#$ -o log/tms_download_$JOB_ID.log
#$ -e log/tms_download_$JOB_ID.err
mkdir -p log h5ad
echo "Job started at: $(date) on $(hostname)"

F=h5ad/tabula-muris-senis-droplet-official-raw-obj.h5ad
# Raw UMI counts, all droplet (10x) cells; obs: tissue, cell_ontology_class, age, sex, mouse.id
URLS=(
  https://exampledata.scverse.org/scvi-tools/tabula-muris-senis-droplet-official-raw-obj.h5ad
  https://czb-tabula-muris-senis.s3.us-west-2.amazonaws.com/Data-objects/tabula-muris-senis-droplet-official-raw-obj.h5ad
)

is_hdf5() { [ -s "$1" ] && [ "$(head -c 8 "$1" | od -An -c | tr -d ' ')" = '211HDF\r\n032\n' ]; }

if is_hdf5 "$F"; then
  echo "already present: $F"
else
  for u in "${URLS[@]}"; do
    echo "trying $u"
    wget -c --tries=5 --timeout=60 --progress=dot:giga -O "$F.part" "$u" && mv "$F.part" "$F"
    if is_hdf5 "$F"; then echo "OK from $u"; break; fi
    echo "  failed or not an HDF5 file; removing"; rm -f "$F" "$F.part"
  done
fi

is_hdf5 "$F" || { echo "DOWNLOAD FAILED from all sources (see figshare doi:10.6084/m9.figshare.8273102.v2)"; exit 1; }
ls -lh h5ad
md5sum "$F" | tee h5ad/md5sum.txt
echo "Job finished at: $(date)"
