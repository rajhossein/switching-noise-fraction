#!/bin/bash
# Grid Engine job on a staging node: download Tabula Microcebus v1.0 (all cells, raw counts in layers['raw_counts'])
# into h5ad/. Submitted by step 1 of run_TMC_pipeline.sh (or run directly with bash where there is no qsub).
# Source: figshare article 14468196 (scanpy/anndata files for Tabula Microcebus), file 31777475, 9.0 GB
#$ -N tmc_download
#$ -cwd
#$ -q staging
#$ -l h_rt=12:00:00
#$ -o log/tmc_download_$JOB_ID.log
#$ -e log/tmc_download_$JOB_ID.err
mkdir -p log h5ad
echo "Job started at: $(date) on $(hostname)"

F=h5ad/LCA_complete_wRaw_toPublish.h5ad
MD5=27fdc4a19230b7821c2015d103f77fd2
URL=https://ndownloader.figshare.com/files/31777475

ok() { [ -s "$F" ] && [ "$(md5sum "$F" | cut -d' ' -f1)" = "$MD5" ]; }

if ok; then
  echo "already present and md5 OK: $F"
else
  for try in 1 2 3; do
    echo "attempt $try: $URL"
    wget -c --tries=5 --timeout=120 --progress=dot:giga -O "$F.part" "$URL" && mv "$F.part" "$F"
    ok && break
    echo "  md5 mismatch or incomplete; retrying"; [ -f "$F" ] && mv "$F" "$F.part"
  done
fi
ok || { echo "DOWNLOAD FAILED (md5 must be $MD5)"; exit 1; }
ls -lh h5ad
echo "md5 OK ($MD5)"
echo "Job finished at: $(date)"
