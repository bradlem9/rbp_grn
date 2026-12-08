#!/bin/bash
#SBATCH --job-name=rbp_grn_download_reference
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
# Download the GRCh38 genome, GENCODE GTF and transcripts, and phyloP (> 1 GB, so not on
# a login node). Paths and the GENCODE release come from conf/params.cluster.yaml.
# Submit from the project directory on BeeGFS:  mkdir -p logs && sbatch slurm/download-reference.sbatch
# One download stream plus streaming gzip: 1 CPU and 4 GB are ample.
set -euo pipefail
case "$PWD" in
    /home/bradlem9/isilon/*) echo "Launch from BeeGFS, not NFS (no file locking)" >&2; exit 1 ;;
esac
pixi run --locked download-reference
