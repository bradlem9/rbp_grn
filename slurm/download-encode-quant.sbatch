#!/bin/bash
#SBATCH --job-name=rbp_grn_download_encode_quant
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
# Download the ENCODE knockdown RSEM transcript quantifications (~61 GB, estimate; the
# route A row of <data_dir>/encode/download_sizes.tsv also counts the kallisto files,
# which are not downloaded) into <data_dir>/encode/quantifications.
# Needs `pixi run encode-metadata` first. Paths come from conf/params.cluster.yaml.
# Submit from the project directory on BeeGFS:  mkdir -p logs && sbatch slurm/download-encode-quant.sbatch
# Eight I/O-bound download threads with small in-memory tables: 2 CPUs, 4 GB.
set -euo pipefail
case "$PWD" in
    /home/bradlem9/isilon/*) echo "Launch from BeeGFS, not NFS (no file locking)" >&2; exit 1 ;;
esac
pixi run --locked download-encode-quant
