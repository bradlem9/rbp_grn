#!/usr/bin/env bash
# Reference genome + annotation. ANNOTATION MUST MATCH the one used to quantify
# the knockdowns (route A: whatever 02_encode_metadata.py reports, usually V29)
# AND your study data. Usage: bash 01_download_reference.sh 29 [--phylop]
set -euo pipefail
V=${1:-29}
OUT=${OUT:-data/reference}
mkdir -p "$OUT"; cd "$OUT"
G=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${V}
for f in gencode.v${V}.annotation.gtf.gz gencode.v${V}.transcripts.fa.gz GRCh38.primary_assembly.genome.fa.gz; do
  [ -s "$f" ] || wget -c "$G/$f"
done
[ -s "gencode.v${V}.annotation.gtf" ] || gunzip -k "gencode.v${V}.annotation.gtf.gz"
# pyfaidx needs an uncompressed (or bgzipped) FASTA
[ -s GRCh38.primary_assembly.genome.fa ] || gunzip -k GRCh38.primary_assembly.genome.fa.gz
if [[ "${2:-}" == "--phylop" ]]; then   # ~9-10 GB
  [ -s hg38.phyloP100way.bw ] || wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw
fi
echo "reference ready in $OUT"
