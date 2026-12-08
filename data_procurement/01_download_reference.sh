#!/usr/bin/env bash
# Download the GRCh38 reference genome, GENCODE annotation and transcripts, and
# optionally the hg38 phyloP 100-way bigWig (docs/datasets.md; approved 2026-12-05).
#
# The GENCODE release MUST match the one ENCODE used for the knockdown quantifications
# (reported by 02_encode_metadata.py in annotation_report.txt; docs/decisions.md D2) and
# the study data.
#
# Usage:
#   01_download_reference.sh <gencode_release> <out_dir> [--phylop] [--log-dir DIR]
#   e.g. 01_download_reference.sh 29 <publish>/data/reference --phylop
#
# Downloads exceed 1 GB (genome ~0.9 GB compressed, phyloP ~10 GB): run inside a Slurm
# job, not on a login node.
#
# Each file is downloaded to <name>.part (resumable) and renamed only when complete and,
# for .gz files, only after passing `gzip -t`; decompressed copies are written the same
# way. A file that already exists under its final name is therefore complete.
# Writes one log, stdout and stderr combined, to <log-dir>/01_download_reference_<ts>.log.
set -euo pipefail

usage() {
    echo "usage: $0 <gencode_release> <out_dir> [--phylop] [--log-dir DIR]" >&2
    exit 2
}
[ $# -ge 2 ] || usage
V=$1
OUT=$2
shift 2
PHYLOP=0
LOG_DIR=logs
while [ $# -gt 0 ]; do
    case "$1" in
        --phylop) PHYLOP=1 ;;
        --log-dir) [ $# -ge 2 ] || usage; LOG_DIR=$2; shift ;;
        *) usage ;;
    esac
    shift
done
case "$V" in ''|*[!0-9]*) echo "gencode_release must be a number, got '$V'" >&2; exit 2 ;; esac

mkdir -p "$LOG_DIR" "$OUT"
LOG="$(cd "$LOG_DIR" && pwd)/01_download_reference_$(date +%Y%m%d-%H%M%S).log"
[ -e "$LOG" ] && LOG="${LOG%.log}_$$.log"     # another run started in the same second
OUT="$(cd "$OUT" && pwd)"
exec > >(tee -a "$LOG") 2>&1

STATUS=FAILED
OUTPUTS=()
finish() {
    echo "outputs:"
    for f in "${OUTPUTS[@]+"${OUTPUTS[@]}"}"; do
        [ -e "$f" ] && echo "  $f  ($(wc -c < "$f" | tr -d ' ') bytes)"
    done
    echo "status: $STATUS  log: $LOG"
}
trap finish EXIT

echo "===== 01_download_reference ====="
echo "started: $(date '+%Y-%m-%dT%H:%M:%S')"
echo "command: $0 $V $OUT$( [ "$PHYLOP" = 1 ] && echo ' --phylop')"
echo "host: $(hostname)  user: $(id -un)  cwd: $PWD"
echo "git_commit: $(git -C "$(dirname "$0")" rev-parse HEAD 2>&1 || echo unknown)"
echo "versions: $(curl --version | head -1); $(gzip --version | head -1)"
echo "gencode_release: $V  out_dir: $OUT"

GENCODE="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${V}"
PHYLOP_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw"

fetch() {  # fetch <url> <dest>
    local url=$1 dest=$2
    if [ -s "$dest" ]; then
        echo "complete, skipping: $dest"
    else
        echo "downloading: $url"
        # resume a previous partial download; curl exits 33 if the server cannot resume,
        # in which case start that file again from scratch
        local rc=0
        curl -fsSL --retry 3 -C - -o "$dest.part" "$url" || rc=$?
        if [ "$rc" -eq 33 ]; then
            echo "server cannot resume $url; restarting it"
            rm -f "$dest.part"
            curl -fsSL --retry 3 -o "$dest.part" "$url"
        elif [ "$rc" -ne 0 ]; then
            return "$rc"
        fi
        case "$dest" in
            *.gz)
                if ! gzip -t "$dest.part"; then
                    rm -f "$dest.part"     # corrupt: do not resume onto it next time
                    echo "corrupt download (gzip -t failed): $url" >&2
                    return 1
                fi ;;
        esac
        mv "$dest.part" "$dest"
    fi
    OUTPUTS+=("$dest")
}

decompress() {  # decompress <file.gz> -> <file>
    local gz=$1 plain=${1%.gz}
    if [ -s "$plain" ]; then
        echo "complete, skipping: $plain"
    else
        echo "decompressing: $gz"
        gzip -dc "$gz" > "$plain.part"
        mv "$plain.part" "$plain"
    fi
    OUTPUTS+=("$plain")
}

fetch "$GENCODE/gencode.v${V}.annotation.gtf.gz" "$OUT/gencode.v${V}.annotation.gtf.gz"
fetch "$GENCODE/gencode.v${V}.transcripts.fa.gz" "$OUT/gencode.v${V}.transcripts.fa.gz"
fetch "$GENCODE/GRCh38.primary_assembly.genome.fa.gz" "$OUT/GRCh38.primary_assembly.genome.fa.gz"
decompress "$OUT/gencode.v${V}.annotation.gtf.gz"
# pyfaidx needs an uncompressed (or bgzipped) FASTA
decompress "$OUT/GRCh38.primary_assembly.genome.fa.gz"
if [ "$PHYLOP" = 1 ]; then
    fetch "$PHYLOP_URL" "$OUT/hg38.phyloP100way.bw"
fi

# contig-name sanity: GENCODE GTF and genome must use the same (chr-prefixed) names
gtf_chroms=$(grep -v '^#' "$OUT/gencode.v${V}.annotation.gtf" | cut -f1 | sort -u)
fa_chroms=$(grep '^>' "$OUT/GRCh38.primary_assembly.genome.fa" | cut -d' ' -f1 | tr -d '>' | sort -u)
missing=$(comm -23 <(echo "$gtf_chroms") <(echo "$fa_chroms") | tr '\n' ' ')
echo "contigs: $(echo "$gtf_chroms" | wc -l | tr -d ' ') in GTF, $(echo "$fa_chroms" | wc -l | tr -d ' ') in genome"
if [ -n "$missing" ]; then
    echo "GTF contigs missing from the genome FASTA: $missing" >&2
    exit 1
fi
STATUS=OK
