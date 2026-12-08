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
#                            [--attempts N] [--retry-wait SECONDS]
#   e.g. 01_download_reference.sh 29 <publish>/data/reference --phylop
#
# Downloads exceed 1 GB (genome ~0.9 GB compressed, phyloP ~10 GB): run inside a Slurm
# job, not on a login node.
#
# Each file is downloaded to <name>.part (resumable) and renamed only when complete and,
# for .gz files, only after passing `gzip -t`; decompressed copies are written the same
# way. A file that already exists under its final name is therefore complete. A failed
# transfer is resumed from its .part file, waiting --retry-wait seconds (default 60)
# between attempts, until --attempts attempts in a row (default 5) add no bytes; a
# rerun of the script also resumes.
# Writes one log, stdout and stderr combined, to <log-dir>/01_download_reference_<ts>.log.
set -euo pipefail

usage() {
    echo "usage: $0 <gencode_release> <out_dir> [--phylop] [--log-dir DIR]" \
         "[--attempts N] [--retry-wait SECONDS]" >&2
    exit 2
}
[ $# -ge 2 ] || usage
V=$1
OUT=$2
shift 2
PHYLOP=0
LOG_DIR=logs
ATTEMPTS=5
RETRY_WAIT=60
while [ $# -gt 0 ]; do
    case "$1" in
        --phylop) PHYLOP=1 ;;
        --log-dir) [ $# -ge 2 ] || usage; LOG_DIR=$2; shift ;;
        --attempts) [ $# -ge 2 ] || usage; ATTEMPTS=$2; shift ;;
        --retry-wait) [ $# -ge 2 ] || usage; RETRY_WAIT=$2; shift ;;
        *) usage ;;
    esac
    shift
done
case "$V" in ''|*[!0-9]*) echo "gencode_release must be a number, got '$V'" >&2; exit 2 ;; esac
case "$ATTEMPTS" in ''|*[!0-9]*|0) echo "--attempts must be a positive integer" >&2; exit 2 ;; esac
case "$RETRY_WAIT" in ''|*[!0-9]*) echo "--retry-wait must be a whole number of seconds" >&2; exit 2 ;; esac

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
echo "gencode_release: $V  out_dir: $OUT  attempts: $ATTEMPTS  retry_wait: ${RETRY_WAIT}s"

GENCODE="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${V}"
PHYLOP_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw"

fetch() {  # fetch <url> <dest>
    local url=$1 dest=$2
    if [ -s "$dest" ]; then
        echo "complete, skipping: $dest"
    else
        echo "downloading: $url"
        # Each attempt resumes from <dest>.part (-C -). A dropped connection (for example
        # curl exit 56, "unexpected eof") is retried by this loop: curl's own --retry does
        # not cover it. Exit 33 means the server cannot resume; that file restarts from
        # scratch. An attempt that adds bytes to the .part file resets the count, so a
        # large file on a connection that drops every few hundred MB still completes; the
        # loop gives up only after $ATTEMPTS attempts in a row that add nothing.
        local rc before have stalled=0 n=0
        while :; do
            n=$((n + 1))
            before=0
            [ -e "$dest.part" ] && before=$(wc -c < "$dest.part" | tr -d ' ')
            rc=0
            curl -fsSL -C - -o "$dest.part" "$url" || rc=$?
            [ "$rc" -eq 0 ] && break
            if [ "$rc" -eq 33 ]; then
                echo "server cannot resume $url; restarting it"
                rm -f "$dest.part"
            fi
            have=0
            [ -e "$dest.part" ] && have=$(wc -c < "$dest.part" | tr -d ' ')
            if [ "$rc" -ne 33 ] && [ "$have" -gt "$before" ]; then
                stalled=0
            else
                stalled=$((stalled + 1))
            fi
            echo "attempt $n failed (curl exit $rc; $have bytes so far;" \
                 "$stalled/$ATTEMPTS in a row without progress): $url"
            if [ "$stalled" -ge "$ATTEMPTS" ]; then
                echo "giving up on $url after $ATTEMPTS attempts in a row without progress" >&2
                return "$rc"
            fi
            sleep "$RETRY_WAIT"
        done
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
