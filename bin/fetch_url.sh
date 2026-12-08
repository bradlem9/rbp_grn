#!/usr/bin/env bash
# Download one URL to a file, resuming after dropped connections.
#
#   fetch_url.sh <url> <dest> [attempts] [retry_wait_seconds]
#
# The transfer goes to <dest>.part and is renamed to <dest> only when curl exits 0.
# Each attempt resumes from <dest>.part (curl -C -). curl's own --retry does not cover a
# dropped connection (exit 56, "unexpected eof"), which ENA/EBI servers produce every
# few hundred MB (seen 2026-12-08 on the cluster), so this loop retries instead:
#   - exit 33 (server cannot resume): that file restarts from scratch;
#   - an attempt that adds bytes resets the count, so a large file on a flaky connection
#     still completes;
#   - the script gives up after <attempts> attempts in a row (default 5) that add nothing,
#     waiting <retry_wait_seconds> (default 60) between attempts.
# Same logic as data_procurement/01_download_reference.sh. Checks the content only
# through curl's exit status: callers verify size and checksum (bin/verify_file.py).
set -euo pipefail

[ "$#" -ge 2 ] && [ "$#" -le 4 ] || {
    echo "usage: fetch_url.sh <url> <dest> [attempts] [retry_wait_seconds]" >&2; exit 2; }
url=$1
dest=$2
attempts=${3:-5}
wait_s=${4:-60}
case "$attempts" in ''|*[!0-9]*|0) echo "fetch_url.sh: attempts must be a positive integer" >&2; exit 2 ;; esac
case "$wait_s" in ''|*[!0-9]*) echo "fetch_url.sh: retry wait must be whole seconds" >&2; exit 2 ;; esac

size_of() { if [ -e "$1" ]; then wc -c < "$1" | tr -d ' '; else echo 0; fi; }

echo "[fetch_url] $url -> $dest" >&2
stalled=0
n=0
while :; do
    n=$((n + 1))
    before=$(size_of "$dest.part")
    rc=0
    curl -fsSL -C - -o "$dest.part" "$url" || rc=$?
    [ "$rc" -eq 0 ] && break
    if [ "$rc" -eq 33 ]; then
        echo "[fetch_url] server cannot resume; restarting $url" >&2
        rm -f "$dest.part"
    fi
    have=$(size_of "$dest.part")
    if [ "$rc" -ne 33 ] && [ "$have" -gt "$before" ]; then
        stalled=0
    else
        stalled=$((stalled + 1))
    fi
    echo "[fetch_url] attempt $n failed (curl exit $rc; $have bytes so far;" \
         "$stalled/$attempts in a row without progress)" >&2
    if [ "$stalled" -ge "$attempts" ]; then
        echo "[fetch_url] giving up on $url after $attempts attempts in a row without progress" >&2
        exit "$rc"
    fi
    sleep "$wait_s"
done
mv "$dest.part" "$dest"
echo "[fetch_url] done after $n attempt(s): $dest ($(size_of "$dest") bytes)" >&2
