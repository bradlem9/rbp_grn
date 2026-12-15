#!/usr/bin/env python
"""eCLIP peak overlap per (event, RBP, channel) -> edgeprior external feature
table (use with `featurize --external eclip=data/edgeprior_inputs/eclip.tsv.gz`).

Peaks are filtered with the Van Nostrand et al. thresholds (log2 fold-enrichment
>= 3 and -log10 p >= 3 over size-matched input; narrowPeak columns 7 and 8) and
must be on the same strand as the region. K562 and HepG2 peaks are pooled per RBP.

LEAKAGE: if eCLIP is a feature, do not use eCLIP-derived labels for evaluation,
and report the prior's performance with and without it (`evaluate --drop ext__eclip`).

Usage: python 06_eclip_features.py [--min-log2fc 3 --min-log10p 3]
       python 06_eclip_features.py --encode-dir <dir> --raw-dir <dir> --coords ... --out ...
       (--raw-dir holds the downloaded peak BEDs; the pipeline points it at the task
       directory so nothing is written beside the staged inputs)
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from encode_api import download
from edgeprior.runlog import DataCheckError, check_contigs, log_filter, run_log, write_tsv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--encode-dir", default="data/encode")
    ap.add_argument("--raw-dir", help="where the peak BEDs are downloaded "
                                      "(default <encode-dir>/eclip_raw)")
    ap.add_argument("--coords", default="data/edgeprior_inputs/region_coords.tsv")
    ap.add_argument("--out", default="data/edgeprior_inputs/eclip.tsv.gz")
    ap.add_argument("--min-log2fc", type=float, default=3.0)
    ap.add_argument("--min-log10p", type=float, default=3.0)
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("06_eclip_features", a, log_dir=a.log_dir,
                 inputs=[Path(a.encode_dir) / "eclip_files.tsv", a.coords]):
        build(a)


def build(a):
    ef = pd.read_csv(Path(a.encode_dir) / "eclip_files.tsv", sep="\t")
    raw = Path(a.raw_dir) if a.raw_dir else Path(a.encode_dir) / "eclip_raw"
    peaks, n_in, empty = [], 0, []
    for r in ef.itertuples():
        p = download(r.href, raw / f"{r.accession}.bed.gz", r.md5sum)
        b = pd.read_csv(p, sep="\t", header=None, usecols=range(8),
                        names=["chrom", "start", "end", "name", "score", "strand", "l2fc", "l10p"])
        n_in += len(b)
        kept = b[(b["l2fc"] >= a.min_log2fc) & (b["l10p"] >= a.min_log10p)]
        if kept.empty:
            empty.append(f"{r.rbp} ({r.accession}, {len(b)} peaks before filtering)")
        kept = kept.assign(rbp=r.rbp)
        peaks.append(kept[["rbp", "chrom", "start", "end", "strand"]])
    peaks = pd.concat(peaks, ignore_index=True)
    log_filter("06", f"eCLIP peaks with log2FC >= {a.min_log2fc} and -log10 p >= "
               f"{a.min_log10p}, {len(ef)} files", n_in, len(peaks))
    if empty:
        print(f"[06] {len(empty)} files have no peak passing the thresholds: {empty[:10]}")
    print(f"{len(peaks)} peaks for {peaks['rbp'].nunique()} RBPs after filtering")
    strands = set(peaks["strand"])
    if not strands <= {"+", "-"}:
        raise DataCheckError(f"eCLIP peaks must be stranded (+/-); found {sorted(strands)}")

    co = pd.read_csv(a.coords, sep="\t")
    check_contigs(set(co["chrom"]), set(peaks["chrom"]), "event regions", "eCLIP peaks")
    channels = sorted(co["channel"].unique())
    events = co["event_id"].unique()
    ev_idx = {e: i for i, e in enumerate(events)}
    rbps = sorted(peaks["rbp"].unique())
    arr = np.zeros((len(rbps), len(events), len(channels)), dtype=np.int32)
    for (chrom, strand), reg in co.groupby(["chrom", "strand"]):
        # region_coords are 1-based closed [start, end]; BED peaks are 0-based half-open
        # [start, end). Convert regions to half-open: [start - 1, end).
        rs = reg["start"].to_numpy() - 1
        re_ = reg["end"].to_numpy()
        ei = reg["event_id"].map(ev_idx).to_numpy()
        ci = reg["channel"].map({c: i for i, c in enumerate(channels)}).to_numpy()
        pk = peaks[(peaks["chrom"] == chrom) & (peaks["strand"] == strand)]
        for k, rbp in enumerate(rbps):
            q = pk[pk["rbp"] == rbp]
            if q.empty:
                continue
            st, en = np.sort(q["start"].to_numpy()), np.sort(q["end"].to_numpy())
            # half-open intervals overlap iff peak.start < region.end and peak.end >
            # region.start; count = #(peak.start < region.end) - #(peak.end <= region.start)
            n = np.searchsorted(st, re_, side="left") - np.searchsorted(en, rs, side="right")
            arr[k, ei, ci] = np.maximum(n, 0)
    R, E, C = arr.shape
    df = pd.DataFrame(arr.reshape(R * E, C), columns=[f"peaks_{c}" for c in channels])
    df.insert(0, "event_id", np.tile(events, R))
    df.insert(1, "rbp", np.repeat(rbps, E))
    df["peaks_any"] = (df[[f"peaks_{c}" for c in channels]].sum(axis=1) > 0).astype(int)
    if df["peaks_any"].sum() == 0:
        raise DataCheckError("no event region overlaps any eCLIP peak: check strand and "
                             "coordinate conventions and the genome build of both inputs")
    write_tsv(df, a.out)
    print(f"wrote {a.out}: {len(df)} (event, RBP) rows; "
          f"{df['peaks_any'].mean():.3%} with >=1 peak. Direct-binding column: ext__eclip__peaks_any")


if __name__ == "__main__":
    main()
