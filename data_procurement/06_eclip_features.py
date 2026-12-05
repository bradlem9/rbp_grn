#!/usr/bin/env python
"""eCLIP peak overlap per (event, RBP, channel) -> edgeprior external feature
table (use with `featurize --external eclip=data/edgeprior_inputs/eclip.tsv.gz`).

Peaks are filtered with the Van Nostrand et al. thresholds (log2 fold-enrichment
>= 3 and -log10 p >= 3 over size-matched input; narrowPeak columns 7 and 8) and
must be on the same strand as the region. K562 and HepG2 peaks are pooled per RBP.

LEAKAGE: if eCLIP is a feature, do not use eCLIP-derived labels for evaluation,
and report the prior's performance with and without it (`evaluate --drop ext__eclip`).

Usage: python 06_eclip_features.py [--min-log2fc 3 --min-log10p 3]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from encode_api import download


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--encode-dir", default="data/encode")
    ap.add_argument("--coords", default="data/edgeprior_inputs/region_coords.tsv")
    ap.add_argument("--out", default="data/edgeprior_inputs/eclip.tsv.gz")
    ap.add_argument("--min-log2fc", type=float, default=3.0)
    ap.add_argument("--min-log10p", type=float, default=3.0)
    a = ap.parse_args()
    ef = pd.read_csv(Path(a.encode_dir) / "eclip_files.tsv", sep="\t")
    raw = Path(a.encode_dir) / "eclip_raw"
    peaks = []
    for r in ef.itertuples():
        p = download(r.href, raw / f"{r.accession}.bed.gz", r.md5sum)
        b = pd.read_csv(p, sep="\t", header=None, usecols=range(8),
                        names=["chrom", "start", "end", "name", "score", "strand", "l2fc", "l10p"])
        b = b[(b["l2fc"] >= a.min_log2fc) & (b["l10p"] >= a.min_log10p)]
        b["rbp"] = r.rbp
        peaks.append(b[["rbp", "chrom", "start", "end", "strand"]])
    peaks = pd.concat(peaks, ignore_index=True)
    print(f"{len(peaks)} peaks for {peaks['rbp'].nunique()} RBPs after filtering")

    co = pd.read_csv(a.coords, sep="\t")
    channels = sorted(co["channel"].unique())
    events = co["event_id"].unique()
    ev_idx = {e: i for i, e in enumerate(events)}
    rbps = sorted(peaks["rbp"].unique())
    arr = np.zeros((len(rbps), len(events), len(channels)), dtype=np.int32)
    for (chrom, strand), reg in co.groupby(["chrom", "strand"]):
        rs = reg["start"].to_numpy() - 1          # 0-based half-open like BED
        re_ = reg["end"].to_numpy()
        ei = reg["event_id"].map(ev_idx).to_numpy()
        ci = reg["channel"].map({c: i for i, c in enumerate(channels)}).to_numpy()
        pk = peaks[(peaks["chrom"] == chrom) & (peaks["strand"] == strand)]
        for k, rbp in enumerate(rbps):
            q = pk[pk["rbp"] == rbp]
            if q.empty:
                continue
            st, en = np.sort(q["start"].to_numpy()), np.sort(q["end"].to_numpy())
            # overlapping peaks = #(peak.start < region.end) - #(peak.end <= region.start)
            n = np.searchsorted(st, re_, side="left") - np.searchsorted(en, rs, side="right")
            arr[k, ei, ci] = np.maximum(n, 0)
    R, E, C = arr.shape
    df = pd.DataFrame(arr.reshape(R * E, C), columns=[f"peaks_{c}" for c in channels])
    df.insert(0, "event_id", np.tile(events, R))
    df.insert(1, "rbp", np.repeat(rbps, E))
    df["peaks_any"] = (df[[f"peaks_{c}" for c in channels]].sum(axis=1) > 0).astype(int)
    df.to_csv(a.out, sep="\t", index=False)
    print(f"wrote {a.out}: {len(df)} (event, RBP) rows; "
          f"{df['peaks_any'].mean():.3%} with >=1 peak. Direct-binding column: ext__eclip__peaks_any")


if __name__ == "__main__":
    main()
