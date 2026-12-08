#!/usr/bin/env python
"""Component 2 tables for edgeprior from SUPPA2 events + the genome FASTA.

For each local splicing event, extract (in TRANSCRIPT orientation):
  up_flank   : F nt immediately upstream of the alternative segment
  alt        : the alternative segment (skipped exon, extra 5'/3' piece,
               retained intron, first mutually exclusive exon)
  alt2       : second mutually exclusive exon (MX only)
  down_flank : F nt immediately downstream of the alternative segment
Flanks are intronic for SE/MX and on the intron side of A5/A3; for RI they are
the flanking exon ends. AF events (promoter choice) and AL events (APA, deferred)
are skipped by default.

Outputs (in --out, default data/edgeprior_inputs):
  events.tsv          event_id, gene_id, chrom, strand, event_type, alt_len,
                      alt_truncated [, ss3_maxent, ss5_maxent, phylop_<channel>]
  regions.tsv         event_id, channel, sequence
  region_coords.tsv   event_id, channel, chrom, start, end, strand (1-based, genomic)
  isoform_events.tsv  event_id, isoform_id, gene_id, sign (+1 = carries inclusion form)
  regions.fa          >event_id|channel  (input for DeepRiPe / RBPNet / embeddings)

Usage:
  python 04_build_event_tables.py --ioe data/suppa/events.ioe \
     --genome data/reference/GRCh38.primary_assembly.genome.fa \
     --from-dpsi data/suppa/dpsi --flank 250 [--phylop data/reference/hg38.phyloP100way.bw]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def left_adj(lo, hi, F):     # segment ending at hi (adjacent on its right side)
    return (max(lo, hi - F + 1), hi) if hi >= lo else None


def right_adj(lo, hi, F):    # segment starting at lo (adjacent on its left side)
    return (lo, min(hi, lo + F - 1)) if hi >= lo else None


def event_intervals(event_id, F):
    """Return (etype, chrom, strand, {channel: (start, end)} genomic 1-based) or None."""
    rest = event_id.split(";", 1)[1]
    parts = rest.split(":")
    etype, chrom, strand, mid = parts[0], parts[1], parts[-1], parts[2:-1]
    num = lambda s: [int(x) for x in s.split("-")]
    iv = {}
    if etype == "SE":
        (e1, s2), (e2, s3) = num(mid[0]), num(mid[1])
        iv = {"left": left_adj(e1 + 1, s2 - 1, F), "alt": (s2, e2),
              "right": right_adj(e2 + 1, s3 - 1, F)}
    elif etype in ("A5", "A3"):
        (x1, y1), (x2, y2) = num(mid[0]), num(mid[1])
        if x1 == x2:                     # shared donor, alternative acceptors
            ylo, yhi = sorted((y1, y2))
            iv = {"left": left_adj(x1 + 1, ylo - 1, F), "alt": (ylo, yhi - 1),
                  "right": (yhi, yhi + F - 1)}
        else:                            # shared acceptor, alternative donors
            xlo, xhi = sorted((x1, x2))
            iv = {"left": (xlo - F + 1, xlo), "alt": (xlo + 1, xhi),
                  "right": right_adj(xhi + 1, y1 - 1, F)}
    elif etype == "MX":
        (e1, s2), (e2, s4), (_, s3), (e3, _) = (num(m) for m in mid)
        exA, exB = sorted([(s2, e2), (s3, e3)])
        iv = {"left": left_adj(e1 + 1, exA[0] - 1, F), "alt": exA, "alt2": exB,
              "right": right_adj(exB[1] + 1, s4 - 1, F)}
    elif etype == "RI":
        s1, (e1, s2), e2 = int(mid[0]), num(mid[1]), int(mid[2])
        iv = {"left": (max(s1, e1 - F + 1), e1), "alt": (e1 + 1, s2 - 1),
              "right": (s2, min(e2, s2 + F - 1))}
    else:
        return None
    iv = {k: v for k, v in iv.items() if v and v[1] >= v[0]}
    # transcript orientation
    if strand == "+":
        names = {"left": "up_flank", "right": "down_flank", "alt": "alt", "alt2": "alt2"}
    else:
        names = {"left": "down_flank", "right": "up_flank", "alt": "alt2" if "alt2" in iv else "alt",
                 "alt2": "alt"}
    return etype, chrom, strand, {names[k]: v for k, v in iv.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ioe", required=True, help="merged SUPPA2 .ioe (all event types)")
    ap.add_argument("--genome", required=True)
    ap.add_argument("--out", default="data/edgeprior_inputs")
    ap.add_argument("--flank", type=int, default=250)
    ap.add_argument("--max-alt", type=int, default=1000,
                    help="longer alt segments keep both ends (max-alt/2 each)")
    ap.add_argument("--types", nargs="+", default=["SE", "A5", "A3", "MX", "RI"])
    ap.add_argument("--from-dpsi", help="dir of .dpsi files: keep events tested in >=1 knockdown")
    ap.add_argument("--extra-events", help="file of event ids to keep as well (e.g. study data)")
    ap.add_argument("--phylop", help="phyloP bigWig (optional, needs pyBigWig)")
    a = ap.parse_args()
    from pyfaidx import Fasta
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    ioe = pd.read_csv(a.ioe, sep="\t")
    ioe["etype"] = ioe["event_id"].str.split(";").str[1].str.split(":").str[0]
    ioe = ioe[ioe["etype"].isin(a.types)]
    if a.from_dpsi:
        keep = set()
        for f in Path(a.from_dpsi).rglob("*.dpsi"):
            d = pd.read_csv(f, sep="\t")
            keep |= set(d.index[d.iloc[:, 0].notna()])
        if a.extra_events:
            keep |= set(Path(a.extra_events).read_text().split())
        ioe = ioe[ioe["event_id"].isin(keep)]
    print(f"{len(ioe)} events of types {sorted(ioe['etype'].unique())}")

    fa = Fasta(a.genome, as_raw=True, sequence_always_upper=True)
    try:
        from maxentpy import maxent
    except ImportError:
        maxent = None
        print("maxentpy not installed: skipping splice-site scores")
    bw = None
    if a.phylop:
        import pyBigWig
        bw = pyBigWig.open(a.phylop)

    def fetch(chrom, s, e, strand):
        seq = fa[chrom][s - 1:e]
        return revcomp(seq) if strand == "-" else seq

    ev_rows, reg_rows, coord_rows, skipped = [], [], [], 0
    for r in ioe.itertuples():
        parsed = event_intervals(r.event_id, a.flank)
        if parsed is None or parsed[1] not in fa:
            skipped += 1
            continue
        etype, chrom, strand, iv = parsed
        row = {"event_id": r.event_id, "gene_id": r.gene_id, "chrom": chrom, "strand": strand,
               "event_type": etype, "alt_len": iv["alt"][1] - iv["alt"][0] + 1,
               "alt_truncated": 0}
        for ch, (s, e) in iv.items():
            if ch.startswith("alt") and e - s + 1 > a.max_alt:
                h = a.max_alt // 2
                seq = fetch(chrom, s, s + h - 1, "+") + "N" * 10 + fetch(chrom, e - h + 1, e, "+")
                seq = revcomp(seq) if strand == "-" else seq
                row["alt_truncated"] = 1
            else:
                seq = fetch(chrom, s, e, strand)
            reg_rows.append({"event_id": r.event_id, "channel": ch, "sequence": seq})
            coord_rows.append({"event_id": r.event_id, "channel": ch, "chrom": chrom,
                               "start": s, "end": e, "strand": strand})
            if bw is not None:
                try:
                    row[f"phylop_{ch}"] = bw.stats(chrom, s - 1, e, type="mean")[0]
                except RuntimeError:
                    row[f"phylop_{ch}"] = np.nan
        if maxent is not None and etype in ("SE", "MX"):
            s, e = iv["alt"]
            try:  # transcript-orientation 3'ss (20 intron + 3 exon), 5'ss (3 exon + 6 intron)
                if strand == "+":
                    ss3, ss5 = fetch(chrom, s - 20, s + 2, "+"), fetch(chrom, e - 2, e + 6, "+")
                else:
                    ss3, ss5 = fetch(chrom, e - 2, e + 20, "-"), fetch(chrom, s - 6, s + 2, "-")
                row["ss3_maxent"], row["ss5_maxent"] = maxent.score3(ss3), maxent.score5(ss5)
            except Exception:  # noqa: BLE001
                pass
        ev_rows.append(row)

    events = pd.DataFrame(ev_rows)
    events.to_csv(out / "events.tsv", sep="\t", index=False)
    regions = pd.DataFrame(reg_rows)
    regions.to_csv(out / "regions.tsv", sep="\t", index=False)
    pd.DataFrame(coord_rows).to_csv(out / "region_coords.tsv", sep="\t", index=False)
    with open(out / "regions.fa", "w") as fh:
        for r in regions.itertuples():
            fh.write(f">{r.event_id}|{r.channel}\n{r.sequence}\n")

    iso = []
    for r in ioe[ioe["event_id"].isin(set(events["event_id"]))].itertuples():
        alt = set(str(r.alternative_transcripts).split(","))
        for t in str(r.total_transcripts).split(","):
            iso.append({"event_id": r.event_id, "isoform_id": t, "gene_id": r.gene_id,
                        "sign": 1 if t in alt else -1})
    pd.DataFrame(iso).to_csv(out / "isoform_events.tsv", sep="\t", index=False)
    print(f"wrote {len(events)} events, {len(regions)} regions, {len(iso)} isoform-event links "
          f"to {out} ({skipped} skipped: unsupported type or contig)")


if __name__ == "__main__":
    main()
