#!/usr/bin/env python
"""RBP motif PWMs for edgeprior featurize.

1. RNAcompete (Ray et al. 2013) human PWMs from the MEME Suite motif database
   tarball (RNA/Ray2013_rbp_Homo_sapiens.meme; MOTIF alt names are RBP symbols).
2. ENCODE RBNS (Dominguez et al. 2018): PWMs built from each RBP's k-mer
   enrichment (R) table by aligning its top k-mers to the best one and weighting
   by (R - 1). This is a simple, transparent approximation of the published logos;
   check a few (RBFOX2 should give UGCAUG-like, PTBP3 CU-rich, HNRNPC U-rich).

Outputs: data/motifs/rnacompete_human.meme, data/motifs/rbns.meme, motif_summary.tsv
Usage:   python 05_motifs.py [--meme-db-version 12.25] [--top 10]
"""
import argparse
import io
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from encode_api import download
from edgeprior.runlog import DataCheckError, atomic_path, log_filter, run_log, write_text, write_tsv

# UNVERIFIED: URL pattern and release numbers not reachable from the development session;
# check against https://meme-suite.org/meme/doc/download.html on first run.
MEME_URL = "https://meme-suite.org/meme/meme-software/Databases/motifs/motif_databases.{v}.tgz"
ALPH = "ACGU"


def fetch_meme_db(dest: Path, version: str | None) -> tuple[Path, str]:
    """Return (path, release used). The release is stored next to the file so reruns
    keep recording which database version the motifs came from."""
    out = dest / "rnacompete_human.meme"
    ver_file = dest / "rnacompete_human.version"
    if out.exists():
        used = ver_file.read_text().strip() if ver_file.exists() else "unknown (pre-existing)"
        print(f"RNAcompete: reusing {out} (MEME database release {used})")
        return out, used
    versions = [version] if version else [f"12.{i}" for i in range(30, 18, -1)]
    for v in versions:
        r = requests.get(MEME_URL.format(v=v), timeout=600)
        print(f"MEME motif databases {v}: HTTP {r.status_code}")
        if r.ok and r.content[:2] == b"\x1f\x8b":
            with tarfile.open(fileobj=io.BytesIO(r.content)) as tf:
                m = [x for x in tf.getmembers() if x.name.endswith("Ray2013_rbp_Homo_sapiens.meme")]
                if not m:
                    raise FileNotFoundError("Ray2013_rbp_Homo_sapiens.meme not in tarball")
                data = tf.extractfile(m[0]).read()
            with atomic_path(out) as tmp:
                Path(tmp).write_bytes(data)
            write_text(ver_file, v + "\n")
            print(f"MEME motif databases {v}: extracted {m[0].name}")
            return out, v
    raise RuntimeError("could not download the MEME motif database; download it manually "
                       "from https://meme-suite.org/meme/doc/download.html")


def read_enrichment(path: Path) -> pd.Series:
    """RBNS enrichment table -> R per k-mer at the most enriched concentration."""
    df = pd.read_csv(path, sep="\t", comment="#")
    kcol = df.columns[0]
    df = df[df[kcol].astype(str).str.fullmatch(r"[ACGTUacgtu]+")]
    num = df.drop(columns=[kcol]).apply(pd.to_numeric, errors="coerce")
    best = num.max().idxmax()
    s = pd.Series(num[best].to_numpy(), index=df[kcol].str.upper().str.replace("T", "U"))
    return s.dropna().sort_values(ascending=False)


def kmers_to_pwm(r: pd.Series, top: int, pad: int = 2,
                 min_enrichment: float = 1.5) -> np.ndarray | None:
    """PWM from the top enriched k-mers, or None when the table shows no real enrichment:
    the most enriched k-mer must reach R >= min_enrichment (docs/decisions.md D10)."""
    if r.empty or r.max() < min_enrichment:
        return None
    r = r[r > 1.0].head(top)
    if len(r) < 2:
        return None
    k = len(r.index[0])
    W = k + 2 * pad
    counts = np.zeros((W, 4)) + 1e-3
    seed = r.index[0]
    for km, R in r.items():
        best, off = -1, 0
        for o in range(-pad, pad + 1):
            m = sum(1 for i in range(k) if 0 <= i + o < k and km[i] == seed[i + o])
            if m > best:
                best, off = m, o
        w = R - 1.0
        for i, c in enumerate(km):
            counts[pad + i - off, ALPH.index(c)] += w
    p = counts / counts.sum(1, keepdims=True)
    ic = 2 + (p * np.log2(p)).sum(1)
    keep = np.nonzero(ic > 0.5)[0]
    if len(keep) < 3:
        return None
    return p[keep.min():keep.max() + 1]


def write_meme(motifs, path):
    lines = ["MEME version 4", "", "ALPHABET= ACGU", "", "strands: +", "",
             "Background letter frequencies", "A 0.25 C 0.25 G 0.25 U 0.25", ""]
    for mid, rbp, pwm in motifs:
        lines += [f"MOTIF {mid} {rbp}",
                  f"letter-probability matrix: alength= 4 w= {len(pwm)} nsites= 20 E= 0"]
        lines += [" ".join(f"{x:.4f}" for x in row) for row in pwm] + [""]
    write_text(path, "\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--encode-dir", default="data/encode")
    ap.add_argument("--out", default="data/motifs")
    ap.add_argument("--meme-db-version")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--min-enrichment", type=float, default=1.5,
                    help="minimum R of the most enriched k-mer for an RBNS PWM (D10)")
    ap.add_argument("--k", default="5", help="RBNS k-mer size to use (5 is the most robust)")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("05_motifs", a, log_dir=a.log_dir,
                 inputs=[Path(a.encode_dir) / "rbns_files.tsv"]):
        build(a)


def build(a):
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    summary = []

    rc, rc_version = fetch_meme_db(out, a.meme_db_version)
    n_rc = sum(1 for ln in rc.read_text().splitlines() if ln.startswith("MOTIF"))
    if n_rc == 0:
        raise DataCheckError(f"{rc} contains no motifs")
    summary.append({"source": "RNAcompete", "file": rc.name, "n_motifs": n_rc,
                    "version": f"MEME motif databases {rc_version}"})

    rf_path = Path(a.encode_dir) / "rbns_files.tsv"
    if rf_path.exists():
        rf = pd.read_csv(rf_path, sep="\t", dtype={"k": str})
        sel = rf[rf["k"] == a.k]
        log_filter("05", f"RBNS enrichment files for k={a.k}", len(rf), len(sel))
        if sel.empty:
            raise DataCheckError(f"no RBNS files for k={a.k}; available: "
                                 f"{rf['k'].value_counts().to_dict()}")
        one = sel.drop_duplicates("rbp")
        log_filter("05", "RBNS files, first one per RBP", len(sel), len(one))
        motifs, unparsed, uninformative = [], [], []
        for r in one.itertuples():
            p = download(r.href, out / "rbns_raw" / f"{r.accession}.tsv", r.md5sum)
            try:
                pwm = kmers_to_pwm(read_enrichment(p), a.top,
                                   min_enrichment=a.min_enrichment)
            except (ValueError, KeyError, IndexError, pd.errors.ParserError) as e:
                unparsed.append(f"{r.rbp} ({p.name}: {e})")   # reported below
                continue
            if pwm is None:
                uninformative.append(r.rbp)
                continue
            motifs.append((f"RBNS_{r.rbp}", r.rbp, pwm))
        log_filter("05", "RBNS RBPs with a usable PWM", len(one), len(motifs))
        if unparsed:
            print(f"WARNING {len(unparsed)} RBNS tables could not be parsed: {unparsed[:10]}")
        if uninformative:
            print(f"[05] {len(uninformative)} RBPs had no k-mer with R >= "
                  f"{a.min_enrichment}, too few enriched k-mers, or too little information "
                  f"for a PWM: {uninformative[:20]}")
        if not motifs:
            raise DataCheckError("no RBNS PWM could be built")
        write_meme(motifs, out / "rbns.meme")
        summary.append({"source": "RBNS", "file": "rbns.meme", "n_motifs": len(motifs),
                        "version": f"ENCODE RBNS, k={a.k}, top {a.top} k-mers, "
                                   f"min R {a.min_enrichment}"})
    else:
        print("rbns_files.tsv not found; run 02_encode_metadata.py first for RBNS motifs")
    write_tsv(pd.DataFrame(summary), out / "motif_summary.tsv")
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == "__main__":
    main()
