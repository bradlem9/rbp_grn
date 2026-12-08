#!/usr/bin/env python
"""Candidate regulator list for the RBP layer (Component 1): human proteins with
a GO annotation to regulation of (alternative) splicing, intersected with RBPs
that have a motif (sequence specificity) and, separately, with ENCODE knockdowns.

GO terms (descendants included via QuickGO):
  GO:0000381  regulation of alternative mRNA splicing, via spliceosome
  GO:0043484  regulation of RNA splicing
Curate the result by hand against Van Nostrand et al. 2020 (Nature 583:711),
Supplementary Data 1, whose functional-annotation columns flag splicing
regulators; the thesis should cite whichever list is final.

Outputs (data/rbp_lists): go_splicing_regulators.txt, splicing_rbps_with_motif.txt,
splicing_rbps_with_knockdown.txt, rbp_list_summary.tsv
"""
import argparse
import datetime as _dt
import io
from pathlib import Path

import pandas as pd
import requests

from edgeprior.runlog import DataCheckError, run_log, write_text, write_tsv

# UNVERIFIED: endpoint and parameter names (goUsage, downloadLimit) were not reachable from
# the development session; check the first run's log for the number of symbols returned.
QUICKGO = "https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch"


def go_symbols(go_ids):
    params = {"goId": ",".join(go_ids), "goUsage": "descendants", "taxonId": "9606",
              "geneProductType": "protein", "downloadLimit": "100000"}
    r = requests.get(QUICKGO, params=params, headers={"Accept": "text/tsv"}, timeout=300)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text), sep="\t")
    col = [c for c in df.columns if c.upper() == "SYMBOL"][0]
    syms = set(df[col].dropna().astype(str))
    print(f"[07] QuickGO: {len(df)} annotations, {len(syms)} gene symbols for {go_ids}")
    if not syms:
        raise DataCheckError(f"QuickGO returned no annotations for {go_ids}")
    return syms


def meme_rbps(path):
    out = set()
    for ln in Path(path).read_text().splitlines():
        if ln.startswith("MOTIF"):
            p = ln.split()
            out.add(p[2] if len(p) > 2 else p[1].split("_")[0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--go", nargs="+", default=["GO:0000381", "GO:0043484"])
    ap.add_argument("--meme", nargs="*", default=["data/motifs/rnacompete_human.meme",
                                                  "data/motifs/rbns.meme"])
    ap.add_argument("--kd", default="data/encode/kd_experiments.tsv")
    ap.add_argument("--out", default="data/rbp_lists")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("07_splicing_rbps", a, log_dir=a.log_dir, inputs=a.meme + [a.kd]):
        build(a)


def build(a):
    out = Path(a.out)
    go = go_symbols(a.go)
    present = [m for m in a.meme if Path(m).exists()]
    for m in sorted(set(a.meme) - set(present)):
        print(f"WARNING motif file not found, ignored: {m}")
    if not present:
        raise DataCheckError("none of the --meme motif files exist; run 05_motifs.py first")
    motif = set().union(*[meme_rbps(m) for m in present])
    if Path(a.kd).exists():
        kd = set(pd.read_csv(a.kd, sep="\t")["rbp"])
    else:
        kd = set()
        print(f"WARNING {a.kd} not found: knockdown-based lists will be empty")
    lists = {"go_splicing_regulators": go,
             "splicing_rbps_with_motif": go & motif,
             "splicing_rbps_with_knockdown": go & kd,
             "splicing_rbps_with_motif_and_knockdown": go & motif & kd,
             "motif_rbps_with_knockdown_not_in_go": (motif & kd) - go}
    for k, v in lists.items():
        write_text(out / f"{k}.txt", "\n".join(sorted(v)) + ("\n" if v else ""))
    s = pd.DataFrame({"list": list(lists), "n": [len(v) for v in lists.values()]})
    s["go_terms"] = ",".join(a.go)
    s["go_retrieved"] = _dt.date.today().isoformat()     # GO annotations change over time
    write_tsv(s, out / "rbp_list_summary.tsv")
    print(s.to_string(index=False))
    print("Review motif_rbps_with_knockdown_not_in_go.txt by hand: GO is incomplete for "
          "splicing regulators, and some well-known ones may only be there.")


if __name__ == "__main__":
    main()
