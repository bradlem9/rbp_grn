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
import io
from pathlib import Path

import pandas as pd
import requests

QUICKGO = "https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch"


def go_symbols(go_ids):
    params = {"goId": ",".join(go_ids), "goUsage": "descendants", "taxonId": "9606",
              "geneProductType": "protein", "downloadLimit": "100000"}
    r = requests.get(QUICKGO, params=params, headers={"Accept": "text/tsv"}, timeout=300)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text), sep="\t")
    col = [c for c in df.columns if c.upper() == "SYMBOL"][0]
    return set(df[col].dropna().astype(str))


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
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    go = go_symbols(a.go)
    motif = set().union(*[meme_rbps(m) for m in a.meme if Path(m).exists()])
    kd = set(pd.read_csv(a.kd, sep="\t")["rbp"]) if Path(a.kd).exists() else set()
    lists = {"go_splicing_regulators": go,
             "splicing_rbps_with_motif": go & motif,
             "splicing_rbps_with_knockdown": go & kd,
             "splicing_rbps_with_motif_and_knockdown": go & motif & kd,
             "motif_rbps_with_knockdown_not_in_go": (motif & kd) - go}
    for k, v in lists.items():
        (out / f"{k}.txt").write_text("\n".join(sorted(v)) + "\n")
    s = pd.DataFrame({"list": list(lists), "n": [len(v) for v in lists.values()]})
    s.to_csv(out / "rbp_list_summary.tsv", sep="\t", index=False)
    print(s.to_string(index=False))
    print("Review motif_rbps_with_knockdown_not_in_go.txt by hand: GO is incomplete for "
          "splicing regulators, and some well-known ones may only be there.")


if __name__ == "__main__":
    main()
