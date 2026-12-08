#!/usr/bin/env python
"""Final splicing-regulator list from Van Nostrand et al. 2020 (Nature 583:711),
Supplementary Data 1, combined with the GO draft from 07_splicing_rbps.py.

The sheet has a two-row header: row 1 holds the groups (Functions, Localization,
Domains, Experiments) as merged cells, row 2 the sub-columns (e.g. "Splicing
regulation", "Spliceosome", "RNAseq K562"). Values are 0/1 flags.

Symbols are reconciled through the Ensembl GeneID: the paper, ENCODE, RNAcompete and
RBNS motif files can use different symbols for the same gene (e.g. AARS vs AARS1), and
`edgeprior featurize --rbps` matches on the motif files' names. Each RBP in the final
list is therefore written under the name its motif file uses.

Default rule:
    (VN "Splicing regulation" OR GO splicing regulator)
    AND has a motif (RNAcompete or RBNS)
    AND NOT core spliceosome only (flagged Spliceosome but not Splicing regulation)
Use --keep-spliceosome to keep core components, --require-knockdown to keep only RBPs
with ENCODE knockdowns, --no-go to use the paper's annotation alone.

Outputs (data/rbp_lists):
  vannostrand_sd1_parsed.tsv     the sheet with flattened "Group:Sub-column" headers
  rbp_regulator_table.tsv        one row per candidate with every criterion + reason
  splicing_rbps_final.txt        names to pass to `edgeprior featurize --rbps`
Usage:
  python data_procurement/07b_vannostrand_regulators.py \
      --xlsx Supplementary_Data_1.xlsx --gtf data/reference/gencode.v29.annotation.gtf
"""
import argparse
import re
from pathlib import Path

import pandas as pd

from edgeprior.runlog import DataCheckError, check_join, log_filter, run_log, write_text, write_tsv


def read_sd1(path, sheet=0) -> pd.DataFrame:
    raw = pd.read_excel(path, sheet_name=sheet, header=None)
    top = raw.iloc[0].ffill()              # merged group cells -> forward fill
    sub = raw.iloc[1]
    names = []
    for t, s in zip(top, sub):
        t = str(t).strip()
        names.append(f"{t}:{str(s).strip()}" if pd.notna(s) else t)
    df = raw.iloc[2:].copy()
    df.columns = names
    n0 = len(df)
    df = df.dropna(subset=["RBP name"]).reset_index(drop=True)
    log_filter("07b", "Supplementary Data 1 rows with an RBP name", n0, len(df))
    flag_cols = [c for c in df.columns if ":" in c]
    df[flag_cols] = df[flag_cols].apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
    df["GeneID"] = df["GeneID"].astype(str).str.split(".").str[0]
    df["RBP name"] = df["RBP name"].astype(str).str.strip()
    return df


def gtf_gene_names(gtf) -> dict:
    out = {}
    with open(gtf) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 9)
            if len(f) < 9 or f[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1).split(".")[0]
            gn = re.search(r'gene_name "([^"]+)"', f[8])
            if gn:
                out[gid] = gn.group(1)
    return out


def meme_rbps(paths) -> set:
    names = set()
    for p in paths:
        if not Path(p).exists():
            continue
        for ln in Path(p).read_text().splitlines():
            if ln.startswith("MOTIF"):
                parts = ln.split()
                names.add(parts[2] if len(parts) > 2 else parts[1].split("_")[0])
    return names


def read_set(p) -> set:
    return set(Path(p).read_text().split()) if p and Path(p).exists() else set()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", required=True)
    ap.add_argument("--sheet", default=0)
    ap.add_argument("--gtf", help="GENCODE GTF used everywhere else (symbol reconciliation)")
    ap.add_argument("--meme", nargs="*", default=["data/motifs/rnacompete_human.meme",
                                                  "data/motifs/rbns.meme"])
    ap.add_argument("--go-list", default="data/rbp_lists/go_splicing_regulators.txt")
    ap.add_argument("--kd", default="data/encode/kd_experiments.tsv")
    ap.add_argument("--keep-spliceosome", action="store_true")
    ap.add_argument("--require-knockdown", action="store_true")
    ap.add_argument("--no-go", action="store_true")
    ap.add_argument("--out", default="data/rbp_lists")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("07b_vannostrand_regulators", a, log_dir=a.log_dir,
                 inputs=[a.xlsx, a.gtf, a.go_list, a.kd] + list(a.meme)):
        build(a)


def build(a):
    out = Path(a.out)
    sd1 = read_sd1(a.xlsx, int(a.sheet) if str(a.sheet).isdigit() else a.sheet)
    write_tsv(sd1, out / "vannostrand_sd1_parsed.tsv")
    fcols = [c for c in sd1.columns if c.startswith("Functions:")]
    ecols = [c for c in sd1.columns if c.startswith("Experiments:")]
    print(f"{len(sd1)} RBPs; function categories: {[c.split(':', 1)[1] for c in fcols]}")
    sr, sp = "Functions:Splicing regulation", "Functions:Spliceosome"
    for c in (sr, sp):
        if c not in sd1:
            raise DataCheckError(f"column {c!r} not found; available: {fcols}")

    gname = gtf_gene_names(a.gtf) if a.gtf else {}
    if a.gtf:
        # paper Ensembl IDs (version stripped) must resolve in the project GTF for symbol
        # reconciliation to work
        check_join(int(sd1["GeneID"].isin(set(gname)).sum()), len(sd1),
                   "Supplementary Data 1 gene IDs found in the GTF")
    else:
        print("WARNING no --gtf: symbols are not reconciled through gene IDs")
    motif = meme_rbps(a.meme)
    if not motif:
        raise DataCheckError("no motif files found; run 05_motifs.py first")
    if a.no_go:
        go = set()
    elif Path(a.go_list).exists():
        go = read_set(a.go_list)
    else:
        raise DataCheckError(f"{a.go_list} not found; run 07_splicing_rbps.py or pass --no-go")
    if Path(a.kd).exists():
        kd_names = set(pd.read_csv(a.kd, sep="\t")["rbp"])
    else:
        kd_names = set()
        print(f"WARNING {a.kd} not found: has_encode_kd will be False for every RBP")

    vn_ids = set(sd1["GeneID"])
    tab = pd.DataFrame({"rbp_vn": sd1["RBP name"], "gene_id": sd1["GeneID"],
                        "vn_splicing_regulation": sd1[sr], "vn_spliceosome": sd1[sp]})
    for c in ecols:
        tab["exp_" + c.split(":", 1)[1].replace(" ", "_")] = sd1[c].to_numpy()
    # GO regulators not profiled in the paper still get a row (gene id unknown)
    extra = sorted(go - set(tab["rbp_vn"]) - {gname.get(g) for g in vn_ids})
    if extra:
        tab = pd.concat([tab, pd.DataFrame({"rbp_vn": [None] * len(extra), "gene_id": None,
                                            "go_only_symbol": extra})], ignore_index=True)
    tab["rbp_gencode"] = tab["gene_id"].map(gname)
    if "go_only_symbol" not in tab:
        tab["go_only_symbol"] = None

    def names(row):
        return {n for n in (row["rbp_vn"], row["rbp_gencode"], row["go_only_symbol"])
                if isinstance(n, str) and n}

    def pick(row, pool):
        hits = sorted(names(row) & pool)
        return hits[0] if hits else None

    tab["motif_name"] = tab.apply(lambda r: pick(r, motif), axis=1)
    tab["has_motif"] = tab["motif_name"].notna()
    tab["in_go"] = tab.apply(lambda r: bool(names(r) & go), axis=1)
    tab["has_encode_kd"] = tab.apply(lambda r: bool(names(r) & kd_names), axis=1)
    for c in ("vn_splicing_regulation", "vn_spliceosome"):
        tab[c] = tab[c].fillna(0).astype(int)
    tab["symbol_mismatch"] = (tab["rbp_vn"].notna() & tab["rbp_gencode"].notna()
                              & (tab["rbp_vn"] != tab["rbp_gencode"]))

    regulator = (tab["vn_splicing_regulation"] == 1) | tab["in_go"]
    core_only = (tab["vn_spliceosome"] == 1) & (tab["vn_splicing_regulation"] == 0)

    def reason(r, reg, core):
        if not reg:
            return "not annotated as splicing regulator"
        if core and not a.keep_spliceosome:
            return "core spliceosome only"
        if not r["has_motif"]:
            return "no motif (sequence specificity unknown)"
        if a.require_knockdown and not r["has_encode_kd"]:
            return "no ENCODE knockdown"
        return "included"

    tab["decision"] = [reason(r, g, c) for (_, r), g, c in zip(tab.iterrows(), regulator, core_only)]
    tab["source"] = (tab["vn_splicing_regulation"].map({1: "VN"}).fillna("")
                     + tab["in_go"].map({True: "+GO"}).fillna("")).str.strip("+")
    write_tsv(tab, out / "rbp_regulator_table.tsv")
    final = sorted(tab.loc[tab["decision"] == "included", "motif_name"].unique())
    if not final:
        raise DataCheckError("no RBP passed the regulator rule; see rbp_regulator_table.tsv")
    write_text(out / "splicing_rbps_final.txt", "\n".join(final) + "\n")

    print("\nDecision counts:")
    print(tab["decision"].value_counts().to_string())
    inc = tab[tab["decision"] == "included"]
    print(f"\nIncluded by source: {inc['source'].value_counts().to_dict()}; "
          f"with ENCODE knockdown: {int(inc['has_encode_kd'].sum())}/{len(inc)}")
    mm = tab[tab["symbol_mismatch"]]
    if len(mm):
        print(f"{len(mm)} paper symbols differ from the GTF's (reconciled via GeneID), e.g. "
              + ", ".join(f"{a}->{b}" for a, b in mm[["rbp_vn", "rbp_gencode"]].head(5).values))
    print(f"\nwrote {out/'splicing_rbps_final.txt'} ({len(final)} RBPs, motif-file names)")


if __name__ == "__main__":
    main()
