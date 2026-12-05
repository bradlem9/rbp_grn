#!/usr/bin/env python
"""Isoform usage for YOUR study data (regulon activity and, later, the GRNBoost2
RBP layer). Quantify with Salmon against the transcriptome of the SAME GENCODE
release used for the events (e.g. gencode.v29.transcripts.fa with --gencode), so
isoform ids match isoform_events.tsv.

  salmon index -t gencode.v29.transcripts.fa.gz -i idx --gencode   # add decoys ideally
  salmon quant -i idx -l A -1 R1.fq.gz -2 R2.fq.gz -p 8 --validateMappings \
       --numGibbsSamples 20 -o quant/<sample>                       # Gibbs: Component 5

Single-cell (full-length or long-read only; see Component 7): aggregate counts to
metacells/pseudobulk first and pass the resulting isoform x metacell TPM matrix
with --matrix instead of --quant-dirs.

Outputs (data/study): iso_tpm.tsv, usage.tsv (samples x isoforms, filtered),
gene_tpm.tsv, rbp_expr.tsv (gene-level TPM by symbol, for activity_vs_expression)
"""
import argparse
import re
from pathlib import Path

import pandas as pd


def gtf_maps(gtf):
    t2g, g2n = {}, {}
    with open(gtf) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 9)
            if len(f) < 9 or f[2] != "transcript":
                continue
            tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            gn = re.search(r'gene_name "([^"]+)"', f[8])
            t2g[tid] = gid
            if gn:
                g2n[gid] = gn.group(1)
    return pd.Series(t2g), pd.Series(g2n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--quant-dirs", nargs="+", help="salmon output dirs (sample = dir name)")
    g.add_argument("--matrix", help="isoforms x samples TPM TSV (e.g. metacells)")
    ap.add_argument("--min-gene-tpm", type=float, default=1.0,
                    help="gene mean TPM required")
    ap.add_argument("--min-usage", type=float, default=0.05,
                    help="isoform must reach this mean usage to count as expressed")
    ap.add_argument("--min-var", type=float, default=1e-4, help="drop near-constant usage")
    ap.add_argument("--out", default="data/study")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t2g, g2n = gtf_maps(a.gtf)

    if a.quant_dirs:
        cols = {}
        for d in a.quant_dirs:
            q = pd.read_csv(Path(d) / "quant.sf", sep="\t", index_col=0)
            cols[Path(d).name] = q["TPM"]
        tpm = pd.DataFrame(cols)
    else:
        tpm = pd.read_csv(a.matrix, sep="\t", index_col=0)
    tpm.index = tpm.index.str.split("|").str[0]
    tpm = tpm[tpm.index.isin(t2g.index)]
    genes = t2g.reindex(tpm.index)
    gene_tpm = tpm.groupby(genes).sum()
    usage = tpm.div(gene_tpm.reindex(genes).to_numpy()).fillna(0)

    ok_gene = gene_tpm.mean(axis=1) >= a.min_gene_tpm
    expr_iso = usage.mean(axis=1) >= a.min_usage
    n_expr = expr_iso.groupby(genes).sum()
    multi = n_expr[n_expr >= 2].index
    keep = expr_iso & genes.isin(ok_gene[ok_gene].index) & genes.isin(multi) \
        & (usage.var(axis=1) >= a.min_var)
    print(f"{keep.sum()} isoforms from {genes[keep].nunique()} multi-isoform genes kept "
          f"(of {len(tpm)} quantified)")
    tpm.T.to_csv(out / "iso_tpm.tsv", sep="\t")
    usage.loc[keep].T.to_csv(out / "usage.tsv", sep="\t")
    gene_tpm.T.to_csv(out / "gene_tpm.tsv", sep="\t")
    sym = gene_tpm.copy()
    sym.index = g2n.reindex(sym.index).fillna(pd.Series(sym.index, index=sym.index))
    sym.groupby(level=0).sum().T.to_csv(out / "rbp_expr.tsv", sep="\t")
    print(f"wrote {out}/usage.tsv, iso_tpm.tsv, gene_tpm.tsv, rbp_expr.tsv")


if __name__ == "__main__":
    main()
