#!/usr/bin/env python
"""Isoform usage for YOUR study data (regulon activity and, later, the GRNBoost2
RBP layer). Quantify with Salmon against the transcriptome of the SAME GENCODE
release used for the events (e.g. gencode.v29.transcripts.fa with --gencode), so
isoform ids match isoform_events.tsv.

  # UNVERIFIED: Salmon flags written from memory; the Nextflow pipeline will run Salmon
  # from a pinned container with flags checked against its --help.
  salmon index -t gencode.v29.transcripts.fa.gz -i idx --gencode   # add decoys ideally
  salmon quant -i idx -l A -1 R1.fq.gz -2 R2.fq.gz -p 8 --validateMappings \
       --numGibbsSamples 20 -o quant/<sample>                       # Gibbs: Component 5

Sample identity comes only from --samplesheet (TSV): a `sample` column, plus `quant_dir`
(Salmon output directory per sample) unless --matrix is given. Sample IDs are never taken
from directory names or file order.

Single-cell (full-length or long-read only; see Component 7): aggregate counts to
metacells/pseudobulk first and pass the resulting isoforms x metacells TPM matrix with
--matrix; the samplesheet then lists the matrix's column names.

Filters (D23): keep isoforms of genes whose mean gene TPM is at least --min-gene-tpm, in
genes with at least two expressed isoforms. An isoform counts as expressed when its mean
    ap.add_argument("--min-var", type=float, default=0.0,
                    help="drop near-constant usage; 0 (D23) keeps every isoform")
isoform is dropped for low or near-constant usage: the user chose to keep the full
diversity of low-usage isoforms, and both gates stay available for later runs.

Outputs (data/study): iso_tpm.tsv, usage.tsv (samples x isoforms, filtered),
gene_tpm.tsv, rbp_expr.tsv (gene-level TPM by symbol, for activity_vs_expression)
"""
import argparse
import re
from pathlib import Path

import pandas as pd

from edgeprior.runlog import DataCheckError, check_join, log_filter, run_log, write_tsv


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
    ap.add_argument("--samplesheet", required=True,
                    help="TSV with `sample` (+ `quant_dir` unless --matrix)")
    ap.add_argument("--matrix", help="isoforms x samples TPM TSV (e.g. metacells)")
    ap.add_argument("--min-gene-tpm", type=float, default=1.0,
                    help="gene mean TPM required")
    ap.add_argument("--min-usage", type=float, default=0.0,
                    help="isoform must reach this mean usage to count as expressed")
    ap.add_argument("--min-var", type=float, default=0.0,
                    help="drop isoforms whose usage variance is below this; 0 (D23) keeps all")
    ap.add_argument("--out", default="data/study")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("08_study_usage", a, log_dir=a.log_dir,
                 inputs=[a.gtf, a.samplesheet, a.matrix]):
        build(a)


def read_samplesheet(path, need_quant: bool) -> pd.DataFrame:
    ss = pd.read_csv(path, sep="\t", dtype=str)
    cols = ["sample"] + (["quant_dir"] if need_quant else [])
    missing = [c for c in cols if c not in ss.columns]
    if missing:
        raise DataCheckError(f"samplesheet {path} lacks column(s) {missing}")
    if ss["sample"].isna().any() or ss["sample"].duplicated().any():
        dup = sorted(ss.loc[ss["sample"].duplicated(), "sample"].dropna())
        raise DataCheckError(f"samplesheet {path}: empty or duplicated sample IDs {dup}")
    print(f"[08] samplesheet: {len(ss)} samples")
    return ss


def build(a):
    out = Path(a.out)
    ss = read_samplesheet(a.samplesheet, need_quant=a.matrix is None)
    t2g, g2n = gtf_maps(a.gtf)

    if a.matrix is None:
        cols = {}
        for r in ss.itertuples():
            q = pd.read_csv(Path(r.quant_dir) / "quant.sf", sep="\t", index_col=0)
            cols[r.sample] = q["TPM"]
        tpm = pd.DataFrame(cols)
    else:
        tpm = pd.read_csv(a.matrix, sep="\t", index_col=0)
        extra, absent = set(tpm.columns) - set(ss["sample"]), set(ss["sample"]) - set(tpm.columns)
        if extra or absent:
            raise DataCheckError(f"matrix columns and samplesheet disagree: not in samplesheet "
                                 f"{sorted(extra)[:10]}, not in matrix {sorted(absent)[:10]}")
        tpm = tpm[list(ss["sample"])]
    # GENCODE transcript FASTA headers are "ENST...|ENSG...|..."; keep the transcript ID
    tpm.index = tpm.index.str.split("|").str[0]
    n0 = len(tpm)
    in_gtf = tpm.index.isin(t2g.index)
    check_join(int(in_gtf.sum()), n0, "quantified transcripts found in the GTF")
    tpm = tpm[in_gtf]
    log_filter("08", "quantified transcripts present in the GTF", n0, len(tpm))
    genes = t2g.reindex(tpm.index)
    gene_tpm = tpm.groupby(genes).sum()
    # genes with zero total TPM in a sample have undefined usage there; set to 0
    usage = tpm.div(gene_tpm.reindex(genes).to_numpy()).fillna(0)

    ok_gene = gene_tpm.mean(axis=1) >= a.min_gene_tpm
    # An isoform with zero mean usage is never "expressed", whatever --min-usage is, so
    # that the ">= 2 expressed isoforms" gate still means two isoforms the data support
    # (with --min-usage 0, "usage >= 0" would count every annotated isoform).
    mean_usage = usage.mean(axis=1)
    expr_iso = (mean_usage > 0) & (mean_usage >= a.min_usage)
    n_expr = expr_iso.groupby(genes).sum()
    multi = n_expr[n_expr >= 2].index
    in_ok_gene = genes.isin(ok_gene[ok_gene].index)
    in_multi = genes.isin(multi)
    var_ok = usage.var(axis=1) >= a.min_var
    k1 = in_ok_gene
    log_filter("08", f"isoforms of genes with mean TPM >= {a.min_gene_tpm}", len(tpm), int(k1.sum()))
    k2 = k1 & expr_iso
    log_filter("08", f"... expressed (mean usage > 0 and >= {a.min_usage})",
               int(k1.sum()), int(k2.sum()))
    k3 = k2 & in_multi
    log_filter("08", "... in genes with >= 2 such isoforms", int(k2.sum()), int(k3.sum()))
    keep = k3 & var_ok
    log_filter("08", f"... with usage variance >= {a.min_var}", int(k3.sum()), int(keep.sum()))
    print(f"{keep.sum()} isoforms from {genes[keep].nunique()} multi-isoform genes kept "
          f"(of {n0} quantified)")
    write_tsv(tpm.T, out / "iso_tpm.tsv", index=True)
    write_tsv(usage.loc[keep].T, out / "usage.tsv", index=True)
    write_tsv(gene_tpm.T, out / "gene_tpm.tsv", index=True)
    sym = gene_tpm.copy()
    sym.index = g2n.reindex(sym.index).fillna(pd.Series(sym.index, index=sym.index))
    n_dup = int(sym.index.duplicated().sum())
    if n_dup:
        print(f"[08] {n_dup} genes share a symbol with another gene; summed in rbp_expr.tsv")
    write_tsv(sym.groupby(level=0).sum().T, out / "rbp_expr.tsv", index=True)
    print(f"wrote {out}/usage.tsv, iso_tpm.tsv, gene_tpm.tsv, rbp_expr.tsv")


if __name__ == "__main__":
    main()
