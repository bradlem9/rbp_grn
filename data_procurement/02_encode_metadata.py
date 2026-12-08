#!/usr/bin/env python
"""Build manifests of ENCODE RBP knockdown RNA-seq (shRNA + CRISPR), their
matched controls, and eCLIP / RBNS files. Nothing large is downloaded here.

Outputs (in --out, default data/encode):
  kd_experiments.tsv   one row per knockdown experiment (rbp, cell line, method, controls)
  kd_files.tsv         transcript quantifications + GRCh38 BAMs for KD and control experiments
  eclip_files.tsv      GRCh38 eCLIP peak BEDs (one preferred file per experiment)
  rbns_files.tsv       RBNS k-mer enrichment tables
  annotation_report.txt  which GENCODE version ENCODE used -> use it in 01_download_reference.sh
  download_sizes.tsv   exact totals (from ENCODE file_size metadata) of what later steps
                       would download, per category, for checking against approvals
                       (docs/datasets.md) before any large download

Usage: python 02_encode_metadata.py [--cells K562 HepG2] [--out data/encode]
"""
import argparse
from collections import Counter
from pathlib import Path

import pandas as pd

from encode_api import dig, search
from edgeprior.runlog import log_filter, require_nonempty, run_log, write_text, write_tsv

KD_ASSAYS = ["shRNA knockdown followed by RNA-seq",
             "CRISPR genome editing followed by RNA-seq"]
EXP_FIELDS = ["accession", "assay_title", "assay_term_name", "target.label",
              "target.investigated_as", "biosample_ontology.term_name",
              "possible_controls.accession", "lab.title", "status", "description"]
FILE_FIELDS = ["accession", "href", "dataset", "output_type", "file_format", "file_type",
               "assembly", "genome_annotation", "biological_replicates", "technical_replicates",
               "md5sum", "file_size", "status", "run_type", "read_length",
               "submitted_file_name", "aliases", "mapped_read_length"]


def files_frame(params):
    rows = search({"type": "File", "status": "released", **params}, FILE_FIELDS)
    df = pd.DataFrame([{f: dig(r, f) for f in FILE_FIELDS} for r in rows])
    if df.empty:
        return df
    df["experiment"] = df["dataset"].str.extract(r"/experiments/(ENCSR\w+)/")
    df["bio_reps"] = df["biological_replicates"].map(
        lambda x: ",".join(map(str, sorted(x))) if isinstance(x, list) else "")
    df["n_bio_reps"] = df["biological_replicates"].map(lambda x: len(x) if isinstance(x, list) else 0)
    return df.drop(columns=["biological_replicates", "technical_replicates"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", nargs="+", default=["K562", "HepG2"])
    ap.add_argument("--out", default="data/encode")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("02_encode_metadata", a, log_dir=a.log_dir):
        build(a)


def size_row(df, category, note=""):
    sz = pd.to_numeric(df["file_size"], errors="coerce") if len(df) else pd.Series(dtype=float)
    return {"category": category, "n_files": len(df), "n_missing_size": int(sz.isna().sum()),
            "total_bytes": int(sz.sum()), "total_gb": round(sz.sum() / 1e9, 2), "note": note}


def build(a):
    out = Path(a.out)

    # ---------------------------------------------------------------- knockdowns
    exps = search({"type": "Experiment", "status": "released",
                   "assay_term_name": KD_ASSAYS,
                   "biosample_ontology.term_name": a.cells}, EXP_FIELDS)
    ex = require_nonempty(pd.DataFrame([{f: dig(r, f) for f in EXP_FIELDS} for r in exps]),
                          "ENCODE knockdown experiment search")
    print("assay titles found:", Counter(ex["assay_title"]).most_common())
    ex["rbp"] = ex["target.label"]
    ex["is_control"] = ex["rbp"].isna()
    inv = ex["target.investigated_as"].map(lambda x: x if isinstance(x, list) else [])
    ex["is_rbp_target"] = inv.map(lambda x: "RNA binding protein" in x)
    ex["controls"] = ex["possible_controls.accession"].map(
        lambda x: ",".join(c for c in x if c) if isinstance(x, list) else "")
    ex["method"] = ex["assay_term_name"].map(lambda s: "shRNA" if "shRNA" in s else "CRISPR")
    ex["cell_line"] = ex["biosample_ontology.term_name"]
    kd = ex[~ex["is_control"]].copy()
    n_no_ctrl = (kd["controls"] == "").sum()
    print(f"{len(kd)} knockdown experiments ({kd['rbp'].nunique()} targets, "
          f"{kd['is_rbp_target'].sum()} annotated as RNA binding protein); "
          f"{n_no_ctrl} without a listed control")
    print(f"{int(ex['is_control'].sum())} control experiments (no target)")
    write_tsv(kd[["accession", "rbp", "cell_line", "method", "controls", "is_rbp_target",
                  "lab.title", "description"]], out / "kd_experiments.tsv")

    kf = files_frame({"assay_term_name": KD_ASSAYS, "biosample_ontology.term_name": a.cells,
                      "output_type": ["transcript quantifications", "alignments",
                                      "gene quantifications"]})
    keep = set(kd["accession"]) | {c for cs in kd["controls"] for c in cs.split(",") if c}
    n0 = len(require_nonempty(kf, "ENCODE knockdown file search"))
    kf = kf[kf["experiment"].isin(keep)]
    log_filter("02", "knockdown files belonging to listed knockdowns or their controls",
               n0, len(kf))
    write_tsv(kf, out / "kd_files.tsv")
    tq = kf[kf["output_type"] == "transcript quantifications"]
    rep = ["ENCODE transcript-quantification annotations (assembly, genome_annotation):",
           tq.groupby(["assembly", "genome_annotation"], dropna=False).size().to_string(), ""]
    missing = sorted(keep - set(tq.loc[tq["assembly"] == "GRCh38", "experiment"]))
    rep.append(f"{len(missing)} KD/control experiments lack GRCh38 transcript quantifications "
               f"(route A will skip them): {missing[:20]}")
    write_text(out / "annotation_report.txt", "\n".join(rep) + "\n")
    print("\n".join(rep))
    sizes = [size_row(tq[tq["assembly"] == "GRCh38"],
                      "route A: transcript quantifications, GRCh38 (all annotation releases)",
                      "approved 2026-12-05"),
             size_row(kf[(kf["output_type"] == "alignments") & (kf["assembly"] == "GRCh38")],
                      "route B: BAM alignments, GRCh38", "NOT approved")]

    # ---------------------------------------------------------------- eCLIP
    ee = search({"type": "Experiment", "status": "released", "assay_title": "eCLIP",
                 "biosample_ontology.term_name": a.cells}, EXP_FIELDS)
    eex = pd.DataFrame([{f: dig(r, f) for f in EXP_FIELDS} for r in ee])
    ef = files_frame({"assay_title": "eCLIP", "biosample_ontology.term_name": a.cells,
                      "file_format": "bed", "assembly": "GRCh38"})
    if not ef.empty and not eex.empty:
        n_files = len(ef)
        ef = ef.merge(eex[["accession", "target.label", "biosample_ontology.term_name"]]
                      .rename(columns={"accession": "experiment", "target.label": "rbp",
                                       "biosample_ontology.term_name": "cell_line"}),
                      on="experiment")
        log_filter("02", "eCLIP BED files from a released eCLIP experiment", n_files, len(ef))
        n0 = len(ef)
        ef = ef.dropna(subset=["rbp"])
        log_filter("02", "eCLIP BED files with a target RBP", n0, len(ef))
        print("eCLIP BED output types:", Counter(ef["output_type"]).most_common())
        # prefer the replicate-merged (IDR) peak set: the file spanning most bio reps
        ef = (ef.sort_values(["experiment", "n_bio_reps"], ascending=[True, False])
                .drop_duplicates("experiment"))
        write_tsv(ef, out / "eclip_files.tsv")
        print(f"{len(ef)} eCLIP peak files ({ef['rbp'].nunique()} RBPs)")
        sizes.append(size_row(ef, "eCLIP peak BEDs, GRCh38 (one per experiment)", "small"))
    else:
        print("WARNING no eCLIP experiments or BED files found; eclip_files.tsv not written")

    # ---------------------------------------------------------------- RBNS
    rx = search({"type": "Experiment", "status": "released",
                 "assay_title": "RNA Bind-n-Seq"}, EXP_FIELDS)
    rxx = pd.DataFrame([{f: dig(r, f) for f in EXP_FIELDS} for r in rx])
    rf = files_frame({"assay_title": "RNA Bind-n-Seq", "output_type": "enrichment"})
    if not rf.empty and not rxx.empty:
        n_files = len(rf)
        rf = rf.merge(rxx[["accession", "target.label"]]
                      .rename(columns={"accession": "experiment", "target.label": "rbp"}),
                      on="experiment")
        log_filter("02", "RBNS files from a released RBNS experiment", n_files, len(rf))
        n0 = len(rf)
        rf = rf.dropna(subset=["rbp"])
        log_filter("02", "RBNS enrichment files with a target RBP", n0, len(rf))
        name = rf["submitted_file_name"].fillna("") + " " + rf["aliases"].astype(str)
        rf["k"] = name.str.extract(r"(\d)mers")[0]
        write_tsv(rf, out / "rbns_files.tsv")
        print(f"{len(rf)} RBNS enrichment files ({rf['rbp'].nunique()} RBPs); k values "
              f"{Counter(rf['k']).most_common()}")
        sizes.append(size_row(rf, "RBNS enrichment tables (all k)", "small"))
    else:
        print("WARNING no RBNS experiments or enrichment files found; rbns_files.tsv not written")

    sz = pd.DataFrame(sizes)
    write_tsv(sz, out / "download_sizes.tsv")
    print("download sizes (from ENCODE metadata):")
    print(sz[["category", "n_files", "total_gb", "n_missing_size", "note"]].to_string(index=False))


if __name__ == "__main__":
    main()
