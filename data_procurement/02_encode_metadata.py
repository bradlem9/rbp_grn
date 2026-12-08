#!/usr/bin/env python
"""Build manifests of ENCODE RBP knockdown RNA-seq (shRNA + CRISPR), their
matched controls, and eCLIP / RBNS files. Nothing large is downloaded here.

Outputs (in --out, default data/encode):
  kd_experiments.tsv   one row per knockdown experiment (rbp, cell line, method, controls)
  kd_files.tsv         transcript quantifications + GRCh38 BAMs for KD and control experiments
  eclip_files.tsv      GRCh38 eCLIP peak BEDs (one preferred file per experiment)
  rbns_files.tsv       RBNS k-mer enrichment tables
  annotation_report.txt  which GENCODE version ENCODE used -> use it in 01_download_reference.sh

Usage: python 02_encode_metadata.py [--cells K562 HepG2] [--out data/encode]
"""
import argparse
from collections import Counter
from pathlib import Path

import pandas as pd

from encode_api import dig, search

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
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------------- knockdowns
    exps = search({"type": "Experiment", "status": "released",
                   "assay_term_name": KD_ASSAYS,
                   "biosample_ontology.term_name": a.cells}, EXP_FIELDS)
    ex = pd.DataFrame([{f: dig(r, f) for f in EXP_FIELDS} for r in exps])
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
    kd[["accession", "rbp", "cell_line", "method", "controls", "is_rbp_target", "lab.title",
        "description"]].to_csv(out / "kd_experiments.tsv", sep="\t", index=False)

    kf = files_frame({"assay_term_name": KD_ASSAYS, "biosample_ontology.term_name": a.cells,
                      "output_type": ["transcript quantifications", "alignments",
                                      "gene quantifications"]})
    keep = set(kd["accession"]) | {c for cs in kd["controls"] for c in cs.split(",") if c}
    kf = kf[kf["experiment"].isin(keep)]
    kf.to_csv(out / "kd_files.tsv", sep="\t", index=False)
    tq = kf[kf["output_type"] == "transcript quantifications"]
    rep = ["ENCODE transcript-quantification annotations (assembly, genome_annotation):",
           tq.groupby(["assembly", "genome_annotation"], dropna=False).size().to_string(), ""]
    missing = sorted(keep - set(tq.loc[tq["assembly"] == "GRCh38", "experiment"]))
    rep.append(f"{len(missing)} KD/control experiments lack GRCh38 transcript quantifications "
               f"(route A will skip them): {missing[:20]}")
    (out / "annotation_report.txt").write_text("\n".join(rep))
    print("\n".join(rep))

    # ---------------------------------------------------------------- eCLIP
    ee = search({"type": "Experiment", "status": "released", "assay_title": "eCLIP",
                 "biosample_ontology.term_name": a.cells}, EXP_FIELDS)
    eex = pd.DataFrame([{f: dig(r, f) for f in EXP_FIELDS} for r in ee])
    ef = files_frame({"assay_title": "eCLIP", "biosample_ontology.term_name": a.cells,
                      "file_format": "bed", "assembly": "GRCh38"})
    if not ef.empty and not eex.empty:
        ef = ef.merge(eex[["accession", "target.label", "biosample_ontology.term_name"]]
                      .rename(columns={"accession": "experiment", "target.label": "rbp",
                                       "biosample_ontology.term_name": "cell_line"}),
                      on="experiment").dropna(subset=["rbp"])
        print("eCLIP BED output types:", Counter(ef["output_type"]).most_common())
        # prefer the replicate-merged (IDR) peak set: the file spanning most bio reps
        ef = (ef.sort_values(["experiment", "n_bio_reps"], ascending=[True, False])
                .drop_duplicates("experiment"))
        ef.to_csv(out / "eclip_files.tsv", sep="\t", index=False)
        print(f"{len(ef)} eCLIP peak files ({ef['rbp'].nunique()} RBPs)")

    # ---------------------------------------------------------------- RBNS
    rx = search({"type": "Experiment", "status": "released",
                 "assay_title": "RNA Bind-n-Seq"}, EXP_FIELDS)
    rxx = pd.DataFrame([{f: dig(r, f) for f in EXP_FIELDS} for r in rx])
    rf = files_frame({"assay_title": "RNA Bind-n-Seq", "output_type": "enrichment"})
    if not rf.empty and not rxx.empty:
        rf = rf.merge(rxx[["accession", "target.label"]]
                      .rename(columns={"accession": "experiment", "target.label": "rbp"}),
                      on="experiment").dropna(subset=["rbp"])
        name = rf["submitted_file_name"].fillna("") + " " + rf["aliases"].astype(str)
        rf["k"] = name.str.extract(r"(\d)mers")[0]
        rf.to_csv(out / "rbns_files.tsv", sep="\t", index=False)
        print(f"{len(rf)} RBNS enrichment files ({rf['rbp'].nunique()} RBPs); k values "
              f"{Counter(rf['k']).most_common()}")


if __name__ == "__main__":
    main()
