#!/usr/bin/env python
"""Build the study RNA-seq samplesheet: choose samples and list their FASTQ files.

    09_study_samplesheet.py --runs assets/GSE141910_runs.tsv --out <samplesheet.csv>
        [--case-etiologies E ...] [--control-etiology E] [--n-per-group 6]
        [--stratify-by sex] [--seed 20261208] [--log-dir logs]

Input: one row per sequencing run, with the columns of ENA's read_run file report
(run_accession, sample_alias, library_layout, fastq_ftp, fastq_bytes, fastq_md5; the two
mates of a paired run are separated by ';') plus the GEO sample characteristics etiology,
sex, age and race. assets/GSE141910_runs.tsv holds this for GSE141910 (SRP237337);
docs/datasets.md records where it came from.

Selection (docs/decisions.md D29): rows without an etiology (GEO samples that are still
private) are dropped and counted. Each group is "case" (any of --case-etiologies) or
"control" (--control-etiology). From each group, --n-per-group samples are drawn at random
with --seed, split as evenly as possible across the levels of --stratify-by so that the
comparison is not confounded by it. --n-per-group 0 keeps every sample of both groups.

Output: one row per sample (sample identity is the GEO sample accession), with both
FASTQ URLs (HTTPS on ENA), their sizes and MD5s, group, etiology and covariates.
Strandedness is not in the metadata: the pipeline detects it with Salmon (-l A) and
records it, so the column is "auto".
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from edgeprior.runlog import DataCheckError, atomic_path, log_filter, run_log  # noqa: E402

DEFAULT_CASES = ["Dilated cardiomyopathy (DCM)", "Hypertrophic cardiomyopathy (HCM)",
                 "Peripartum cardiomyopathy (PPCM)"]
DEFAULT_CONTROL = "Non-Failing Donor"
REQUIRED = ["run_accession", "sample_alias", "library_layout", "fastq_ftp", "fastq_bytes",
            "fastq_md5", "etiology"]
# ENA serves its FASTQ tree over HTTPS at the same path as fastq_ftp.
# UNVERIFIED: ftp.sra.ebi.ac.uk is not reachable from the cloud session where this was
# written; the first pipeline download confirms it (a wrong URL fails FETCH_FASTQ).
HTTPS = "https://"


def _split_pair(value: str, what: str, run: str) -> list[str]:
    parts = [p for p in str(value).split(";") if p]
    if len(parts) != 2:
        raise DataCheckError(f"{run}: expected 2 {what} values (paired run), got {value!r}")
    return parts


def fastq_columns(row: pd.Series) -> dict:
    run = row["run_accession"]
    urls = _split_pair(row["fastq_ftp"], "fastq_ftp", run)
    sizes = _split_pair(row["fastq_bytes"], "fastq_bytes", run)
    md5s = _split_pair(row["fastq_md5"], "fastq_md5", run)
    # mate order comes from the file names (_1 / _2), not from list position
    order = sorted(range(2), key=lambda i: urls[i].rsplit("_", 1)[-1])
    out = {}
    for mate, i in zip((1, 2), order):
        if not urls[i].endswith(f"_{mate}.fastq.gz"):
            raise DataCheckError(f"{run}: cannot tell mate {mate} from {urls}")
        if len(md5s[i]) != 32:
            raise DataCheckError(f"{run}: bad MD5 {md5s[i]!r}")
        out[f"fastq_{mate}"] = HTTPS + urls[i].removeprefix("ftp://").removeprefix(HTTPS)
        out[f"bytes_{mate}"] = int(sizes[i])
        out[f"md5_{mate}"] = md5s[i]
    return out


def draw(group: pd.DataFrame, n: int, strat: str | None, rng: np.random.Generator,
         label: str) -> pd.DataFrame:
    """n rows of group, spread evenly over the levels of strat; all rows if n == 0."""
    if n == 0:
        return group
    if len(group) < n:
        raise DataCheckError(f"{label}: {n} samples requested, only {len(group)} available")
    if not strat:
        return group.iloc[np.sort(rng.choice(len(group), n, replace=False))]
    levels = sorted(group[strat].dropna().unique())
    if not levels:
        raise DataCheckError(f"{label}: no values in {strat!r} to stratify by")
    want = {lv: n // len(levels) for lv in levels}
    for lv in levels[: n % len(levels)]:
        want[lv] += 1
    picked = []
    for lv in levels:
        sub = group[group[strat] == lv]
        if len(sub) < want[lv]:
            raise DataCheckError(f"{label}: {want[lv]} samples with {strat}={lv} requested, "
                                 f"only {len(sub)} available")
        picked.append(sub.iloc[np.sort(rng.choice(len(sub), want[lv], replace=False))])
    return pd.concat(picked)


def build(runs: pd.DataFrame, cases: list[str], control: str, n: int, strat: str | None,
          seed: int) -> pd.DataFrame:
    missing = [c for c in REQUIRED if c not in runs.columns]
    if strat and strat not in runs.columns:
        missing.append(strat)
    if missing:
        raise DataCheckError(f"run table lacks column(s) {missing}")
    if runs["run_accession"].duplicated().any():
        raise DataCheckError("duplicate run accessions in the run table")
    if runs["sample_alias"].duplicated().any():
        # several runs per sample would need merging before quantification
        raise DataCheckError("a sample has more than one run; merging runs is not implemented")

    n0 = len(runs)
    runs = runs[runs["etiology"].notna() & (runs["etiology"] != "")]
    log_filter("study_samplesheet", "runs with an etiology", n0, len(runs))
    unknown = sorted(set(cases + [control]) - set(runs["etiology"]))
    if unknown:
        raise DataCheckError(f"etiologies not in the run table: {unknown}; present: "
                             f"{sorted(runs['etiology'].unique())}")
    n1 = len(runs)
    runs = runs[runs["library_layout"].str.upper() == "PAIRED"]
    log_filter("study_samplesheet", "paired-end runs", n1, len(runs))

    rng = np.random.default_rng(seed)
    case_rows = draw(runs[runs["etiology"].isin(cases)], n, strat, rng, "case")
    ctrl_rows = draw(runs[runs["etiology"] == control], n, strat, rng, "control")
    log_filter("study_samplesheet", "case samples selected",
               int(runs["etiology"].isin(cases).sum()), len(case_rows))
    log_filter("study_samplesheet", "control samples selected",
               int((runs["etiology"] == control).sum()), len(ctrl_rows))

    rows = []
    for grp, sel in (("case", case_rows), ("control", ctrl_rows)):
        for _, r in sel.iterrows():
            rows.append({"sample": r["sample_alias"], "run": r["run_accession"],
                         "group": grp, "etiology": r["etiology"],
                         "sex": r.get("sex", ""), "age": r.get("age", ""),
                         "race": r.get("race", ""), "strandedness": "auto",
                         **fastq_columns(r)})
    out = pd.DataFrame(rows).sort_values(["group", "sample"]).reset_index(drop=True)
    if out.empty:
        raise DataCheckError("no samples selected")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="samplesheet CSV")
    ap.add_argument("--case-etiologies", nargs="+", default=DEFAULT_CASES)
    ap.add_argument("--control-etiology", default=DEFAULT_CONTROL)
    ap.add_argument("--n-per-group", type=int, default=6, help="0 = every sample")
    ap.add_argument("--stratify-by", default="sex", help="'' to draw without strata")
    ap.add_argument("--seed", type=int, default=20261208)
    ap.add_argument("--log-dir", type=Path, default=Path("logs"))
    a = ap.parse_args(argv)
    if a.n_per_group < 0:
        ap.error("--n-per-group must be >= 0")
    with run_log("09_study_samplesheet", args=vars(a), inputs=[a.runs], log_dir=a.log_dir):
        runs = pd.read_csv(a.runs, sep="\t", dtype=str, keep_default_na=False,
                           na_values=[""])
        sheet = build(runs, a.case_etiologies, a.control_etiology, a.n_per_group,
                      a.stratify_by or None, a.seed)
        for grp, sub in sheet.groupby("group"):
            print(f"{grp}: {len(sub)} samples; etiology {sub['etiology'].value_counts().to_dict()}"
                  f"; sex {sub['sex'].value_counts().to_dict()}")
        total = int(sheet["bytes_1"].sum() + sheet["bytes_2"].sum())
        print(f"FASTQ to download: {total} bytes ({total / 1e9:.1f} GB)")
        with atomic_path(a.out) as tmp:
            sheet.to_csv(tmp, index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
