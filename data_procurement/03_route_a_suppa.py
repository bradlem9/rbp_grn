#!/usr/bin/env python
"""Route A: ENCODE's own RSEM transcript quantifications -> SUPPA2 dPSI per knockdown.
Downloads only the transcript-quantification TSVs (sizes in data/encode/download_sizes.tsv
from 02_encode_metadata.py). Heavy: run inside a Slurm job, not on a login node.

Every experiment is processed uniformly on ONE annotation: the GENCODE release ENCODE
quantified with (data/encode/annotation_report.txt; docs/decisions.md D2). The same GTF must
be used for event generation here and for the study data later.

Outputs:
  <out>/events.ioe, events_<type>.ioe          SUPPA2 events (Component 2 input)
  <out>/tpm/*.tpm, psi/*.psi                   per-condition tables (controls cached)
  <out>/dpsi/<ENCSR>/<ENCSR>.dpsi              knockdown vs its matched controls
  <labels-dir>/experiments.tsv                 ready for `python -m edgeprior labels`

Every output appears only once complete: SUPPA2 writes into a temporary name or directory
that is renamed on success, so the resume-by-existence logic never reuses a partial file.
A failed diffSplice job fails the run (after the other jobs finish), instead of silently
dropping that knockdown.

Usage:
  python 03_route_a_suppa.py --gtf <GENCODE GTF> --annotation V29 --threads 8
  python 03_route_a_suppa.py --download-only --annotation V29 --tq-dir <dir>
      (fetch the quantifications only, e.g. as a separate Slurm job; no GTF needed)
  python 03_route_a_suppa.py --prepare-only --ioe-files <events_*.ioe> --gtf <GTF>
      --annotation V29 --tq-dir <dir> --out <dir>
      (pipeline mode, ROUTE_A_PREPARE: merge SUPPA2 event files into events.ioe, write
      one tpm/<condition>.tpm per knockdown and per control set, plan.tsv (experiment,
      knockdown condition, control condition) and experiments_partial.tsv (as
      experiments.tsv, with path dpsi/<ENCSR>.dpsi). No download and no SUPPA2 run:
      the pipeline runs psiPerEvent and diffSplice as separate tasks.)
SUPPA2 comes from bioconda in the pixi environment (suppa.py on PATH).
(-gc is not used: edgeprior applies BH across events itself; docs/decisions.md D11.)
"""
import argparse
import os
import re
import shlex
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from encode_api import download
from edgeprior.runlog import (DataCheckError, atomic_path, check_join, log_filter,
                              require_nonempty, run_log, write_tsv)

SUPPA = [shutil.which("suppa.py") or "suppa.py"]


def run(cmd, expect: Path):
    """Run a SUPPA2 command and require its expected output to exist and be non-empty:
    SUPPA2 does not reliably exit non-zero when it fails."""
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"exit {r.returncode}: {shlex.join(map(str, cmd))}\n"
                           f"{r.stderr[-2000:]}")
    if not expect.exists() or expect.stat().st_size == 0:
        raise RuntimeError(f"no output {expect} from: {shlex.join(map(str, cmd))}\n"
                           f"stdout tail: {r.stdout[-1000:]}\nstderr tail: {r.stderr[-1000:]}")
    return r


def gene_ids_by_name(gtf: Path) -> dict:
    m = {}
    with open(gtf) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 9)
            if len(f) < 9 or f[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            gn = re.search(r'gene_name "([^"]+)"', f[8])
            if gn:
                m.setdefault(gn.group(1), []).append(gid)
    return m


def write_suppa_tpm(df: pd.DataFrame, path: Path):
    """SUPPA format: header = sample names only; rows = transcript_id + values."""
    with atomic_path(path) as tmp:
        with open(tmp, "w") as fh:
            fh.write("\t".join(df.columns) + "\n")
            df.to_csv(fh, sep="\t", header=False, float_format="%.4f")


def generate_events(gtf: str, out: Path) -> Path:
    """SUPPA2 generateEvents into a temporary directory; the per-type files and the merged
    events.ioe are moved into place only when all of them are written."""
    ioe = out / "events.ioe"
    if ioe.exists():
        print(f"events: reusing {ioe}")
        return ioe
    tmp = out / f".events.tmp{os.getpid()}"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    try:
        run(SUPPA + ["generateEvents", "-i", gtf, "-o", str(tmp / "events"), "-f", "ioe",
                     "-e", "SE", "SS", "MX", "RI", "FL"], expect=tmp / "events_SE_strict.ioe")
    except BaseException:
        shutil.rmtree(tmp)
        raise
    parts = sorted(tmp.glob("events_*.ioe"))
    frames = [pd.read_csv(p, sep="\t") for p in parts]
    for p, f in zip(parts, frames):
        print(f"  {p.name}: {len(f)} events")
    merged = require_nonempty(pd.concat(frames), "SUPPA2 event set")
    for p in parts:
        os.replace(p, out / p.name)
    write_tsv(merged, ioe)
    shutil.rmtree(tmp)
    print(f"events: {len(merged)} from {len(parts)} files")
    return ioe


RSEM_COLUMNS = ("transcript_id", "gene_id", "TPM")


def check_rsem_headers(paths) -> None:
    """Fail, listing every offender, if any quantification file lacks the RSEM columns
    this script reads (a kallisto file has target_id/tpm instead)."""
    bad = []
    for p in paths:
        with open(p) as fh:
            cols = fh.readline().rstrip("\n").split("\t")
        if not all(c in cols for c in RSEM_COLUMNS):
            bad.append(f"{Path(p).name} ({', '.join(cols[:3])}, ...)")
    if bad:
        raise DataCheckError(f"{len(bad)} of {len(paths)} quantification files are not RSEM "
                             f"(need columns {', '.join(RSEM_COLUMNS)}): {bad[:10]}")
    print(f"[check] {len(paths)} quantification files have the RSEM columns")


def merge_events(files, out: Path) -> Path:
    """Merge SUPPA2 generateEvents per-type files (pipeline mode) into <out>/events.ioe."""
    frames = []
    for p in sorted(files):
        f = pd.read_csv(p, sep="\t")
        print(f"  {Path(p).name}: {len(f)} events")
        frames.append(f)
    merged = require_nonempty(pd.concat(frames), "SUPPA2 event set")
    if merged["event_id"].duplicated().any():
        raise DataCheckError("duplicate event IDs across SUPPA2 event files")
    ioe = out / "events.ioe"
    write_tsv(merged, ioe)
    print(f"events: {len(merged)} from {len(frames)} files")
    return ioe


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", help="GENCODE GTF (required unless --download-only)")
    ap.add_argument("--annotation", default="V29", help="ENCODE genome_annotation to use")
    ap.add_argument("--encode-dir", default="data/encode")
    ap.add_argument("--out", default="data/suppa")
    ap.add_argument("--labels-dir", default="data/labels_input")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tpm-threshold", type=float, default=1.0)
    ap.add_argument("--rbp-targets-only", action="store_true",
                    help="keep only targets annotated 'RNA binding protein' by ENCODE")
    ap.add_argument("--limit", type=int, help="process only N experiments (smoke test)")
    ap.add_argument("--suppa", help='SUPPA command, if not suppa.py on PATH')
    ap.add_argument("--tq-dir", help="where ENCODE quantification TSVs are downloaded "
                    "(default <out>/tq)")
    ap.add_argument("--download-only", action="store_true",
                    help="download the quantifications, then stop")
    ap.add_argument("--prepare-only", action="store_true",
                    help="pipeline mode: write condition TPM tables and the plan, run no SUPPA2")
    ap.add_argument("--ioe-files", nargs="+", type=Path,
                    help="SUPPA2 generateEvents outputs to merge (--prepare-only)")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    if not a.download_only and not a.gtf:
        ap.error("--gtf is required unless --download-only")
    if a.prepare_only and (a.download_only or not a.ioe_files or not a.tq_dir):
        ap.error("--prepare-only needs --ioe-files and --tq-dir, and excludes --download-only")
    global SUPPA
    if a.suppa:
        SUPPA = shlex.split(a.suppa)
    enc = Path(a.encode_dir)
    step = ("03_route_a_download" if a.download_only else
            "03_route_a_prepare" if a.prepare_only else "03_route_a_suppa")
    with run_log(step, a, log_dir=a.log_dir,
                 inputs=[a.gtf, enc / "kd_experiments.tsv", enc / "kd_files.tsv"]):
        build(a, enc, Path(a.out).resolve())


def build(a, enc: Path, out: Path):
    tq_dir = Path(a.tq_dir).resolve() if a.tq_dir else out / "tq"
    tq_dir.mkdir(parents=True, exist_ok=True)
    if not a.download_only:
        for d in (("tpm",) if a.prepare_only else ("tpm", "psi", "dpsi")):
            (out / d).mkdir(parents=True, exist_ok=True)

    kd = pd.read_csv(enc / "kd_experiments.tsv", sep="\t").fillna({"controls": ""})
    n0 = len(kd)
    if a.rbp_targets_only:
        kd = kd[kd["is_rbp_target"]]
        log_filter("03", "knockdowns of targets annotated as RNA binding protein", n0, len(kd))
    n0 = len(kd)
    kd = kd[kd["controls"] != ""]
    log_filter("03", "knockdowns with a listed control", n0, len(kd))
    if a.limit:
        n0 = len(kd)
        kd = kd.head(a.limit)
        log_filter("03", f"knockdowns within --limit {a.limit}", n0, len(kd))
    require_nonempty(kd, "knockdown list")

    files = pd.read_csv(enc / "kd_files.tsv", sep="\t")
    tq = files[(files["output_type"] == "transcript quantifications")
               & (files["assembly"] == "GRCh38") & (files["genome_annotation"] == a.annotation)]
    log_filter("03", f"files that are GRCh38 {a.annotation} transcript quantifications",
               len(files), len(tq))
    # ENCODE's RNA-seq pipeline publishes two "transcript quantifications" per replicate:
    # RSEM (transcript_id, gene_id, ..., TPM) and kallisto (target_id, ..., tpm). Only the
    # submitted file name tells them apart in this metadata (call-rsem_quant/...
    # _rsem.isoforms.results; seen 2026-12-11). Route A uses RSEM, whose columns this code
    # reads; picking one file per replicate by accession took kallisto for about half.
    n0 = len(tq)
    tq = tq[tq["submitted_file_name"].fillna("").str.contains("rsem", case=False)]
    log_filter("03", "RSEM quantification files (kallisto files are not used)", n0, len(tq))
    dup = tq.duplicated(["experiment", "bio_reps"], keep=False)
    if dup.any():
        raise DataCheckError(
            f"{int(dup.sum())} RSEM files share an experiment and replicate; expected one each: "
            f"{tq.loc[dup, ['experiment', 'bio_reps', 'accession']].head(10).to_dict('records')}")
    print(f"quantification files: one RSEM file for each of {len(tq)} experiment replicates")
    by_exp = {e: g for e, g in tq.groupby("experiment")}

    # ------------------------------------------------------------ download
    need = set(kd["accession"]) | {c for cs in kd["controls"] for c in cs.split(",")}
    todo = tq[tq["experiment"].isin(need)]
    if a.prepare_only:
        # pipeline mode: the quantifications were downloaded by the one-off step; never
        # touch the network here. Missing files fail now rather than as NaN later.
        absent = [r.accession for r in todo.itertuples()
                  if not (tq_dir / f"{r.accession}.tsv").is_file()]
        if absent:
            raise DataCheckError(f"{len(absent)} quantification files missing from {tq_dir} "
                                 f"(run download-encode-quant): {absent[:10]}")
        print(f"prepare-only: {len(todo)} quantification files present in {tq_dir}")
        check_rsem_headers([tq_dir / f"{r.accession}.tsv" for r in todo.itertuples()])
        todo = todo.iloc[0:0]
    sz = pd.to_numeric(todo["file_size"], errors="coerce").sum() / 1e9
    print(f"downloading {len(todo)} transcript-quantification files ({sz:.2f} GB per "
          f"ENCODE metadata; already-complete files with matching md5 are skipped)")
    with ThreadPoolExecutor(8) as pool:
        futs = [pool.submit(download, r.href, tq_dir / f"{r.accession}.tsv", r.md5sum)
                for r in todo.itertuples()]
        for f in as_completed(futs):
            f.result()
    if not a.prepare_only:
        check_rsem_headers([tq_dir / f"{r.accession}.tsv"
                            for r in tq[tq["experiment"].isin(need)].itertuples()])
    if a.download_only:
        print(f"download-only: {len(todo)} quantification files complete in {tq_dir}")
        return

    def load_exp(acc):
        g = by_exp.get(acc)
        if g is None:
            return None
        cols, gene = {}, None
        for r in g.itertuples():
            t = pd.read_csv(tq_dir / f"{r.accession}.tsv", sep="\t", index_col=0)
            cols[f"{acc}_rep{r.bio_reps}"] = t["TPM"]
            gene = t["gene_id"]
        return pd.DataFrame(cols), gene

    ioe = merge_events(a.ioe_files, out) if a.prepare_only else generate_events(a.gtf, out)
    ioe_tx = set(pd.read_csv(ioe, sep="\t", usecols=["total_transcripts"])["total_transcripts"]
                 .str.split(",").explode())

    # ------------------------------------------------------------ PSI per condition
    gmap = gene_ids_by_name(Path(a.gtf))
    jobs, rows, psi_done, skipped, no_gene, plan = [], [], {}, [], [], []
    checked_ids = False

    def psi_for(key, tpm_df):
        if key in psi_done:
            return psi_done[key]
        tpm_path = out / "tpm" / f"{key}.tpm"
        psi_path = out / "psi" / f"{key}.psi"
        if a.prepare_only:
            if not tpm_path.exists():
                write_suppa_tpm(tpm_df, tpm_path)
            psi_done[key] = (tpm_path, None)
            return psi_done[key]
        if not psi_path.exists():
            write_suppa_tpm(tpm_df, tpm_path)
            prefix = out / "psi" / f".{key}.tmp{os.getpid()}"
            tmp_psi = Path(f"{prefix}.psi")          # SUPPA appends .psi to -o
            try:
                run(SUPPA + ["psiPerEvent", "-i", str(ioe), "-e", str(tpm_path),
                             "-o", str(prefix)], expect=tmp_psi)
                os.replace(tmp_psi, psi_path)
            except BaseException:
                tmp_psi.unlink(missing_ok=True)
                raise
        psi_done[key] = (tpm_path, psi_path)
        return psi_done[key]

    for r in kd.itertuples():
        k = load_exp(r.accession)
        ctrl_accs = [c for c in r.controls.split(",") if c in by_exp]
        if k is None or not ctrl_accs:
            skipped.append(f"{r.accession} ({r.rbp} {r.cell_line})")
            continue
        k_tpm, gene = k
        if not checked_ids:
            # quantification transcript IDs must match the annotation the events came from
            # (same GENCODE release, versioned IDs); otherwise every PSI is NaN
            check_join(len(ioe_tx & set(k_tpm.index)), len(ioe_tx),
                       f"event transcripts found in ENCODE quantifications ({a.annotation})")
            checked_ids = True
        c_parts = [load_exp(c) for c in ctrl_accs]
        c_tpm = pd.concat([p[0] for p in c_parts], axis=1)
        ctrl_key = "CTRL_" + "_".join(sorted(ctrl_accs))
        ct_path, cp_path = psi_for(ctrl_key, c_tpm)
        kt_path, kp_path = psi_for(r.accession, k_tpm)
        # SUPPA merges every *.dpsi.temp.* file in its output directory and resolves
        # relative paths against the CWD, so each job runs in its own fresh absolute
        # temporary directory, renamed to dpsi/<ENCSR>/ only when the job succeeds.
        final_dir = out / "dpsi" / r.accession
        plan.append({"experiment_id": r.accession, "kd_condition": r.accession,
                     "ctrl_condition": ctrl_key})
        jobs.append((r.accession, final_dir,
                     ["diffSplice", "-m", "empirical", "-i", str(ioe),
                      "-p", str(cp_path), str(kp_path), "-e", str(ct_path), str(kt_path),
                      "-th", str(a.tpm_threshold)]))
        # knockdown efficiency = fractional depletion of the target's mRNA
        gids = set(gmap.get(r.rbp, []))
        if not gids:
            no_gene.append(r.rbp)
        tx = gene[gene.isin(gids)].index
        kd_m = k_tpm.reindex(tx).sum().mean()
        ct_m = c_tpm.reindex(tx).sum().mean()
        depl = float(np.clip(1 - kd_m / ct_m, 0, 1)) if ct_m > 0 else np.nan
        rows.append({"experiment_id": r.accession, "rbp": r.rbp, "cell_line": r.cell_line,
                     "method": r.method, "mrna_depletion": depl,
                     # CRISPR KOs often keep mRNA (frameshift) -> mRNA is a poor proxy there
                     "kd_efficiency": depl if r.method == "shRNA" else np.nan,
                     "format": "suppa", "kd_is_cond2": 1,
                     "path": str(final_dir / f"{r.accession}.dpsi"),
                     "controls": ",".join(ctrl_accs), "n_kd_reps": k_tpm.shape[1],
                     "n_ctrl_reps": c_tpm.shape[1]})
    log_filter("03", "knockdowns with GRCh38 quantifications for KD and >=1 control",
               len(kd), len(kd) - len(skipped))
    if skipped:
        print(f"  skipped (missing quantifications): {skipped[:20]}"
              + (" ..." if len(skipped) > 20 else ""))
    if no_gene:
        print(f"WARNING {len(no_gene)} knockdown targets not found by gene_name in the GTF; "
              f"their knockdown efficiency is unknown and they pass the efficiency filter: "
              f"{sorted(set(no_gene))[:20]}")
    require_nonempty(pd.DataFrame(rows), "knockdowns ready for diffSplice")
    if a.prepare_only:
        part = pd.DataFrame(rows)
        part["path"] = [f"dpsi/{e}.dpsi" for e in part["experiment_id"]]
        write_tsv(pd.DataFrame(plan), out / "plan.tsv")
        write_tsv(part, out / "experiments_partial.tsv")
        print(f"prepare-only: {len(plan)} knockdowns, {len(psi_done)} conditions "
              f"({sum(k.startswith('CTRL_') for k in psi_done)} control sets) -> {out}")
        return

    def diffsplice(acc, final_dir, args):
        tmp_dir = final_dir.parent / f".{acc}.tmp{os.getpid()}"
        shutil.rmtree(tmp_dir, ignore_errors=True)
        tmp_dir.mkdir()
        try:
            run(SUPPA + args + ["-o", str(tmp_dir / acc)], expect=tmp_dir / f"{acc}.dpsi")
            for leftover in tmp_dir.glob("*.temp.*"):
                leftover.unlink()
            if final_dir.exists():
                shutil.rmtree(final_dir)
            os.replace(tmp_dir, final_dir)
        except BaseException:
            shutil.rmtree(tmp_dir, ignore_errors=True)
            raise

    todo_jobs = [j for j in jobs if not (j[1] / f"{j[0]}.dpsi").exists()]
    print(f"diffSplice: {len(jobs) - len(todo_jobs)} already complete, running "
          f"{len(todo_jobs)} on {a.threads} workers")
    failed = []
    with ThreadPoolExecutor(a.threads) as pool:
        futs = {pool.submit(diffsplice, *j): j[0] for j in todo_jobs}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                f.result()
            except RuntimeError as e:          # collected and re-raised below
                failed.append(futs[f])
                print(f"  diffSplice FAILED for {futs[f]}: {e}")
            if i % 25 == 0:
                print(f"  {i}/{len(futs)} done")
    if failed:
        raise DataCheckError(f"diffSplice failed for {len(failed)} knockdowns: {failed[:20]}. "
                             f"Completed ones are kept; rerun to retry the failed ones.")

    write_tsv(pd.DataFrame(rows), Path(a.labels_dir) / "experiments.tsv")
    print(f"wrote {len(rows)} experiments -> {a.labels_dir}/experiments.tsv")
    print("NEXT: check the dPSI sign on known events (03b_check_dpsi_sign.py), then run\n"
          "  python -m edgeprior labels --experiments <labels-dir>/experiments.tsv "
          "--out <labels.tsv>")


if __name__ == "__main__":
    main()
