#!/usr/bin/env python
"""Route A (recommended first pass): ENCODE's own RSEM transcript quantifications
-> SUPPA2 dPSI per knockdown. Downloads only small TSVs (~10 MB each), so the
whole ENCODE knockdown compendium fits on a laptop disk.

Every experiment is processed uniformly on ONE annotation: the GENCODE version
ENCODE quantified with (see data/encode/annotation_report.txt). The same GTF must
be used for event generation here and for your study data later.

Outputs:
  data/suppa/events.ioe, events_<type>.ioe   SUPPA2 events (Component 2 input)
  data/suppa/tpm/*.tpm, psi/*.psi            per-condition tables (controls cached)
  data/suppa/dpsi/<ENCSR>/<ENCSR>.dpsi       knockdown vs its matched controls
  data/labels_input/experiments.tsv          ready for `python -m edgeprior labels`

Usage:
  python 03_route_a_suppa.py --gtf data/reference/gencode.v29.annotation.gtf \
      --annotation V29 --threads 8
Requires SUPPA2 from GitHub (the PyPI wheel lacks suppa.py); see README.
(-gc is not used: edgeprior applies BH across events itself.)
"""
import argparse
import re
import shlex
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from encode_api import download

SUPPA = [shutil.which("suppa.py") or "suppa.py"]


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(map(str, cmd))}\n{r.stderr[-2000:]}")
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
    with open(path, "w") as fh:
        fh.write("\t".join(df.columns) + "\n")
        df.to_csv(fh, sep="\t", header=False, float_format="%.4f")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--annotation", default="V29", help="ENCODE genome_annotation to use")
    ap.add_argument("--encode-dir", default="data/encode")
    ap.add_argument("--out", default="data/suppa")
    ap.add_argument("--labels-dir", default="data/labels_input")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tpm-threshold", type=float, default=1.0)
    ap.add_argument("--rbp-targets-only", action="store_true",
                    help="keep only targets annotated 'RNA binding protein' by ENCODE")
    ap.add_argument("--limit", type=int, help="process only N experiments (smoke test)")
    ap.add_argument("--suppa", help='SUPPA command, e.g. "python /opt/SUPPA/suppa.py"')
    a = ap.parse_args()
    global SUPPA
    if a.suppa:
        SUPPA = shlex.split(a.suppa)
    enc, out = Path(a.encode_dir), Path(a.out).resolve()
    for d in ("tq", "tpm", "psi", "dpsi"):
        (out / d).mkdir(parents=True, exist_ok=True)

    kd = pd.read_csv(enc / "kd_experiments.tsv", sep="\t").fillna({"controls": ""})
    if a.rbp_targets_only:
        kd = kd[kd["is_rbp_target"]]
    kd = kd[kd["controls"] != ""]
    if a.limit:
        kd = kd.head(a.limit)
    files = pd.read_csv(enc / "kd_files.tsv", sep="\t")
    tq = files[(files["output_type"] == "transcript quantifications")
               & (files["assembly"] == "GRCh38") & (files["genome_annotation"] == a.annotation)]
    tq = tq.sort_values(["experiment", "bio_reps", "accession"]).drop_duplicates(["experiment", "bio_reps"])
    by_exp = {e: g for e, g in tq.groupby("experiment")}

    # ------------------------------------------------------------ download
    need = set(kd["accession"]) | {c for cs in kd["controls"] for c in cs.split(",")}
    todo = tq[tq["experiment"].isin(need)]
    print(f"downloading {len(todo)} transcript-quantification files ...")
    with ThreadPoolExecutor(8) as pool:
        futs = [pool.submit(download, r.href, out / "tq" / f"{r.accession}.tsv", r.md5sum)
                for r in todo.itertuples()]
        for f in as_completed(futs):
            f.result()

    def load_exp(acc):
        g = by_exp.get(acc)
        if g is None:
            return None
        cols, gene = {}, None
        for r in g.itertuples():
            t = pd.read_csv(out / "tq" / f"{r.accession}.tsv", sep="\t", index_col=0)
            cols[f"{acc}_rep{r.bio_reps}"] = t["TPM"]
            gene = t["gene_id"]
        return pd.DataFrame(cols), gene

    # ------------------------------------------------------------ events
    ioe = out / "events.ioe"
    if not ioe.exists():
        print("generating SUPPA2 events ...")
        run(SUPPA + ["generateEvents", "-i", a.gtf, "-o", str(out / "events"), "-f", "ioe",
             "-e", "SE", "SS", "MX", "RI", "FL"])
        parts = sorted(p for p in out.glob("events_*.ioe"))
        frames = [pd.read_csv(p, sep="\t") for p in parts]
        pd.concat(frames).to_csv(ioe, sep="\t", index=False)
        print(f"  {sum(len(f) for f in frames)} events from {len(parts)} files")

    # ------------------------------------------------------------ PSI per condition
    gmap = gene_ids_by_name(Path(a.gtf))
    jobs, rows, psi_done = [], [], {}

    def psi_for(key, tpm_df):
        if key in psi_done:
            return psi_done[key]
        tpm_path = out / "tpm" / f"{key}.tpm"
        psi_path = out / "psi" / f"{key}.psi"
        if not psi_path.exists():
            write_suppa_tpm(tpm_df, tpm_path)
            run(SUPPA + ["psiPerEvent", "-i", str(ioe), "-e", str(tpm_path),
                 "-o", str(out / "psi" / key)])
        psi_done[key] = (tpm_path, psi_path)
        return psi_done[key]

    for r in kd.itertuples():
        k = load_exp(r.accession)
        ctrl_accs = [c for c in r.controls.split(",") if c in by_exp]
        if k is None or not ctrl_accs:
            print(f"skip {r.accession} ({r.rbp} {r.cell_line}): missing quantifications")
            continue
        c_parts = [load_exp(c) for c in ctrl_accs]
        c_tpm = pd.concat([p[0] for p in c_parts], axis=1)
        k_tpm, gene = k
        ctrl_key = "CTRL_" + "_".join(sorted(ctrl_accs))
        ct_path, cp_path = psi_for(ctrl_key, c_tpm)
        kt_path, kp_path = psi_for(r.accession, k_tpm)
        # SUPPA merges every *.dpsi.temp.* file in the output directory (and uses the
        # CWD for relative paths), so each job gets its own absolute directory.
        dpsi = (out / "dpsi" / r.accession).resolve() / r.accession
        dpsi.parent.mkdir(parents=True, exist_ok=True)
        jobs.append((SUPPA + ["diffSplice", "-m", "empirical", "-i", str(ioe),
                      "-p", str(cp_path), str(kp_path), "-e", str(ct_path), str(kt_path),
                      "-th", str(a.tpm_threshold), "-o", str(dpsi)], dpsi))
        # knockdown efficiency = fractional depletion of the target's mRNA
        gids = set(gmap.get(r.rbp, []))
        tx = gene[gene.isin(gids)].index
        kd_m = k_tpm.reindex(tx).sum().mean()
        ct_m = c_tpm.reindex(tx).sum().mean()
        depl = float(np.clip(1 - kd_m / ct_m, 0, 1)) if ct_m > 0 else np.nan
        rows.append({"experiment_id": r.accession, "rbp": r.rbp, "cell_line": r.cell_line,
                     "method": r.method, "mrna_depletion": depl,
                     # CRISPR KOs often keep mRNA (frameshift) -> mRNA is a poor proxy there
                     "kd_efficiency": depl if r.method == "shRNA" else np.nan,
                     "format": "suppa", "kd_is_cond2": 1,
                     "path": str((dpsi.with_suffix(".dpsi")).resolve()),
                     "controls": ",".join(ctrl_accs), "n_kd_reps": k_tpm.shape[1],
                     "n_ctrl_reps": c_tpm.shape[1]})

    print(f"running diffSplice for {len(jobs)} knockdowns on {a.threads} workers ...")
    with ThreadPoolExecutor(a.threads) as pool:
        futs = {pool.submit(run, cmd): p for cmd, p in jobs if not p.with_suffix(".dpsi").exists()}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                f.result()
            except RuntimeError as e:
                print(f"  diffSplice failed for {futs[f].name}: {e}")
            if i % 25 == 0:
                print(f"  {i}/{len(futs)} done")

    Path(a.labels_dir).mkdir(parents=True, exist_ok=True)
    ex = pd.DataFrame(rows)
    ex = ex[ex["path"].map(lambda p: Path(p).exists())]
    ex.to_csv(Path(a.labels_dir) / "experiments.tsv", sep="\t", index=False)
    print(f"wrote {len(ex)} experiments -> {a.labels_dir}/experiments.tsv")
    print("NEXT: check the dPSI sign on a known event (see README), then run\n"
          "  python -m edgeprior labels --experiments data/labels_input/experiments.tsv "
          "--out data/labels.tsv")


if __name__ == "__main__":
    main()
