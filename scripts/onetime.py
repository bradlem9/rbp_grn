#!/usr/bin/env python
"""Run one one-off setup step with paths from the cluster params file.

    pixi run <step> [extra arguments passed to the step]
    python scripts/onetime.py <step> [--params FILE] [--dry-run] [extra arguments]

Steps run once per project or dataset, from the project directory on BeeGFS:

  login node (pixi run <step>):
    encode-metadata        02  ENCODE knockdown/eCLIP/RBNS manifests, annotation report,
                               exact download sizes
    motifs                 05  RNAcompete and RBNS PWMs
    rbp-lists              07  GO-based splicing-regulator lists
    vn-regulators          07b final regulator list from Van Nostrand Supplementary Data 1
    study-samplesheet      09  study RNA-seq samples and their FASTQ URLs (pipeline input)
  Slurm job (sbatch slurm/<step>.sbatch; exceed login-node limits):
    download-reference     01  GRCh38 genome, GENCODE GTF/transcripts, phyloP (> 1 GB)
    download-encode-quant  03  ENCODE RSEM transcript quantifications (~61 GB)

Each step writes its own log to <project_dir>/logs/<step>_<YYYYmmdd-HHMMSS>.log. The
launcher refuses to run outside the project directory, from NFS, with a parameter the step
needs left unset, or (for the Slurm steps) outside a Slurm job.
"""
from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
DP = REPO / "data_procurement"
DEFAULT_PARAMS = REPO / "conf" / "params.cluster.yaml"
REQUIRED = ("project_dir", "publish_dir", "data_dir", "nfs_root", "genome_build",
            "encode_cells")


class StepError(SystemExit):
    def __init__(self, msg):
        super().__init__(f"onetime: {msg}")


def _build(step: str, p: dict) -> list:
    """Command for a step. Every path comes from the params file."""
    py, d, logs = sys.executable, Path(p["data_dir"]), Path(p["project_dir"]) / "logs"
    rel = p.get("gencode_release")
    gtf = d / "reference" / f"gencode.v{rel}.annotation.gtf"
    meme = [d / "motifs" / "rnacompete_human.meme", d / "motifs" / "rbns.meme"]
    kd = d / "encode" / "kd_experiments.tsv"
    if step == "encode-metadata":
        return [py, DP / "02_encode_metadata.py", "--cells", *p["encode_cells"],
                "--out", d / "encode", "--log-dir", logs]
    if step == "motifs":
        return [py, DP / "05_motifs.py", "--encode-dir", d / "encode", "--out", d / "motifs",
                "--log-dir", logs]
    if step == "rbp-lists":
        return [py, DP / "07_splicing_rbps.py", "--meme", *meme, "--kd", kd,
                "--out", d / "rbp_lists", "--log-dir", logs]
    if step == "vn-regulators":
        return [py, DP / "07b_vannostrand_regulators.py", "--xlsx", p["vannostrand_sd1"],
                "--gtf", gtf, "--meme", *meme,
                "--go-list", d / "rbp_lists" / "go_splicing_regulators.txt", "--kd", kd,
                "--out", d / "rbp_lists", "--log-dir", logs]
    if step == "study-samplesheet":
        return [py, DP / "09_study_samplesheet.py",
                "--runs", REPO / "assets" / f"{p['study_accession']}_runs.tsv",
                "--out", Path(p["rnaseq_dir"]) / f"samplesheet_{p['study_batch']}.csv",
                "--n-per-group", str(p["study_n_per_group"]),
                "--stratify-by", p.get("study_stratify_by") or "",
                "--seed", str(p["study_seed"]), "--log-dir", logs]
    if step == "download-reference":
        return (["bash", DP / "01_download_reference.sh", str(rel), d / "reference"]
                + (["--phylop"] if p.get("download_phylop") else []) + ["--log-dir", logs])
    if step == "download-encode-quant":
        return [py, DP / "03_route_a_suppa.py", "--download-only", "--annotation", f"V{rel}",
                "--encode-dir", d / "encode", "--tq-dir", d / "encode" / "quantifications",
                "--log-dir", logs]
    raise AssertionError(step)


# step -> (where it runs, parameters that must be set)
STEPS = {
    "encode-metadata": ("login", ()),
    "motifs": ("login", ()),
    "rbp-lists": ("login", ()),
    "vn-regulators": ("login", ("gencode_release", "vannostrand_sd1")),
    "study-samplesheet": ("login", ("rnaseq_dir", "study_accession", "study_batch",
                                    "study_n_per_group", "study_seed")),
    "download-reference": ("slurm", ("gencode_release",)),
    "download-encode-quant": ("slurm", ("gencode_release",)),
}


def load_params(path: Path) -> dict:
    if not path.exists():
        raise StepError(f"params file not found: {path}")
    p = yaml.safe_load(path.read_text()) or {}
    missing = [k for k in REQUIRED if p.get(k) in (None, "")]
    if missing:
        raise StepError(f"{path}: required parameter(s) not set: {missing}")
    return p


def check_location(p: dict, cwd: Path) -> None:
    here = cwd.resolve()
    nfs = Path(p["nfs_root"]).resolve()
    if here == nfs or nfs in here.parents:
        raise StepError(f"running from NFS ({here}); run from the project directory on "
                        f"BeeGFS (no file locking on NFS)")
    proj = Path(p["project_dir"]).resolve()
    if here != proj:
        raise StepError(f"run from the project directory {proj} (project_dir in the params "
                        f"file), not {here}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=sorted(STEPS))
    ap.add_argument("--params", type=Path, default=DEFAULT_PARAMS)
    ap.add_argument("--dry-run", action="store_true", help="print the command, run nothing")
    a, extra = ap.parse_known_args(argv)
    p = load_params(a.params)
    where, needs = STEPS[a.step]
    unset = [k for k in needs if p.get(k) in (None, "")]
    if unset:
        raise StepError(f"{a.step} needs {unset} set in {a.params}")
    check_location(p, Path.cwd())
    if where == "slurm" and not a.dry_run and not os.environ.get("SLURM_JOB_ID"):
        raise StepError(f"{a.step} exceeds the login-node limits; submit it with "
                        f"`sbatch slurm/{a.step}.sbatch` from the project directory")
    cmd = [str(c) for c in _build(a.step, p)] + extra
    print(f"onetime {a.step} ({where}): {shlex.join(cmd)}", flush=True)
    if a.dry_run:
        return 0
    return subprocess.run(cmd).returncode


if __name__ == "__main__":
    sys.exit(main())
