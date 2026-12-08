"""scripts/onetime.py: commands built from the params file, and every refusal case."""
import os
import subprocess
import sys
from pathlib import Path

import openpyxl
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parent.parent
LAUNCHER = REPO / "scripts" / "onetime.py"


def _params(tmp_path, **over):
    proj, nfs = tmp_path / "beegfs" / "proj", tmp_path / "nfs"
    proj.mkdir(parents=True)
    (nfs / "pub" / "data").mkdir(parents=True)
    p = {"project_dir": str(proj), "publish_dir": str(nfs / "pub"),
         "data_dir": str(nfs / "pub" / "data"), "rnaseq_dir": str(nfs / "pub" / "data/rna-seq"),
         "nfs_root": str(nfs), "genome_build": "GRCh38", "genome_source": "GENCODE",
         "gencode_release": None, "download_phylop": True, "encode_cells": ["K562", "HepG2"],
         "vannostrand_sd1": None}
    p.update(over)
    f = tmp_path / "params.yaml"
    f.write_text(yaml.safe_dump(p))
    return f, proj, nfs


def _run(params, cwd, *args, env=None):
    e = {k: v for k, v in os.environ.items() if k != "SLURM_JOB_ID"}
    e.update(env or {})
    return subprocess.run([sys.executable, LAUNCHER, *args, "--params", params],
                          cwd=cwd, capture_output=True, text=True, env=e)


def test_committed_params_file_is_complete():
    p = yaml.safe_load((REPO / "conf" / "params.cluster.yaml").read_text())
    for k in ("project_dir", "publish_dir", "data_dir", "rnaseq_dir", "nfs_root",
              "genome_build", "encode_cells", "gencode_release", "vannostrand_sd1"):
        assert k in p
    assert p["genome_build"] == "GRCh38"
    nfs = Path(p["nfs_root"])
    assert nfs not in Path(p["project_dir"]).parents          # project dir is not on NFS
    assert nfs in Path(p["publish_dir"]).parents              # publish dir is on NFS


def test_dry_run_builds_command_from_params(tmp_path):
    f, proj, nfs = _params(tmp_path)
    r = _run(f, proj, "encode-metadata", "--dry-run")
    assert r.returncode == 0, r.stderr
    assert f"--out {nfs}/pub/data/encode" in r.stdout
    assert "--cells K562 HepG2" in r.stdout and f"--log-dir {proj}/logs" in r.stdout


def test_refuses_outside_project_dir_and_on_nfs(tmp_path):
    f, proj, nfs = _params(tmp_path)
    r = _run(f, tmp_path, "motifs", "--dry-run")
    assert r.returncode != 0 and "run from the project directory" in r.stderr
    r = _run(f, nfs / "pub", "motifs", "--dry-run")
    assert r.returncode != 0 and "running from NFS" in r.stderr


def test_refuses_unset_parameters(tmp_path):
    f, proj, _ = _params(tmp_path)
    r = _run(f, proj, "download-reference", "--dry-run")
    assert r.returncode != 0 and "gencode_release" in r.stderr


def test_slurm_steps_need_a_slurm_job(tmp_path):
    f, proj, nfs = _params(tmp_path, gencode_release=29)
    r = _run(f, proj, "download-reference")
    assert r.returncode != 0 and "sbatch slurm/download-reference.sbatch" in r.stderr
    r = _run(f, proj, "download-reference", "--dry-run")
    assert r.returncode == 0
    assert f"01_download_reference.sh 29 {nfs}/pub/data/reference --phylop" in r.stdout


def test_extra_arguments_are_passed_through(tmp_path):
    f, proj, nfs = _params(tmp_path, gencode_release=29)
    r = _run(f, proj, "download-encode-quant", "--dry-run", "--limit", "3")
    assert r.returncode == 0
    assert "--download-only --annotation V29" in r.stdout
    assert f"--tq-dir {nfs}/pub/data/encode/quantifications" in r.stdout
    assert r.stdout.rstrip().endswith("--limit 3")


def test_vn_regulators_runs_end_to_end(tmp_path):
    """A real (non-dry) run of a login-node step that needs no network."""
    xlsx = tmp_path / "sd1.xlsx"
    f, proj, nfs = _params(tmp_path, gencode_release=29, vannostrand_sd1=str(xlsx))
    d = nfs / "pub" / "data"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["RBP name", "GeneID", "Functions", None, None, None])
    ws.append([None, None, "Essential Genes", "Splicing regulation", "Spliceosome",
               "RNA modification"])
    ws.append(["PTBP1", "ENSG00000011304", 0, 1, 0, 0])
    ws.append(["RBFOX2", "ENSG00000100320", 0, 1, 0, 0])
    wb.save(xlsx)
    (d / "reference").mkdir()
    (d / "reference" / "gencode.v29.annotation.gtf").write_text(
        'chr1\tH\tgene\t1\t2\t.\t+\t.\tgene_id "ENSG00000011304.5"; gene_name "PTBP1";\n'
        'chr1\tH\tgene\t3\t4\t.\t+\t.\tgene_id "ENSG00000100320.5"; gene_name "RBFOX2";\n')
    (d / "motifs").mkdir()
    (d / "motifs" / "rnacompete_human.meme").write_text("MOTIF M1 PTBP1\nMOTIF M2 RBFOX2\n")
    (d / "rbp_lists").mkdir()
    (d / "rbp_lists" / "go_splicing_regulators.txt").write_text("PTBP1\n")
    (d / "encode").mkdir()
    pd.DataFrame({"rbp": ["PTBP1"]}).to_csv(d / "encode" / "kd_experiments.tsv", sep="\t",
                                            index=False)
    r = _run(f, proj, "vn-regulators")
    assert r.returncode == 0, r.stdout + r.stderr
    assert (d / "rbp_lists" / "splicing_rbps_final.txt").read_text().split() == ["PTBP1", "RBFOX2"]
    assert list((proj / "logs").glob("07b_vannostrand_regulators_*.log"))


@pytest.mark.parametrize("step", ["download-reference", "download-encode-quant"])
def test_every_slurm_step_has_an_sbatch_script(step):
    s = (REPO / "slurm" / f"{step}.sbatch").read_text()
    for line in ("#SBATCH --partition=defq", "#SBATCH --ntasks=1", "#SBATCH --cpus-per-task=",
                 "#SBATCH --mem=", "#SBATCH --output=logs/%x_%j.log", "set -euo pipefail",
                 f"pixi run --locked {step}"):
        assert line in s
    assert "--time" not in s and "#SBATCH -t" not in s


def test_study_samplesheet_end_to_end(tmp_path):
    f, proj, nfs = _params(tmp_path, study_accession="GSE141910", study_batch="pilot",
                           study_n_per_group=6, study_stratify_by="sex", study_seed=20261208)
    r = _run(f, proj, "study-samplesheet")
    assert r.returncode == 0, r.stdout + r.stderr
    sheet = pd.read_csv(nfs / "pub" / "data" / "rna-seq" / "samplesheet_pilot.csv")
    assert sheet.groupby("group").size().to_dict() == {"case": 6, "control": 6}
    assert sheet["fastq_1"].str.startswith("https://").all()
    assert list((proj / "logs").glob("09_study_samplesheet_*.log"))


def test_study_samplesheet_needs_study_parameters(tmp_path):
    f, proj, _ = _params(tmp_path)
    r = _run(f, proj, "study-samplesheet", "--dry-run")
    assert r.returncode != 0 and "study_accession" in r.stderr
