"""End-to-end route A on synthetic data with the real SUPPA2 (03 -> labels).

Runs the scripts as the user would, in a temporary directory. Requires suppa.py on PATH
(provided by the pixi environment).
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from route_a_fixture import PLANTED, make_route_a

REPO = Path(__file__).resolve().parent.parent
DP = REPO / "data_procurement"
pytestmark = pytest.mark.skipif(shutil.which("suppa.py") is None,
                                reason="SUPPA2 not on PATH (run through `pixi run`)")


def _run(args, cwd):
    r = subprocess.run([sys.executable] + [str(a) for a in args], cwd=cwd,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    return r.stdout


@pytest.fixture(scope="module")
def route_a(tmp_path_factory):
    root = tmp_path_factory.mktemp("route_a")
    fx = make_route_a(root)
    _run([DP / "03_route_a_suppa.py", "--gtf", fx["gtf"], "--annotation", "V29",
          "--threads", "1"], root)
    return root, fx


def test_route_a_outputs_and_no_temporaries(route_a):
    root, _ = route_a
    ex = pd.read_csv(root / "data/labels_input/experiments.tsv", sep="\t")
    assert ex["experiment_id"].tolist() == ["ENCSRKD1"]
    assert 0.75 < ex["kd_efficiency"].iloc[0] < 0.9          # planted 80% depletion
    assert (root / "data/suppa/dpsi/ENCSRKD1/ENCSRKD1.dpsi").exists()
    assert not [p for p in (root / "data").rglob(".*")]       # no temporary files left
    assert len(list((root / "logs").glob("03_route_a_suppa_*.log"))) == 1


def test_route_a_resume_reuses_complete_outputs(route_a):
    root, fx = route_a
    out = _run([DP / "03_route_a_suppa.py", "--gtf", fx["gtf"], "--annotation", "V29"], root)
    assert "1 already complete, running 0" in out


def test_dpsi_sign_and_labels_recover_planted_events(route_a):
    root, _ = route_a
    out = _run([DP / "03b_check_dpsi_sign.py", "--n", "1"], root)
    assert "OK (dPSI = KD - control)" in out
    _run(["-m", "edgeprior", "labels", "--experiments",
          "data/labels_input/experiments.tsv", "--out", "labels.tsv"], root)
    lab = pd.read_csv(root / "labels.tsv", sep="\t")
    genes = lab.loc[lab["label"] == 1, "event_id"].str.extract(r"ENSG(\d+)")[0].astype(int)
    assert set(genes) == set(PLANTED)


def test_route_a_fails_on_transcript_id_mismatch(tmp_path):
    fx = make_route_a(tmp_path)
    gtf = fx["gtf"].read_text().replace('transcript_id "ENST', 'transcript_id "XENST')
    fx["gtf"].write_text(gtf)                    # IDs no longer match the quantifications
    r = subprocess.run([sys.executable, DP / "03_route_a_suppa.py", "--gtf", fx["gtf"],
                        "--annotation", "V29", "--threads", "1"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode != 0
    assert "event transcripts found in ENCODE quantifications" in r.stdout + r.stderr
