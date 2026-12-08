"""08_study_usage: samplesheet-based identity, ID checks and filters."""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from route_a_fixture import make_route_a

DP = Path(__file__).resolve().parent.parent / "data_procurement"


def _quant(tmp_path, names):
    rng = np.random.default_rng(0)
    tx = [f"ENST{g:05d}{k}.1" for g in range(400) for k in (1, 2)]
    for n in names:
        d = tmp_path / "salmon_out" / f"dir_{n}"          # directory name != sample ID
        d.mkdir(parents=True)
        pd.DataFrame({"Name": [t + "|ENSG|x|" for t in tx], "Length": 1000,
                      "EffectiveLength": 900, "TPM": rng.lognormal(1, 1, len(tx)),
                      "NumReads": 100}).to_csv(d / "quant.sf", sep="\t", index=False)


def _run(tmp_path, *args):
    return subprocess.run([sys.executable, DP / "08_study_usage.py", "--gtf",
                           tmp_path / "ref.gtf", "--out", tmp_path / "study", *args],
                          cwd=tmp_path, capture_output=True, text=True)


def test_samples_named_from_samplesheet_in_its_order(tmp_path):
    make_route_a(tmp_path)
    _quant(tmp_path, ["a", "b", "c"])
    pd.DataFrame({"sample": ["S3", "S1", "S2"],
                  "quant_dir": [f"salmon_out/dir_{n}" for n in ("c", "a", "b")]}
                 ).to_csv(tmp_path / "ss.tsv", sep="\t", index=False)
    r = _run(tmp_path, "--samplesheet", "ss.tsv")
    assert r.returncode == 0, r.stdout + r.stderr
    usage = pd.read_csv(tmp_path / "study/usage.tsv", sep="\t", index_col=0)
    assert usage.index.tolist() == ["S3", "S1", "S2"]
    assert "quantified transcripts found in the GTF: 800/800" in r.stdout


def test_duplicate_samples_and_matrix_mismatch_fail(tmp_path):
    make_route_a(tmp_path)
    _quant(tmp_path, ["a"])
    pd.DataFrame({"sample": ["S1", "S1"], "quant_dir": ["salmon_out/dir_a"] * 2}
                 ).to_csv(tmp_path / "dup.tsv", sep="\t", index=False)
    r = _run(tmp_path, "--samplesheet", "dup.tsv")
    assert r.returncode != 0 and "duplicated sample IDs" in r.stdout + r.stderr
    pd.DataFrame({"S1": [1.0], "S9": [2.0]}, index=["ENST000001.1"]).to_csv(
        tmp_path / "m.tsv", sep="\t")
    pd.DataFrame({"sample": ["S1", "S2"]}).to_csv(tmp_path / "ss.tsv", sep="\t", index=False)
    r = _run(tmp_path, "--samplesheet", "ss.tsv", "--matrix", "m.tsv")
    assert r.returncode != 0 and "disagree" in r.stdout + r.stderr


def test_transcript_id_mismatch_fails(tmp_path):
    make_route_a(tmp_path)
    _quant(tmp_path, ["a"])
    q = tmp_path / "salmon_out/dir_a/quant.sf"
    q.write_text(q.read_text().replace("ENST", "XENST"))   # e.g. a different annotation
    pd.DataFrame({"sample": ["S1"], "quant_dir": ["salmon_out/dir_a"]}).to_csv(
        tmp_path / "ss.tsv", sep="\t", index=False)
    r = _run(tmp_path, "--samplesheet", "ss.tsv")
    assert r.returncode != 0 and "found in the GTF" in r.stdout + r.stderr
    assert not (tmp_path / "study").exists()
