"""Tests for run logging, atomic outputs and data checks (edgeprior.runlog)."""
import re
from pathlib import Path

import pandas as pd
import pytest

from edgeprior.runlog import (DataCheckError, atomic_dir, atomic_path, check_contigs,
                              check_join, run_log, write_tsv)


def test_atomic_path_keeps_old_file_on_failure(tmp_path):
    out = tmp_path / "x.tsv"
    out.write_text("old\n")
    with pytest.raises(ValueError):
        with atomic_path(out) as tmp:
            Path(tmp).write_text("partial")
            raise ValueError("boom")
    assert out.read_text() == "old\n"
    assert [p.name for p in tmp_path.iterdir()] == ["x.tsv"]   # no temporary left behind


def test_atomic_path_preserves_suffix_for_compression(tmp_path):
    out = tmp_path / "t.tsv.gz"
    write_tsv(pd.DataFrame({"a": [1, 2]}), out)
    assert pd.read_csv(out, sep="\t")["a"].tolist() == [1, 2]   # gzip inferred from suffix
    assert out.read_bytes()[:2] == b"\x1f\x8b"


def test_write_tsv_refuses_empty(tmp_path):
    with pytest.raises(DataCheckError):
        write_tsv(pd.DataFrame({"a": []}), tmp_path / "e.tsv")
    assert not (tmp_path / "e.tsv").exists()
    write_tsv(pd.DataFrame({"a": []}), tmp_path / "e.tsv", allow_empty=True)


def test_atomic_dir_replaces_only_on_success(tmp_path):
    d = tmp_path / "store"
    with atomic_dir(d) as t:
        (t / "a.txt").write_text("v1")
    with pytest.raises(RuntimeError):
        with atomic_dir(d) as t:
            (t / "a.txt").write_text("v2")
            raise RuntimeError
    assert (d / "a.txt").read_text() == "v1"
    with atomic_dir(d) as t:
        (t / "b.txt").write_text("v3")
    assert sorted(p.name for p in d.iterdir()) == ["b.txt"]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["store"]


def test_check_join_thresholds():
    # D27: minimum 25% (accepted 2026-12-08); exactly 25% passes
    assert check_join(30, 100, "x") == 0.3
    assert check_join(25, 100, "x") == 0.25
    with pytest.raises(DataCheckError):
        check_join(24, 100, "x")
    with pytest.raises(DataCheckError):
        check_join(0, 100, "x")
    with pytest.raises(DataCheckError):
        check_join(0, 0, "x")
    assert check_join(10, 100, "x", min_fraction=0.05) == 0.1


def test_check_contigs(capsys):
    assert check_contigs(["chr1", "chrM"], ["chr1", "MT"], "a", "b") == {"chr1"}
    assert "mitochondrial" in capsys.readouterr().out
    with pytest.raises(DataCheckError):
        check_contigs(["chr1"], ["1"], "gtf", "bed")


def test_run_log_records_inputs_outputs_and_status(tmp_path):
    inp = tmp_path / "in.txt"
    inp.write_text("x")
    with run_log("demo_step", {"alpha": 1}, inputs=[inp], log_dir=tmp_path / "logs") as log:
        print("hello from the step")
        write_tsv(pd.DataFrame({"a": [1]}), tmp_path / "out.tsv")
    text = log.path.read_text()
    assert re.fullmatch(r"demo_step_\d{8}-\d{6}(_\d+)?\.log", log.path.name)
    for s in ("hello from the step", '"alpha": 1', "in.txt", "out.tsv", "status: OK",
              '"python"', "git_commit"):
        assert s in text


def test_run_log_marks_failure(tmp_path):
    with pytest.raises(KeyError):
        with run_log("bad", log_dir=tmp_path) as log:
            raise KeyError("missing column")
    text = log.path.read_text()
    assert "status: FAILED" in text and "KeyError" in text


def test_git_commit_without_git_does_not_fail(monkeypatch):
    """The pipeline image has no git; provenance must not break the step (cluster run
    2026-12-09: PermissionError from subprocess)."""
    import subprocess

    from edgeprior import runlog

    for exc in (PermissionError(13, "Permission denied", "git"),
                FileNotFoundError(2, "No such file or directory", "git")):
        def boom(*a, _exc=exc, **k):
            raise _exc
        monkeypatch.setattr(subprocess, "run", boom)
        assert runlog.git_commit().startswith("unknown (git not available")


def test_run_log_works_without_git_on_path(tmp_path):
    """End to end: a run_log step with no git on PATH completes and records 'unknown'."""
    import subprocess
    import sys
    from pathlib import Path

    repo = Path(__file__).resolve().parent.parent
    py = Path(sys.executable)
    code = ("from edgeprior.runlog import run_log\n"
            f"with run_log('nogit', log_dir={str(tmp_path)!r}):\n    print('ran')\n")
    env = {"PATH": str(tmp_path / "empty"), "PYTHONPATH": str(repo), "HOME": str(tmp_path)}
    (tmp_path / "empty").mkdir()
    r = subprocess.run([py, "-c", code], capture_output=True, text=True, env=env, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    log = next(tmp_path.glob("nogit_*.log")).read_text()
    assert "ran" in log and '"git_commit": "unknown (git not available' in log
