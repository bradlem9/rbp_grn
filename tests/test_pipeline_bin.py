"""Pipeline helper scripts in bin/: check_libtype.py and fetch_url.sh."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
CHECK = REPO / "bin" / "check_libtype.py"
FETCH = REPO / "bin" / "fetch_url.sh"


def _salmon_dir(root, sample, fmt="ISR", mapped=90.0):
    d = root / sample
    (d / "aux_info").mkdir(parents=True)
    (d / "lib_format_counts.json").write_text(json.dumps({
        "expected_format": fmt, "compatible_fragment_ratio": 0.99,
        "strand_mapping_bias": 0.01}))
    (d / "aux_info" / "meta_info.json").write_text(json.dumps({
        "percent_mapped": mapped, "num_processed": 1000}))
    return d


def _sheet(tmp_path, strands):
    f = tmp_path / "sheet.csv"
    f.write_text("sample,group,strandedness\n" + "".join(
        f"S{i},{'case' if i % 2 else 'control'},{s}\n" for i, s in enumerate(strands)))
    return f


def _check(tmp_path, sheet, dirs, min_mapped=1):
    out = tmp_path / "summary.tsv"
    args = [sys.executable, CHECK, "--samplesheet", sheet, "--out", out,
            "--min-percent-mapped", str(min_mapped)] + [f"{s}={d}" for s, d in dirs.items()]
    r = subprocess.run(args, capture_output=True, text=True)
    return r, out


def test_consistent_samples_pass(tmp_path):
    dirs = {f"S{i}": _salmon_dir(tmp_path, f"S{i}") for i in range(3)}
    r, out = _check(tmp_path, _sheet(tmp_path, ["auto", "reverse", "auto"]), dirs)
    assert r.returncode == 0, r.stderr
    lines = out.read_text().splitlines()
    assert len(lines) == 4 and lines[1].split("\t")[:3] == ["S0", "control", "ISR"]


@pytest.mark.parametrize("case, msg", [
    ("mixed", "disagree on the library type"),
    ("stated", "samplesheet says forward"),
    ("lowmap", "below 1.00%"),
    ("missing", "no Salmon result"),
])
def test_failures_still_write_the_summary(tmp_path, case, msg):
    strands = ["auto", "auto", "forward" if case == "stated" else "auto"]
    dirs = {"S0": _salmon_dir(tmp_path, "S0"),
            "S1": _salmon_dir(tmp_path, "S1", fmt="IU" if case == "mixed" else "ISR",
                              mapped=0.2 if case == "lowmap" else 90.0)}
    if case != "missing":
        dirs["S2"] = _salmon_dir(tmp_path, "S2")
    r, out = _check(tmp_path, _sheet(tmp_path, strands), dirs)
    assert r.returncode == 1 and msg in r.stderr
    assert out.exists()


FAKE_CURL = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
out, url = args[args.index("-o") + 1], args[-1]
st = json.load(open(os.environ["STATE"]))
body = b"x" * 1000
plan = st["plan"]
rc = plan.pop(0) if plan else 0
start = os.path.getsize(out) if ("-C" in args and os.path.exists(out)) else 0
st["starts"].append(start)
json.dump(st, open(os.environ["STATE"], "w"))
if rc in (7, 33):
    sys.exit(rc)
end = 1000 if rc == 0 else start + 300
open(out, "ab" if start else "wb").write(body[start:end])
sys.exit(rc)
'''


@pytest.mark.parametrize("plan, attempts, rc, final", [
    ([56, 56, 56, 56], 2, 0, True),       # progress every time: more drops than attempts
    ([56, 7, 7], 2, 7, False),             # two attempts in a row without progress
    ([56, 33], 3, 0, True),                # cannot resume: restart from scratch
])
def test_fetch_url_retries_on_progress(tmp_path, plan, attempts, rc, final):
    (tmp_path / "bin").mkdir()
    curl = tmp_path / "bin" / "curl"
    curl.write_text(FAKE_CURL)
    curl.chmod(0o755)
    state = tmp_path / "state.json"
    state.write_text(json.dumps({"plan": plan, "starts": []}))
    env = dict(os.environ, PATH=f"{tmp_path / 'bin'}:{os.environ['PATH']}", STATE=str(state))
    dest = tmp_path / "f.gz"
    r = subprocess.run(["bash", FETCH, "https://x/f.gz", dest, str(attempts), "0"],
                       capture_output=True, text=True, env=env)
    assert r.returncode == rc, r.stderr
    assert dest.exists() is final
    if final:
        assert dest.stat().st_size == 1000 and not Path(f"{dest}.part").exists()
    else:
        assert Path(f"{dest}.part").stat().st_size > 0


COLLECT = REPO / "bin" / "collect_experiments.py"


def _partial(tmp_path, exps):
    f = tmp_path / "partial.tsv"
    f.write_text("experiment_id\trbp\tpath\n" + "".join(f"{e}\tR\tdpsi/{e}.dpsi\n" for e in exps))
    return f


def _dpsi(d, e, rows=1):
    d.mkdir(exist_ok=True)
    (d / f"{e}.dpsi").write_text("A-B_dPSI\tA-B_p-val\n" + "ev\t0.1\t0.01\n" * rows)


def test_collect_experiments_ok(tmp_path):
    for e in ("E1", "E2"):
        _dpsi(tmp_path / "dpsi", e)
    out = tmp_path / "experiments.tsv"
    r = subprocess.run([sys.executable, COLLECT, "--partial", _partial(tmp_path, ["E1", "E2"]),
                        "--dpsi-dir", tmp_path / "dpsi", "--out", out],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert out.read_text().splitlines()[2] == "E2\tR\tdpsi/E2.dpsi"


@pytest.mark.parametrize("case, msg", [("missing", "no diffSplice result"),
                                       ("empty", "has no events"),
                                       ("extra", "without an experiment")])
def test_collect_experiments_failures(tmp_path, case, msg):
    _dpsi(tmp_path / "dpsi", "E1")
    if case == "empty":
        _dpsi(tmp_path / "dpsi", "E2", rows=0)
    if case == "extra":
        _dpsi(tmp_path / "dpsi", "E2")
        _dpsi(tmp_path / "dpsi", "E3")
    out = tmp_path / "experiments.tsv"
    r = subprocess.run([sys.executable, COLLECT, "--partial", _partial(tmp_path, ["E1", "E2"]),
                        "--dpsi-dir", tmp_path / "dpsi", "--out", out],
                       capture_output=True, text=True)
    assert r.returncode == 1 and msg in r.stderr and not out.exists()


def test_bin_scripts_are_executable():
    # Nextflow runs bin/ scripts by name; a missing execute bit fails only at run time
    for f in (REPO / "bin").iterdir():
        if f.suffix in (".py", ".sh"):
            assert os.access(f, os.X_OK), f"{f.name} is not executable (chmod +x)"
