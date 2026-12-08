"""data_procurement/01_download_reference.sh with a fake curl on PATH (no network).

The fake curl serves small synthetic files. A per-URL plan of exit codes makes chosen
attempts fail part-way, so the tests check that a dropped connection is resumed from
the .part file, that exit 33 restarts the file, that attempts which add bytes do not
count towards --attempts, and that the script gives up after --attempts attempts in a
row without progress, leaving no final-named file behind.
"""
import gzip
import json
import os
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "data_procurement" / "01_download_reference.sh"

GTF = "##synthetic\nchr1\tHAVANA\tgene\t1\t10\t.\t+\t.\tgene_id \"G1\";\n"
FASTA = ">chr1 1\nACGTACGTAC\n>chr2 2\nACGT\n"

FAKE_CURL = r'''#!/usr/bin/env python3
"""Fake curl: honours -o FILE and -C - ; plan[url] lists exit codes, one per call."""
import json, os, sys
args = sys.argv[1:]
if args[:1] == ["--version"]:
    print("curl 0.0-fake"); sys.exit(0)
out = args[args.index("-o") + 1]
url = args[-1]
resume = "-C" in args
state = os.environ["FAKE_CURL_STATE"]
with open(state) as fh:
    st = json.load(fh)
body = bytes.fromhex(st["bodies"][url.rsplit("/", 1)[1]])
calls = st["calls"].setdefault(url, [])
plan = st["plan"].get(url, [])
rc = plan[len(calls)] if len(calls) < len(plan) else 0
start = os.path.getsize(out) if (resume and os.path.exists(out)) else 0
calls.append({"start": start, "rc": rc})
with open(state, "w") as fh:
    json.dump(st, fh)
if rc in (7, 33):
    sys.exit(rc)                         # no connection / range refused: writes nothing
end = len(body) if rc == 0 else start + max(1, (len(body) - start) // 2)
with open(out, "ab" if start else "wb") as fh:
    fh.write(body[start:end])
if rc:
    print(f"curl: ({rc}) simulated failure", file=sys.stderr)
sys.exit(rc)
'''


def _setup(tmp_path, plan):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    curl = bindir / "curl"
    curl.write_text(FAKE_CURL)
    curl.chmod(0o755)
    bodies = {
        "gencode.v29.annotation.gtf.gz": gzip.compress(GTF.encode() * 50),
        "gencode.v29.transcripts.fa.gz": gzip.compress(b">T1\nACGU\n" * 50),
        "GRCh38.primary_assembly.genome.fa.gz": gzip.compress(FASTA.encode() * 1),
    }
    state = tmp_path / "state.json"
    state.write_text(json.dumps({"bodies": {k: v.hex() for k, v in bodies.items()},
                                 "plan": plan, "calls": {}}))
    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}",
               FAKE_CURL_STATE=str(state))
    return env, state, bodies


def _url(name):
    return f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_29/{name}"


def _run(tmp_path, env, *extra):
    return subprocess.run(["bash", SCRIPT, "29", tmp_path / "ref", "--log-dir",
                           tmp_path / "logs", "--retry-wait", "0", *extra],
                          capture_output=True, text=True, env=env)


def test_dropped_connection_is_resumed(tmp_path):
    gtf = "gencode.v29.annotation.gtf.gz"
    env, state, bodies = _setup(tmp_path, {_url(gtf): [56, 56]})
    r = _run(tmp_path, env)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = json.loads(state.read_text())["calls"][_url(gtf)]
    assert [c["rc"] for c in calls] == [56, 56, 0]
    assert calls[0]["start"] == 0 and 0 < calls[1]["start"] < calls[2]["start"]
    assert (tmp_path / "ref" / gtf).read_bytes() == bodies[gtf]
    assert (tmp_path / "ref" / "gencode.v29.annotation.gtf").read_text() == GTF * 50
    assert "attempt 1 failed (curl exit 56" in r.stdout
    assert "status: OK" in r.stdout


def test_exit_33_restarts_from_scratch(tmp_path):
    fa = "GRCh38.primary_assembly.genome.fa.gz"
    env, state, bodies = _setup(tmp_path, {_url(fa): [56, 33]})
    r = _run(tmp_path, env)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = json.loads(state.read_text())["calls"][_url(fa)]
    assert [c["rc"] for c in calls] == [56, 33, 0]
    assert calls[2]["start"] == 0
    assert (tmp_path / "ref" / fa).read_bytes() == bodies[fa]


def test_progress_resets_the_attempt_count(tmp_path):
    # more drops than --attempts, but each adds bytes, as on the cluster (2026-12-08)
    gtf = "gencode.v29.annotation.gtf.gz"
    env, state, bodies = _setup(tmp_path, {_url(gtf): [56, 7, 56, 56, 56]})
    r = _run(tmp_path, env, "--attempts", "2")
    assert r.returncode == 0, r.stdout + r.stderr
    assert len(json.loads(state.read_text())["calls"][_url(gtf)]) == 6
    assert "1/2 in a row without progress" in r.stdout          # the exit-7 attempt
    assert (tmp_path / "ref" / gtf).read_bytes() == bodies[gtf]


def test_gives_up_after_attempts_without_progress(tmp_path):
    gtf = "gencode.v29.annotation.gtf.gz"
    env, state, _ = _setup(tmp_path, {_url(gtf): [56, 7, 7, 7]})
    r = _run(tmp_path, env, "--attempts", "3")
    assert r.returncode == 7
    assert "giving up" in r.stderr + r.stdout and "status: FAILED" in r.stdout
    assert len(json.loads(state.read_text())["calls"][_url(gtf)]) == 4
    assert not (tmp_path / "ref" / gtf).exists()
    assert (tmp_path / "ref" / f"{gtf}.part").stat().st_size > 0   # kept for a rerun

    # a rerun resumes the kept .part and completes
    st = json.loads(state.read_text())
    st["plan"] = {}
    state.write_text(json.dumps(st))
    r = _run(tmp_path, env)
    assert r.returncode == 0, r.stdout + r.stderr
    assert json.loads(state.read_text())["calls"][_url(gtf)][-1]["start"] > 0


def test_bad_attempts_value_is_refused(tmp_path):
    env, _, _ = _setup(tmp_path, {})
    for bad in ("0", "x", ""):
        r = _run(tmp_path, env, "--attempts", bad)
        assert r.returncode == 2
