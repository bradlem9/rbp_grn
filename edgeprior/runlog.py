"""Run logging, write-only-on-success outputs and data-integrity checks.

Shared by every edgeprior command and data_procurement script, so that each run:

* writes one log, stdout and stderr combined, to ``<log_dir>/<step>_<YYYYmmdd-HHMMSS>.log``
  recording the command line, arguments, inputs, package and tool versions, the git
  commit, every output written, and whether the run succeeded;
* writes each output file (or output directory) under a temporary name in the same
  directory and renames it into place only when it is complete, so a failed run never
  leaves a partial file that looks finished;
* fails loudly when a join, merge or intersect matches nothing or almost nothing, or when
  two inputs disagree on contig names, instead of producing plausible but wrong output.

The near-zero-overlap threshold (``MIN_JOIN_FRACTION``) is a project decision recorded in
docs/decisions.md (D27).
"""
from __future__ import annotations

import contextlib
import datetime as _dt
import getpass
import importlib.metadata as _md
import json
import os
import platform
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

import pandas as pd

# docs/decisions.md D27 (accepted 2026-12-08): a join that matches fewer than this
# fraction of the rows that were expected to match is a failure, not a result.
MIN_JOIN_FRACTION = 0.25

PACKAGES = ("numpy", "pandas", "scipy", "scikit-learn", "joblib", "matplotlib", "lightgbm",
            "shap", "pyarrow", "statsmodels", "requests", "openpyxl", "pyfaidx", "pyBigWig",
            "suppa")

MITO_NAMES = {"chrM", "chrMT", "M", "MT"}


class DataCheckError(RuntimeError):
    """An input-consistency check failed (empty join, contig mismatch, empty output)."""


# --------------------------------------------------------------------------- versions

def package_versions(names=PACKAGES) -> dict:
    out = {"python": platform.python_version()}
    for n in names:
        try:
            out[n] = _md.version(n)
        except _md.PackageNotFoundError:
            out[n] = "not installed"
    return out


def git_commit() -> str:
    """Commit of the repository this code is running from, with a -dirty suffix if the
    working tree has uncommitted changes; 'unknown' when not run from a git checkout or
    when git cannot be run.

    Provenance only: it never fails the step. Inside the pipeline's container the staged
    code resolves to the checkout on BeeGFS, so .git exists, but the image has no git
    (the 2026-12-09 cluster run failed here with PermissionError).
    """
    repo = Path(__file__).resolve().parent.parent
    if not (repo / ".git").exists():
        return "unknown (not a git checkout)"
    try:
        head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                              capture_output=True, text=True)
        if head.returncode != 0:
            return f"unknown (git rev-parse failed: {head.stderr.strip()})"
        dirty = subprocess.run(["git", "-C", str(repo), "status", "--porcelain",
                                "--untracked-files=no"], capture_output=True, text=True)
    except OSError as err:          # git not installed, not executable, or not on PATH
        return f"unknown (git not available: {err.strerror or err})"
    return head.stdout.strip() + ("-dirty" if dirty.stdout.strip() else "")


# --------------------------------------------------------------------------- atomic outputs

def _tmp_name(path: Path) -> str:
    # keep the real suffixes at the end so pandas/matplotlib infer format and compression
    return f".{path.name}.tmp{os.getpid()}{''.join(path.suffixes)}"


@contextlib.contextmanager
def atomic_path(path):
    """Yield a temporary path next to ``path``; rename it to ``path`` only if the block
    finishes without an exception. On failure the temporary file is removed and any
    existing ``path`` is left untouched."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / _tmp_name(path)
    try:
        yield tmp
        if not tmp.exists():
            raise DataCheckError(f"nothing was written to {path}")
        os.replace(tmp, path)
    except BaseException:
        if tmp.exists():
            tmp.unlink()
        raise
    _record_output(path)


@contextlib.contextmanager
def atomic_dir(path):
    """Directory version of :func:`atomic_path`: fill the yielded temporary directory; it
    replaces ``path`` only when the block succeeds. A previous ``path`` is moved aside first
    and deleted only after the new directory is in place."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{path.name}.tmp", dir=path.parent))
    try:
        yield tmp
    except BaseException:
        shutil.rmtree(tmp)
        raise
    old = None
    if path.exists():
        old = path.parent / f".{path.name}.old{os.getpid()}"
        os.replace(path, old)
    os.replace(tmp, path)
    if old is not None:
        shutil.rmtree(old)
    _record_output(path)


def write_tsv(df: pd.DataFrame, path, index: bool = False, allow_empty: bool = False,
              **kw) -> Path:
    """Write a TSV atomically. Refuses to write a header-only table unless allow_empty."""
    if len(df) == 0 and not allow_empty:
        raise DataCheckError(f"refusing to write empty table {path}")
    with atomic_path(path) as tmp:
        df.to_csv(tmp, sep="\t", index=index, **kw)
    return Path(path)


def write_text(path, text: str) -> Path:
    with atomic_path(path) as tmp:
        Path(tmp).write_text(text)
    return Path(path)


# --------------------------------------------------------------------------- checks

def log_filter(step: str, what: str, n_in: int, n_out: int) -> None:
    """One line per filtering step: counts in, kept and removed."""
    print(f"[{step}] {what}: {n_in} in, {n_out} kept, {n_in - n_out} removed")


def check_join(n_matched: int, n_expected: int, what: str,
               min_fraction: float = MIN_JOIN_FRACTION) -> float:
    """Fail when a join matches nothing, or less than ``min_fraction`` of the rows that
    should have matched. Returns the matched fraction."""
    frac = n_matched / n_expected if n_expected else 0.0
    print(f"[check] {what}: {n_matched}/{n_expected} matched ({frac:.1%})")
    if n_expected == 0:
        raise DataCheckError(f"{what}: nothing to match (0 expected rows)")
    if n_matched == 0 or frac < min_fraction:
        raise DataCheckError(
            f"{what}: only {n_matched}/{n_expected} ({frac:.1%}) matched, below the "
            f"{min_fraction:.0%} minimum (docs/decisions.md D27). Usually an ID or naming "
            f"mismatch between inputs (annotation release, contig names, symbols).")
    return frac


def check_contigs(a, b, name_a: str, name_b: str) -> set:
    """Report contig-name agreement between two inputs, including the mitochondrial
    contig, and fail if they share none. Returns the shared contigs."""
    a, b = {str(x) for x in a}, {str(x) for x in b}
    shared = a & b
    only_a, only_b = sorted(a - b), sorted(b - a)
    print(f"[check] contigs: {len(shared)} shared between {name_a} ({len(a)}) and "
          f"{name_b} ({len(b)})")
    if only_a:
        print(f"[check]   only in {name_a} ({len(only_a)}): {only_a[:10]}")
    if only_b:
        print(f"[check]   only in {name_b} ({len(only_b)}): {only_b[:10]}")
    mito_a, mito_b = a & MITO_NAMES, b & MITO_NAMES
    if mito_a and mito_b and not (mito_a & mito_b):
        print(f"[check]   WARNING mitochondrial contig named {sorted(mito_a)} in {name_a} "
              f"but {sorted(mito_b)} in {name_b}")
    if not shared:
        raise DataCheckError(f"no contig names shared between {name_a} and {name_b}: "
                             f"e.g. {sorted(a)[:3]} vs {sorted(b)[:3]}")
    return shared


def require_nonempty(df: pd.DataFrame, what: str) -> pd.DataFrame:
    if len(df) == 0:
        raise DataCheckError(f"{what} is empty")
    return df


# --------------------------------------------------------------------------- run log

class _Tee:
    def __init__(self, stream, fh):
        self.stream, self.fh = stream, fh

    def write(self, s):
        self.stream.write(s)
        self.fh.write(s)
        return len(s)

    def flush(self):
        self.stream.flush()
        self.fh.flush()

    def isatty(self):
        return False

    def __getattr__(self, name):
        return getattr(self.stream, name)


_ACTIVE: list = []   # stack of open RunLog objects; outputs are recorded on the innermost


def _record_output(path: Path) -> None:
    # files written inside an atomic_dir's temporary directory are reported via the
    # directory itself, not under their temporary paths
    if _ACTIVE and not any(part.startswith(".") and ".tmp" in part
                           for part in Path(path).parts[:-1]):
        _ACTIVE[-1].outputs.append(Path(path))


def _describe(p: Path) -> str:
    if not p.exists():
        return f"{p}  (missing)"
    if p.is_dir():
        n = sum(1 for _ in p.rglob("*") if _.is_file())
        return f"{p}/  ({n} files)"
    return f"{p}  ({p.stat().st_size:,} bytes)"


class RunLog:
    def __init__(self, path: Path):
        self.path = path
        self.outputs: list[Path] = []


@contextlib.contextmanager
def run_log(step: str, args=None, inputs=(), log_dir="logs", extra: dict | None = None):
    """Log one run of ``step``. Everything printed to stdout or stderr inside the block is
    also written to the log. Outputs written with atomic_path/atomic_dir/write_tsv are
    recorded automatically; others can be appended to ``log.outputs``."""
    log_dir = Path(log_dir)
    log_dir.mkdir(parents=True, exist_ok=True)
    stamp = _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = log_dir / f"{step}_{stamp}.log"
    if path.exists():                                   # same step started in the same second
        path = log_dir / f"{step}_{stamp}_{os.getpid()}.log"
    fh = open(path, "w", buffering=1)
    log = RunLog(path)
    old_out, old_err = sys.stdout, sys.stderr
    sys.stdout, sys.stderr = _Tee(old_out, fh), _Tee(old_err, fh)
    _ACTIVE.append(log)
    t0 = time.time()
    argd = vars(args) if args is not None and hasattr(args, "__dict__") else (args or {})
    argd = {k: v for k, v in argd.items() if not callable(v)}
    header = {
        "step": step,
        "started": _dt.datetime.now().isoformat(timespec="seconds"),
        "command": " ".join(shlex.quote(x) for x in sys.argv),
        "cwd": os.getcwd(),
        "host": socket.gethostname(),
        "user": getpass.getuser(),
        "git_commit": git_commit(),
        "arguments": argd,
        "versions": package_versions(),
    }
    if extra:
        header.update(extra)
    print(f"===== {step} =====")
    print(json.dumps(header, indent=2, default=str))
    ins = [Path(p) for p in inputs if p]
    if ins:
        print("inputs:")
        for p in ins:
            print("  " + _describe(p))
    status = "FAILED"
    try:
        yield log
        status = "OK"
    except BaseException:
        traceback.print_exc()
        raise
    finally:
        print("outputs:" if log.outputs else "outputs: none recorded")
        for p in dict.fromkeys(log.outputs):
            print("  " + _describe(p))
        print(f"status: {status}  ({time.time() - t0:.1f} s)  log: {path}")
        _ACTIVE.remove(log)
        sys.stdout, sys.stderr = old_out, old_err
        fh.close()
