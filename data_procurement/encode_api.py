"""Minimal ENCODE REST helper (https://www.encodeproject.org/help/rest-api/).
No authentication is needed for released data."""
from __future__ import annotations

import hashlib
import time
from pathlib import Path

import requests

BASE = "https://www.encodeproject.org"
HEADERS = {"Accept": "application/json"}


def search(params: dict, fields: list[str] | None = None, retries: int = 4) -> list[dict]:
    """GET /search/ with limit=all; `params` values may be lists (OR semantics)."""
    q = [("format", "json"), ("limit", "all")]
    for k, v in params.items():
        for vv in (v if isinstance(v, (list, tuple)) else [v]):
            q.append((k, vv))
    for f in fields or []:
        q.append(("field", f))
    for attempt in range(retries):
        r = requests.get(f"{BASE}/search/", params=q, headers=HEADERS, timeout=300)
        if r.status_code == 404:          # ENCODE returns 404 for "no results"
            return []
        if r.ok:
            return r.json().get("@graph", [])
        time.sleep(2 ** attempt)
    r.raise_for_status()
    return []


def dig(obj, path: str, default=None):
    """Nested get: dig(x, 'target.label'). Lists are mapped element-wise."""
    cur = obj
    for part in path.split("."):
        if isinstance(cur, list):
            cur = [c.get(part) if isinstance(c, dict) else None for c in cur]
        elif isinstance(cur, dict):
            cur = cur.get(part, default)
        else:
            return default
    return cur


def download(href: str, dest: Path, md5: str | None = None, retries: int = 4) -> Path:
    """Download an ENCODE file (href like /files/ENCFF.../@@download/ENCFF....tsv)."""
    dest = Path(dest)
    md5 = md5 if isinstance(md5, str) and md5 else None
    if dest.exists() and (md5 is None or _md5(dest) == md5):
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(retries):
        try:
            with requests.get(BASE + href, stream=True, timeout=600) as r:
                r.raise_for_status()
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
            if md5 and _md5(tmp) != md5:
                raise IOError(f"md5 mismatch for {dest.name}")
            tmp.rename(dest)
            return dest
        except Exception as e:  # noqa: BLE001
            if attempt == retries - 1:
                raise
            print(f"  retry {dest.name}: {e}")
            time.sleep(2 ** attempt)
    return dest


def _md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
