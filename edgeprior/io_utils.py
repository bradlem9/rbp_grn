"""Small table I/O helpers (parquet when pyarrow is present, else gzipped TSV)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def _has_parquet() -> bool:
    try:
        import pyarrow  # noqa: F401
        return True
    except ImportError:
        return False


def save_table(df: pd.DataFrame, stem: Path) -> Path:
    """Write df to `stem` + (.parquet | .tsv.gz). Returns the path written."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    if _has_parquet():
        p = stem.with_suffix(".parquet")
        df.to_parquet(p)
    else:
        p = Path(str(stem) + ".tsv.gz")
        df.to_csv(p, sep="\t")
    return p


def load_table(stem: Path) -> pd.DataFrame:
    stem = Path(stem)
    pq = stem.with_suffix(".parquet")
    if pq.exists():
        return pd.read_parquet(pq)
    tsv = Path(str(stem) + ".tsv.gz")
    if tsv.exists():
        return pd.read_csv(tsv, sep="\t", index_col=0)
    raise FileNotFoundError(f"No table found for {stem} (.parquet or .tsv.gz)")


def read_tsv(path, **kw) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", **kw)


def read_list(path) -> list[str]:
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
