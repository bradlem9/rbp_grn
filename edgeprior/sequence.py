"""Sequence encoding, composition and dinucleotide-preserving shuffles.

All sequences are treated as RNA in transcript orientation (T is read as U).
Regions on the minus strand must already be reverse-complemented upstream
(Component 2 extracts them from the genome FASTA in transcript orientation).
"""
from __future__ import annotations

import numpy as np

_LUT = np.full(256, -1, dtype=np.int8)
for _i, _c in enumerate("ACGU"):
    _LUT[ord(_c)] = _i
    _LUT[ord(_c.lower())] = _i
_LUT[ord("T")] = 3
_LUT[ord("t")] = 3


def encode(seq: str) -> np.ndarray:
    """Integer-encode (A=0,C=1,G=2,U/T=3, anything else=-1)."""
    return _LUT[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def one_hot(idx: np.ndarray) -> np.ndarray:
    """(L,) int codes -> (L,4) float32 one-hot. Ambiguous bases are all-zero rows,
    so they contribute nothing to a log-odds window score."""
    oh = np.zeros((idx.shape[0], 4), dtype=np.float32)
    ok = idx >= 0
    oh[np.nonzero(ok)[0], idx[ok]] = 1.0
    return oh


def gc_content(idx: np.ndarray) -> float:
    ok = idx >= 0
    if not ok.any():
        return np.nan
    return float(np.isin(idx[ok], (1, 2)).mean())


def dinuc_shuffle(idx: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Shuffle preserving exact dinucleotide counts (Altschul-Erickson style
    Eulerian walk; same construction as the DeepLIFT/ushuffle reference).
    Operates on integer codes; -1 (N) is treated as its own symbol."""
    n = idx.shape[0]
    if n < 3:
        return idx.copy()
    chars, tokens = np.unique(idx, return_inverse=True)
    nxt = []
    for t in range(len(chars)):
        nxt.append(np.nonzero(tokens[:-1] == t)[0] + 1)
    for t in range(len(chars)):
        m = len(nxt[t])
        if m > 1:
            order = np.arange(m)
            order[:-1] = rng.permutation(m - 1)  # keep last out-edge fixed
            nxt[t] = nxt[t][order]
    counters = np.zeros(len(chars), dtype=np.int64)
    out = np.empty(n, dtype=tokens.dtype)
    pos = 0
    out[0] = tokens[0]
    for j in range(1, n):
        t = tokens[pos]
        pos = nxt[t][counters[t]]
        counters[t] += 1
        out[j] = tokens[pos]
    return chars[out]


def dinuc_counts(idx: np.ndarray) -> np.ndarray:
    ok = (idx[:-1] >= 0) & (idx[1:] >= 0)
    c = np.zeros((4, 4), dtype=np.int64)
    np.add.at(c, (idx[:-1][ok], idx[1:][ok]), 1)
    return c
