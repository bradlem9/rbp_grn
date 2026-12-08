"""PWM loading (MEME / CISBP-RNA) and vectorised scanning of RNA sequences."""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .runlog import write_text
from .sequence import one_hot

from numpy.lib.stride_tricks import sliding_window_view


@dataclass
class Motif:
    motif_id: str
    rbp: str
    pwm: np.ndarray          # (w, 4) probabilities, columns A C G U
    source: str = ""

    @property
    def width(self) -> int:
        return self.pwm.shape[0]

    def log_odds(self, pseudocount: float = 0.01, bg: float = 0.25) -> np.ndarray:
        p = (self.pwm + pseudocount) / (1.0 + 4 * pseudocount)
        p = p / p.sum(axis=1, keepdims=True)
        return np.log2(p / bg).astype(np.float32)

    def information_content(self) -> float:
        p = np.clip(self.pwm, 1e-9, 1)
        return float((2 + (p * np.log2(p)).sum(axis=1)).mean())


# --------------------------------------------------------------------------- loaders

def load_meme(path, rbp_map: dict | None = None, source: str = "") -> list[Motif]:
    """Parse a MEME minimal-format file. RBP name = mapping[motif_id] if given,
    else the MOTIF line's alternate name, else motif_id up to the first '_'."""
    rbp_map = rbp_map or {}
    motifs, lines = [], Path(path).read_text().splitlines()
    alphabet = "ACGU"
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith("ALPHABET"):
            alphabet = ln.split("=", 1)[1].strip().replace("T", "U")[:4]
        if ln.startswith("MOTIF"):
            parts = ln.split()
            mid = parts[1]
            alt = parts[2] if len(parts) > 2 else None
            j = i + 1
            while j < len(lines) and "letter-probability" not in lines[j]:
                j += 1
            m = re.search(r"w=\s*(\d+)", lines[j]) if j < len(lines) else None
            if m is None:
                i += 1
                continue
            w = int(m.group(1))
            rows = [list(map(float, lines[j + 1 + k].split()[:4])) for k in range(w)]
            pwm = np.asarray(rows, dtype=np.float64)
            order = [alphabet.index(c) for c in "ACGU"]
            pwm = pwm[:, order]
            pwm = pwm / pwm.sum(axis=1, keepdims=True)
            rbp = rbp_map.get(mid) or alt or mid.split("_")[0]
            motifs.append(Motif(mid, rbp, pwm, source))
            i = j + w
        i += 1
    return motifs


def load_cisbp_dir(pwm_dir, info_table, source: str = "RNAcompete") -> list[Motif]:
    """CISBP-RNA style: one file per motif (`<Motif_ID>.txt`, header Pos A C G U)
    plus an RBP_Information-like table with Motif_ID and RBP_Name columns."""
    info = pd.read_csv(info_table, sep="\t")
    idmap = (info.dropna(subset=["Motif_ID"]).query("Motif_ID != '.'")
             .drop_duplicates("Motif_ID").set_index("Motif_ID")["RBP_Name"].to_dict())
    motifs = []
    for f in sorted(Path(pwm_dir).glob("*.txt")):
        mid = f.stem
        if mid not in idmap:
            continue
        df = pd.read_csv(f, sep="\t")
        if df.shape[0] == 0:
            continue
        cols = [c if c != "T" else "U" for c in df.columns]
        df.columns = cols
        pwm = df[["A", "C", "G", "U"]].to_numpy(dtype=np.float64)
        pwm = pwm / pwm.sum(axis=1, keepdims=True)
        motifs.append(Motif(mid, idmap[mid], pwm, source))
    return motifs


def write_meme(motifs: list[Motif], path) -> None:
    out = ["MEME version 4", "", "ALPHABET= ACGU", "", "strands: +", "",
           "Background letter frequencies", "A 0.25 C 0.25 G 0.25 U 0.25", ""]
    for m in motifs:
        out.append(f"MOTIF {m.motif_id} {m.rbp}")
        out.append(f"letter-probability matrix: alength= 4 w= {m.width} nsites= 20 E= 0")
        out += [" ".join(f"{v:.4f}" for v in row) for row in m.pwm]
        out.append("")
    write_text(path, "\n".join(out))


# --------------------------------------------------------------------------- scanning

class MotifBank:
    """Holds motifs grouped by width so one einsum scores every motif of a width
    against a sequence. `scan` returns per-motif summary statistics."""

    STATS = ("rel_max", "occ", "hits", "density")

    def __init__(self, motifs: list[Motif], pseudocount: float = 0.01,
                 rel_threshold: float = 0.8):
        if not motifs:
            raise ValueError("MotifBank needs at least one motif")
        self.motifs = list(motifs)
        self.rel_threshold = rel_threshold
        self.motif_ids = [m.motif_id for m in self.motifs]
        self.rbps = sorted({m.rbp for m in self.motifs})
        self.motif_rbp = np.array([m.rbp for m in self.motifs])
        self.groups = {}  # width -> (motif indices, (P,w,4) log-odds, min, max)
        by_w: dict[int, list[int]] = {}
        for k, m in enumerate(self.motifs):
            by_w.setdefault(m.width, []).append(k)
        for w, ks in by_w.items():
            lo = np.stack([self.motifs[k].log_odds(pseudocount) for k in ks])
            self.groups[w] = (np.array(ks), lo, lo.min(axis=2).sum(1), lo.max(axis=2).sum(1))

    def subset(self, rbps) -> "MotifBank":
        keep = [m for m in self.motifs if m.rbp in set(rbps)]
        return MotifBank(keep, rel_threshold=self.rel_threshold)

    def scan(self, idx: np.ndarray, want_occ_only: bool = False) -> np.ndarray:
        """Score an integer-encoded sequence. Returns (n_motifs, 4) array of
        [rel_max, occ, hits, density]; occ = log(sum_windows exp(score_nat)) is a
        soft, length-sensitive occupancy. NaN when sequence is shorter than motif."""
        n = len(self.motifs)
        res = np.full((n, 4), np.nan, dtype=np.float64)
        L = idx.shape[0]
        oh = one_hot(idx)
        for w, (ks, lo, mn, mx) in self.groups.items():
            if L < w:
                res[ks, 2] = 0.0
                res[ks, 3] = 0.0
                continue
            win = sliding_window_view(oh, (w, 4))[:, 0]          # (L-w+1, w, 4)
            sc = np.einsum("lwk,pwk->pl", win, lo, optimize=True)  # (P, L-w+1) in bits
            nat = sc * np.log(2.0)
            top = nat.max(axis=1)
            occ = top + np.log(np.exp(nat - top[:, None]).sum(axis=1))
            res[ks, 1] = occ
            if want_occ_only:
                continue
            rel = (sc - mn[:, None]) / np.maximum(mx - mn, 1e-9)[:, None]
            res[ks, 0] = rel.max(axis=1)
            hits = (rel >= self.rel_threshold).sum(axis=1)
            res[ks, 2] = hits
            res[ks, 3] = hits / L * 1000.0
        return res

    def rbp_descriptors(self) -> pd.DataFrame:
        """Motif-profile 'identity' features per RBP (enables transfer to RBPs
        without knockdowns): mean base composition, information content, width."""
        rows = []
        for r in self.rbps:
            ms = [m for m in self.motifs if m.rbp == r]
            comp = np.mean([m.pwm.mean(axis=0) for m in ms], axis=0)
            rows.append({"rbp": r,
                         "rbp__A": comp[0], "rbp__C": comp[1],
                         "rbp__G": comp[2], "rbp__U": comp[3],
                         "rbp__ic": np.mean([m.information_content() for m in ms]),
                         "rbp__width": np.mean([m.width for m in ms]),
                         "rbp__n_motifs": len(ms)})
        return pd.DataFrame(rows).set_index("rbp")
