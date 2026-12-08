"""Knockdown-derived labels for (RBP, event) pairs.

Positive  : event PSI changes on knockdown (|dPSI| >= min_abs_dpsi, FDR < max_fdr)
Negative  : event was testable in both conditions and did not change
            (|dPSI| < neg_max_abs_dpsi)
Unlabeled : untestable events, grey-zone changes, RBPs without knockdown data.
            Untestable events are NEVER treated as negatives.

dPSI is always stored as PSI(knockdown) - PSI(control). So dPSI < 0 means the
RBP normally promotes inclusion of the event's alternative form.

experiments.tsv (one row per knockdown experiment) columns:
    experiment_id, rbp, cell_line, method, kd_efficiency, format, path
  optional:
    kd_is_sample1  (rmats_se; 1 if the knockdown was rMATS sample 1)  default 1
    kd_is_cond2    (suppa;   1 if the knockdown was the 2nd condition) default 1
format is one of: rmats_se | suppa | generic
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .config import LabelConfig
from .runlog import DataCheckError, log_filter


def _bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty_like(pv)
    q[order] = np.clip(ranked, 0, 1)
    out[ok] = q
    return out


def _mean_counts(col: pd.Series) -> np.ndarray:
    def f(x):
        vals = [float(v) for v in str(x).split(",") if v not in ("", "NA", "nan")]
        return np.mean(vals) if vals else np.nan
    return col.map(f).to_numpy()


def rmats_se_event_id(df: pd.DataFrame) -> pd.Series:
    """Convert rMATS SE coordinates to a SUPPA2-style SE event id
    (gene;SE:chr:e1-s2:e2-s3:strand, 1-based) so knockdown results can be
    joined to the Component 2 event table built from SUPPA2."""
    gene = df["GeneID"].astype(str).str.strip('"')
    return (gene + ";SE:" + df["chr"].astype(str) + ":"
            + df["upstreamEE"].astype(int).astype(str) + "-"
            + (df["exonStart_0base"].astype(int) + 1).astype(str) + ":"
            + df["exonEnd"].astype(int).astype(str) + "-"
            + (df["downstreamES"].astype(int) + 1).astype(str) + ":"
            + df["strand"].astype(str))


def load_rmats_se(path, kd_is_sample1: bool = True,
                  min_junction_reads: float = 10.0) -> pd.DataFrame:
    """rMATS SE.MATS.JCEC.txt (or JC) -> event_id, dpsi, fdr, testable."""
    df = pd.read_csv(path, sep="\t")
    ev = rmats_se_event_id(df)
    diff = df["IncLevelDifference"].astype(float).to_numpy()  # sample1 - sample2
    dpsi = diff if kd_is_sample1 else -diff
    cov1 = _mean_counts(df["IJC_SAMPLE_1"]) + _mean_counts(df["SJC_SAMPLE_1"])
    cov2 = _mean_counts(df["IJC_SAMPLE_2"]) + _mean_counts(df["SJC_SAMPLE_2"])
    testable = (cov1 >= min_junction_reads) & (cov2 >= min_junction_reads) & ~np.isnan(dpsi)
    out = pd.DataFrame({"event_id": ev, "dpsi": dpsi,
                        "fdr": df["FDR"].astype(float).to_numpy(),
                        "testable": testable})
    # rMATS can report the same exon triplet more than once (e.g. from overlapping genes);
    # keep the most significant row per event and say how many were collapsed
    dedup = out.sort_values("fdr").drop_duplicates("event_id").reset_index(drop=True)
    log_filter("labels", f"{Path(path).name}: rMATS rows, one per event", len(out), len(dedup))
    return dedup


def load_suppa_dpsi(path, kd_is_cond2: bool = True) -> pd.DataFrame:
    """SUPPA2 diffSplice .dpsi -> event_id, dpsi, fdr (BH over the p-values), testable.
    SUPPA reports dPSI between its two conditions; set kd_is_cond2 so the stored
    value is knockdown - control. Verify the sign on one known event first."""
    df = pd.read_csv(path, sep="\t")
    dcol = [c for c in df.columns if c.endswith("_dPSI")][0]
    pcol = [c for c in df.columns if c.endswith("_p-val")][0]
    d = df[dcol].astype(float).to_numpy()
    d = d if kd_is_cond2 else -d
    p = df[pcol].astype(float).to_numpy()
    out = pd.DataFrame({"event_id": df.index.astype(str), "dpsi": d, "fdr": _bh(p)})
    out["testable"] = ~(np.isnan(d) | np.isnan(p))
    return out


def load_generic(path) -> pd.DataFrame:
    """TSV with event_id, dpsi (KD - control), fdr and optional testable."""
    df = pd.read_csv(path, sep="\t")
    if "testable" not in df:
        df["testable"] = ~(df["dpsi"].isna() | df["fdr"].isna())
    df["testable"] = df["testable"].astype(bool)
    return df[["event_id", "dpsi", "fdr", "testable"]]


def assign_labels(df: pd.DataFrame, cfg: LabelConfig) -> pd.Series:
    pos = df["testable"] & (df["dpsi"].abs() >= cfg.min_abs_dpsi) & (df["fdr"] < cfg.max_fdr)
    neg = df["testable"] & ~pos & (df["dpsi"].abs() < cfg.neg_max_abs_dpsi)
    lab = pd.Series(np.nan, index=df.index)
    lab[pos] = 1.0
    lab[neg] = 0.0
    return lab


def build_labels(experiments: pd.DataFrame, cfg: LabelConfig,
                 base_dir: Path | None = None, verbose: bool = True) -> pd.DataFrame:
    """Load every experiment, label its events, and collapse replicate experiments
    to one row per (rbp, event_id, cell_line).

    Collapsing rule: positive if ANY experiment is positive (knockdown labels are
    dominated by false negatives: incomplete depletion, paralog compensation);
    negative only if every labeled experiment is negative. dPSI is the mean over
    positive experiments (else over all testable ones)."""
    base_dir = Path(base_dir) if base_dir else Path(".")
    frames = []
    n_qc_fail = 0
    for _, ex in experiments.iterrows():
        eff = ex.get("kd_efficiency", np.nan)
        if pd.notna(eff) and float(eff) < cfg.min_kd_efficiency:
            n_qc_fail += 1
            print(f"[labels] skip {ex['experiment_id']} ({ex.get('rbp')}): "
                  f"kd_efficiency={float(eff):.2f} < {cfg.min_kd_efficiency}")
            continue
        path = Path(ex["path"])
        if not path.is_absolute():
            path = base_dir / path
        fmt = str(ex.get("format", "generic")).lower()
        if fmt == "rmats_se":
            flag = ex.get("kd_is_sample1", 1)
            d = load_rmats_se(path, bool(int(1 if pd.isna(flag) else flag)), cfg.min_junction_reads)
        elif fmt == "suppa":
            flag = ex.get("kd_is_cond2", 1)
            d = load_suppa_dpsi(path, bool(int(1 if pd.isna(flag) else flag)))
        elif fmt == "generic":
            d = load_generic(path)
        else:
            raise ValueError(f"unknown format {fmt!r} for {ex['experiment_id']}")
        if len(d) == 0:
            raise DataCheckError(f"{ex['experiment_id']}: result file {path} has no events")
        d["label"] = assign_labels(d, cfg)
        n_test = int(d["testable"].sum())
        n_pos, n_neg = int((d["label"] == 1).sum()), int((d["label"] == 0).sum())
        print(f"[labels] {ex['experiment_id']} ({ex.get('rbp')}, {ex.get('cell_line')}): "
              f"{len(d)} events, {n_test} testable, {n_pos} positive, {n_neg} negative, "
              f"{len(d) - n_pos - n_neg} unlabeled")
        if n_test == 0:
            print(f"[labels] WARNING {ex['experiment_id']}: no testable events; it "
                  f"contributes no labels (check the quantification or rMATS run)")
        for c in ("experiment_id", "rbp", "cell_line", "method"):
            d[c] = ex.get(c, np.nan)
        frames.append(d)
    log_filter("labels", "experiments, knockdown-efficiency QC", len(experiments),
               len(experiments) - n_qc_fail)
    if not frames:
        raise DataCheckError("no knockdown experiments passed QC")
    allx = pd.concat(frames, ignore_index=True)

    keys = ["rbp", "event_id", "cell_line"]
    agg = allx.groupby(keys, sort=False, dropna=False)
    out = pd.DataFrame({
        "label": agg["label"].max(),                     # 1 beats 0 beats NaN
        "n_experiments": agg["experiment_id"].nunique(),
        "testable": agg["testable"].any(),
        "fdr": agg["fdr"].min(),
    })
    pos_dpsi = allx[allx["label"] == 1].groupby(keys, dropna=False)["dpsi"].mean()
    tst_dpsi = allx[allx["testable"]].groupby(keys, dropna=False)["dpsi"].mean()
    out["dpsi"] = pos_dpsi.reindex(out.index)
    out["dpsi"] = out["dpsi"].fillna(tst_dpsi.reindex(out.index))
    out = out.reset_index()
    if verbose:
        vc = out["label"].value_counts(dropna=False).to_dict()
        print(f"[labels] {out['rbp'].nunique()} RBPs, {len(out)} rows; label counts {vc}")
    return out
