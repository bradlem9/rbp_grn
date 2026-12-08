"""Leakage-aware evaluation of the edge prior.

Split schemes (planning doc, Component 3 evaluation):
  rbp        held-out RBPs (the prior never saw the test RBPs)
  gene       held-out genes (no shared events / paralogous exons across folds
             beyond what gene grouping removes)
  chrom      held-out chromosomes (stricter against paralogs)
  rbp_gene   held-out RBPs AND held-out genes simultaneously; train rows that
             share either an RBP or a gene with the test fold are dropped
  cell_line  train on the other cell line(s), test on one (K562 <-> HepG2)

Metrics: AUPRC (primary; labels are highly imbalanced), AUROC, precision at
fixed recall, Brier score and expected calibration error. Unsupervised
baselines (PWM-only, random, any external column such as DeepRiPe or GRNBoost2
importance) are scored on exactly the same test rows.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import (average_precision_score, brier_score_loss,
                             precision_recall_curve, roc_auc_score)

from .config import ModelConfig
from .model import EdgePriorModel

RECALLS = (0.1, 0.25, 0.5)


def expected_calibration_error(y, p, n_bins: int = 10) -> float:
    y, p = np.asarray(y), np.asarray(p)
    bins = np.clip((p * n_bins).astype(int), 0, n_bins - 1)
    ece = 0.0
    for b in range(n_bins):
        m = bins == b
        if m.any():
            ece += m.mean() * abs(y[m].mean() - p[m].mean())
    return float(ece)


def classification_metrics(y, s, calibrated: bool = True) -> dict:
    y, s = np.asarray(y).astype(int), np.asarray(s, dtype=float)
    ok = ~np.isnan(s)
    y, s = y[ok], s[ok]
    out = {"n": int(len(y)), "n_pos": int(y.sum()),
           "base_rate": float(y.mean()) if len(y) else np.nan}
    if len(np.unique(y)) < 2:
        return out
    out["auprc"] = float(average_precision_score(y, s))
    out["auroc"] = float(roc_auc_score(y, s))
    prec, rec, _ = precision_recall_curve(y, s)
    for r in RECALLS:
        out[f"precision@recall{r}"] = float(prec[rec >= r].max())
    if calibrated:
        out["brier"] = float(brier_score_loss(y, np.clip(s, 0, 1)))
        out["ece"] = expected_calibration_error(y, np.clip(s, 0, 1))
    return out


def calibration_table(y, p, n_bins: int = 10) -> pd.DataFrame:
    y, p = np.asarray(y), np.asarray(p)
    bins = np.clip((p * n_bins).astype(int), 0, n_bins - 1)
    df = pd.DataFrame({"bin": bins, "y": y, "p": p})
    t = df.groupby("bin").agg(n=("y", "size"), mean_pred=("p", "mean"), frac_pos=("y", "mean"))
    t["bin_lo"] = t.index / n_bins
    t["bin_hi"] = (t.index + 1) / n_bins
    return t.reset_index(drop=True)


def _group_folds(groups: pd.Series, n: int, seed: int) -> pd.Series:
    uniq = pd.Series(groups.unique())
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(uniq))
    fold_of = dict(zip(uniq.iloc[order], np.arange(len(uniq)) % n))
    return groups.map(fold_of)


def make_splits(meta: pd.DataFrame, scheme: str, n_splits: int = 5, seed: int = 0):
    """Yield (fold_name, train_mask, test_mask) boolean arrays over meta rows."""
    if scheme in ("rbp", "gene", "chrom"):
        col = {"rbp": "rbp", "gene": "gene_id", "chrom": "chrom"}[scheme]
        f = _group_folds(meta[col].astype(str), n_splits, seed).to_numpy()
        for k in range(n_splits):
            yield f"{scheme}{k}", f != k, f == k
    elif scheme == "rbp_gene":
        fr = _group_folds(meta["rbp"].astype(str), n_splits, seed).to_numpy()
        fg = _group_folds(meta["gene_id"].astype(str), n_splits, seed + 1).to_numpy()
        for k in range(n_splits):
            yield f"rbp_gene{k}", (fr != k) & (fg != k), (fr == k) & (fg == k)
    elif scheme == "cell_line":
        for c in sorted(meta["cell_line"].dropna().unique()):
            te = (meta["cell_line"] == c).to_numpy()
            yield f"test_{c}", ~te, te
    else:
        raise ValueError(f"unknown split scheme {scheme!r}")


def baseline_scores(X: pd.DataFrame, extra: list[str] | None = None,
                    seed: int = 0) -> pd.DataFrame:
    b = pd.DataFrame(index=X.index)
    if "all__occ_z_max" in X:
        b["pwm_occ_z_max"] = X["all__occ_z_max"]
    rel = [c for c in X.columns if c.endswith("__rel_max")]
    if rel:
        b["pwm_rel_max"] = X[rel].max(axis=1)
    b["random"] = np.random.default_rng(seed).random(len(X))
    for c in extra or []:
        if c in X:
            b[c] = X[c]
    return b


def cross_validate(X: pd.DataFrame, y, meta: pd.DataFrame, model_cfg: ModelConfig,
                   scheme: str = "rbp", n_splits: int = 5, extra_baselines=None,
                   drop_features: list[str] | None = None, verbose: bool = True):
    """Returns (fold_metrics, oof_predictions). `drop_features` supports ablations
    (e.g. drop all ext__ columns, or all channel-specific columns)."""
    y = np.asarray(y).astype(int)
    feats = [c for c in X.columns if not drop_features or
             not any(c.startswith(d) or c == d for d in drop_features)]
    base = baseline_scores(X, extra_baselines, model_cfg.seed)
    rows, oof = [], []
    for name, tr, te in make_splits(meta, scheme, n_splits, model_cfg.seed):
        if tr.sum() == 0 or te.sum() == 0 or len(np.unique(y[tr])) < 2:
            continue
        m = EdgePriorModel(model_cfg).fit(X.loc[tr, feats], y[tr], groups=meta.loc[tr, "gene_id"])
        p = m.predict_proba(X.loc[te, feats])
        rows.append({"fold": name, "method": "edge_prior",
                     **classification_metrics(y[te], p, calibrated=True)})
        for b in base.columns:
            rows.append({"fold": name, "method": b,
                         **classification_metrics(y[te], base.loc[te, b], calibrated=False)})
        o = meta.loc[te].copy()
        o["y"], o["p_edge_prior"], o["fold"] = y[te], p, name
        for b in base.columns:
            o[f"score_{b}"] = base.loc[te, b].to_numpy()
        oof.append(o)
        if verbose:
            r = rows[-len(base.columns) - 1]
            print(f"[cv:{scheme}] {name}: n={r['n']} pos={r['n_pos']} "
                  f"AUPRC={r.get('auprc', np.nan):.3f} (base rate {r['base_rate']:.3f})")
    fm = pd.DataFrame(rows)
    oof = pd.concat(oof) if oof else pd.DataFrame()
    if len(oof):  # pooled out-of-fold row per method
        pooled = [{"fold": "pooled", "method": "edge_prior",
                   **classification_metrics(oof["y"], oof["p_edge_prior"], True)}]
        for b in base.columns:
            pooled.append({"fold": "pooled", "method": b,
                           **classification_metrics(oof["y"], oof[f"score_{b}"], False)})
        fm = pd.concat([fm, pd.DataFrame(pooled)], ignore_index=True)
    return fm, oof


def summarize(fold_metrics: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in fold_metrics.columns if c not in ("fold", "method", "n", "n_pos")]
    per = fold_metrics[fold_metrics["fold"] != "pooled"]
    s = per.groupby("method")[cols].agg(["mean", "std"])
    s.columns = [f"{a}_{b}" for a, b in s.columns]
    return s.sort_values("auprc_mean", ascending=False) if "auprc_mean" in s else s
