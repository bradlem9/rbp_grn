"""From event-level priors to signed RBP regulons and regulon activity.

Sign conventions
  * iso_map.sign = +1 if the isoform carries the event's alternative (inclusion)
    form, -1 if it carries the exclusion form (Component 2 output).
  * An RBP "promotes inclusion" of an event when knocking it down lowers PSI
    (dPSI_KD < 0).
  * Edge sign (RBP -> isoform) = promotes_inclusion(+1/-1) x iso_map.sign, i.e.
    +1 means the isoform's usage is expected to rise with RBP activity.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def event_direction(priors: pd.DataFrame) -> pd.DataFrame:
    """Add `direction` (+1 promotes inclusion / -1 promotes skipping / 0 unknown)
    and `direction_conf` (0-1). Observed knockdown dPSI is used for training
    RBPs' positive pairs; the direction model otherwise. Held-out RBPs never use
    observed labels, so they stay clean for validation."""
    p = priors.copy()
    d = np.zeros(len(p))
    conf = np.zeros(len(p))
    if "p_promotes_inclusion" in p:
        pi = p["p_promotes_inclusion"].to_numpy(dtype=float)
        ok = ~np.isnan(pi)
        d[ok] = np.sign(pi[ok] - 0.5)
        conf[ok] = np.abs(2 * pi[ok] - 1)
    if {"observed_label", "observed_dpsi"} <= set(p.columns):
        use = (p["observed_label"] == 1) & p["observed_dpsi"].notna()
        if "heldout_rbp" in p:
            use &= ~p["heldout_rbp"].astype(bool)
        use = use.to_numpy()
        d[use] = -np.sign(p.loc[use, "observed_dpsi"].to_numpy())
        conf[use] = 1.0
    p["direction"], p["direction_conf"] = d, conf
    return p


def event_priors_to_isoforms(priors: pd.DataFrame, iso_map: pd.DataFrame,
                             agg: str = "max", min_event_prior: float = 0.0) -> pd.DataFrame:
    """Map (rbp, event) priors onto isoforms through the event/isoform table.

    agg='max'      isoform prior = strongest single event (conservative default)
    agg='noisy_or' 1 - prod(1 - p) over the isoform's events (grows with #events)
    """
    p = event_direction(priors)
    p = p[p["prior"] >= min_event_prior]
    m = p.merge(iso_map[["event_id", "isoform_id", "gene_id", "sign"]]
                .rename(columns={"gene_id": "iso_gene_id"}), on="event_id")
    m["edge_dir"] = m["direction"] * m["sign"]
    m["signed"] = m["prior"] * m["edge_dir"] * m["direction_conf"]
    m["log1m"] = np.log1p(-np.clip(m["prior"], 0, 1 - 1e-12))
    g = m.groupby(["rbp", "isoform_id"], sort=False)
    out = pd.DataFrame({
        "gene_id": g["iso_gene_id"].first(),
        "prior_max": g["prior"].max(),
        "prior_noisy_or": 1 - np.exp(g["log1m"].sum()),
        "signed_support": g["signed"].sum(),
        "prior_sum": g["prior"].sum(),
        "n_events": g["event_id"].nunique(),
    })
    top = m.loc[g["prior"].idxmax()].set_index(["rbp", "isoform_id"])
    out["top_event"] = top["event_id"]
    for c in ("direct_binding", "has_training_data", "heldout_rbp"):
        if c in top:
            out[c] = top[c]
    out["prior"] = out["prior_max"] if agg == "max" else out["prior_noisy_or"]
    out["sign"] = np.sign(out["signed_support"]).astype(int)
    out["sign_conf"] = (out["signed_support"].abs() / out["prior_sum"].clip(lower=1e-12))
    return out.reset_index().sort_values(["rbp", "prior"], ascending=[True, False])


def build_regulons(iso_priors: pd.DataFrame, prior_threshold: float = 0.5,
                   min_size: int = 5, max_size: int | None = None,
                   require_sign: bool = True, score_col: str = "prior") -> pd.DataFrame:
    """Long table rbp, isoform_id, gene_id, sign, weight for regulon members."""
    r = iso_priors[iso_priors[score_col] >= prior_threshold]
    if require_sign:
        r = r[r["sign"] != 0]
    r = r.sort_values([ "rbp", score_col], ascending=[True, False])
    if max_size:
        r = r.groupby("rbp").head(max_size)
    size = r.groupby("rbp")["isoform_id"].transform("size")
    r = r[size >= min_size]
    return r[["rbp", "isoform_id", "gene_id", "sign", score_col]].rename(
        columns={score_col: "weight"}).reset_index(drop=True)


def annotate_with_coexpression(iso_priors: pd.DataFrame, grn: pd.DataFrame,
                               prior_threshold: float = 0.5, top_frac: float = 0.1,
                               alpha: float = 0.5) -> pd.DataFrame:
    """Combine priors with a co-expression layer (e.g. GRNBoost2 RBP -> isoform-usage
    importances; columns rbp, isoform_id, importance).

    Importance is rank-normalised *within each target* (importances are not
    comparable across targets). Detected = in the top `top_frac` of regulators for
    that target. Categories: Supported / Data-only / Prior-only (Component 1).
    combined = rank_prior^alpha * rank_importance^(1-alpha) (weighted geometric mean)."""
    g = grn.copy()
    g["imp_rank"] = g.groupby("isoform_id")["importance"].rank(pct=True)
    m = iso_priors.merge(g[["rbp", "isoform_id", "importance", "imp_rank"]],
                         on=["rbp", "isoform_id"], how="outer")
    m["prior_rank"] = m["prior"].rank(pct=True)
    m["detected"] = m["imp_rank"].fillna(0) >= 1 - top_frac
    m["prior_hi"] = m["prior"].fillna(0) >= prior_threshold
    m["category"] = np.select(
        [m["detected"] & m["prior_hi"], m["detected"], m["prior_hi"]],
        ["Supported", "Data-only", "Prior-only"], default="")
    m["combined"] = (m["prior_rank"].fillna(0) ** alpha) * (m["imp_rank"].fillna(0) ** (1 - alpha))
    return m[m["category"] != ""].sort_values("combined", ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------- activity

def _standardise_usage(usage: pd.DataFrame, eps: float) -> pd.DataFrame:
    u = usage.clip(eps, 1 - eps)
    lg = np.log(u / (1 - u))
    sd = lg.std(axis=0, ddof=1)
    keep = sd > 1e-8
    z = (lg.loc[:, keep] - lg.loc[:, keep].mean(axis=0)) / sd[keep]
    return z


def _null_bins(cols, usage, iso_expr, iso_gene, n_bins=10):
    if iso_expr is not None:
        level = np.log1p(iso_expr.reindex(columns=cols)).mean(axis=0)
    else:
        level = usage.reindex(columns=cols).mean(axis=0)
    q = pd.qcut(level.rank(method="first"), q=min(n_bins, len(cols)), labels=False)
    if iso_gene is not None:
        n_iso = iso_gene.groupby(iso_gene).transform("size")
        k = n_iso.reindex(cols).fillna(1).clip(upper=5).astype(int)
    else:
        k = pd.Series(1, index=cols)
    return (q.astype(int).astype(str) + "_" + k.astype(str)).to_numpy()


def regulon_activity(usage: pd.DataFrame, regulons: pd.DataFrame,
                     iso_expr: pd.DataFrame | None = None, iso_gene: pd.Series | None = None,
                     n_perm: int = 200, weighted: bool = True, min_size: int = 5,
                     eps: float = 0.01, seed: int = 0) -> dict:
    """Per-sample (or per-metacell) signed regulon activity (Component 7, idea 8).

    usage   : samples x isoforms usage fractions (isoform TPM / gene TPM)
    activity: weighted mean z(logit usage) of positive-sign members minus that of
              negative-sign members (one-sided sets fall back to +/- their mean).
    null    : random isoform sets of identical size and sign split, each member
              drawn from the same bin of (expression decile x isoforms-per-gene).
    Returns dict(activity, z, p, summary) of DataFrames."""
    Z = _standardise_usage(usage, eps)
    cols = np.array(Z.columns)
    col_pos = {c: i for i, c in enumerate(cols)}
    Zv = Z.to_numpy()
    bins = _null_bins(cols, usage, iso_expr, iso_gene)
    pools = {b: np.nonzero(bins == b)[0] for b in np.unique(bins)}
    rng = np.random.default_rng(seed)

    def score(ip, wp, ineg, wn):
        a = np.zeros(Zv.shape[0])
        if len(ip):
            a += Zv[:, ip] @ wp / wp.sum()
        if len(ineg):
            a -= Zv[:, ineg] @ wn / wn.sum()
        return a

    act, zs, ps, summ = {}, {}, {}, []
    for rbp, reg in regulons.groupby("rbp"):
        reg = reg[reg["isoform_id"].isin(col_pos)]
        if len(reg) < min_size:
            continue
        idx = reg["isoform_id"].map(col_pos).to_numpy()
        w = reg["weight"].to_numpy(float) if weighted else np.ones(len(reg))
        s = reg["sign"].to_numpy()
        ip, ineg = idx[s > 0], idx[s < 0]
        wp, wn = w[s > 0], w[s < 0]
        obs = score(ip, wp, ineg, wn)
        null = np.empty((n_perm, Zv.shape[0]))
        for k in range(n_perm):
            draw = np.empty(len(idx), dtype=int)
            for b in np.unique(bins[idx]):
                sel = np.nonzero(bins[idx] == b)[0]
                pool = pools[b]
                draw[sel] = rng.choice(pool, size=len(sel), replace=len(pool) < len(sel))
            null[k] = score(draw[s > 0], wp, draw[s < 0], wn)
        mu, sd = null.mean(0), null.std(0, ddof=1) + 1e-12
        act[rbp] = obs
        zs[rbp] = (obs - mu) / sd
        ps[rbp] = (1 + (np.abs(null - mu) >= np.abs(obs - mu)).sum(0)) / (n_perm + 1)
        summ.append({"rbp": rbp, "size": len(reg), "n_pos": int((s > 0).sum()),
                     "n_neg": int((s < 0).sum()), "activity_sd": float(obs.std())})
    to_df = lambda d: pd.DataFrame(d, index=Z.index)
    return {"activity": to_df(act), "z": to_df(zs), "p": to_df(ps),
            "summary": pd.DataFrame(summ)}


def activity_vs_expression(activity: pd.DataFrame, rbp_expr: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation of regulon activity with the RBP's own mRNA level.
    Discordance is informative (post-translational control, AS-NMD autoregulation)."""
    rows = []
    for r in activity.columns:
        if r in rbp_expr.columns:
            x = activity[r]
            y = rbp_expr.loc[activity.index, r]
            rho, p = spearmanr(x, y)
            rows.append({"rbp": r, "spearman_rho": rho, "p": p})
    return pd.DataFrame(rows)
