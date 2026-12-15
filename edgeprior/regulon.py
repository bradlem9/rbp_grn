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

from .runlog import DataCheckError, check_join, log_filter, require_nonempty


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
    n0 = len(p)
    p = p[p["prior"] >= min_event_prior]
    log_filter("regulons", f"(RBP, event) priors >= {min_event_prior}", n0, len(p))
    # every event with a prior comes from the same event table as the isoform map
    ev = p["event_id"].unique()
    mapped = set(iso_map["event_id"])
    check_join(sum(e in mapped for e in ev), len(ev), "events with priors found in isoform map")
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
    log_filter("regulons", f"RBP-isoform pairs with {score_col} >= {prior_threshold}",
               len(iso_priors), len(r))
    if require_sign:
        n0 = len(r)
        r = r[r["sign"] != 0]
        log_filter("regulons", "pairs with a known edge sign", n0, len(r))
    r = r.sort_values(["rbp", score_col], ascending=[True, False])
    if max_size:
        n0 = len(r)
        r = r.groupby("rbp").head(max_size)
        log_filter("regulons", f"pairs within the top {max_size} per RBP", n0, len(r))
    size = r.groupby("rbp")["isoform_id"].transform("size")
    small = sorted(r.loc[size < min_size, "rbp"].unique())
    n0, n_rbp0 = len(r), r["rbp"].nunique()
    r = r[size >= min_size]
    log_filter("regulons", f"RBPs with >= {min_size} members", n_rbp0, r["rbp"].nunique())
    log_filter("regulons", "pairs in regulons of sufficient size", n0, len(r))
    if small:
        print(f"[regulons] too small (<{min_size} members): {small[:20]}"
              + (" ..." if len(small) > 20 else ""))
    return r[["rbp", "isoform_id", "gene_id", "sign", score_col]].rename(
        columns={score_col: "weight"}).reset_index(drop=True)


def annotate_with_coexpression(iso_priors: pd.DataFrame, grn: pd.DataFrame,
                               prior_threshold: float = 0.5, top_frac: float = 1.0,
                               alpha: float = 0.5) -> pd.DataFrame:
    """Combine priors with a co-expression layer (e.g. GRNBoost2 RBP -> isoform-usage
    importances; columns rbp, isoform_id, importance).

    Importance is rank-normalised *within each target* (importances are not
    comparable across targets). Detected = the regulator has an edge to that target and is
    in its top `top_frac` of regulators; top_frac = 1.0 (D22) means every regulator the
    co-expression run reports for that target counts, so low-importance edges to
    low-usage isoforms are kept. Categories: Supported / Data-only / Prior-only
    (Component 1).
    combined = rank_prior^alpha * rank_importance^(1-alpha) (weighted geometric mean)."""
    g = grn.copy()
    # GRN targets legitimately include isoforms without events and regulators without
    # priors, so only total disagreement fails; the overlap is logged (D27).
    check_join(len(set(g["rbp"]) & set(iso_priors["rbp"])), g["rbp"].nunique(),
               "GRN regulators with priors", min_fraction=0.0)
    check_join(len(set(g["isoform_id"]) & set(iso_priors["isoform_id"])),
               g["isoform_id"].nunique(), "GRN target isoforms with priors", min_fraction=0.0)
    g["imp_rank"] = g.groupby("isoform_id")["importance"].rank(pct=True)
    m = iso_priors.merge(g[["rbp", "isoform_id", "importance", "imp_rank"]],
                         on=["rbp", "isoform_id"], how="outer")
    m["prior_rank"] = m["prior"].rank(pct=True)
    # a pair with no co-expression edge has no imp_rank and is never "detected", whatever
    # top_frac is (with top_frac = 1.0, fillna(0) >= 0 would call every prior-only pair
    # detected)
    m["detected"] = m["imp_rank"].notna() & (m["imp_rank"] >= 1 - top_frac)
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
    log_filter("activity", "isoforms with non-constant usage across samples",
               usage.shape[1], int(keep.sum()))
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
    Returns dict(activity, z, p, summary, params) of DataFrames; params records the
    seed and null settings so the run can be reproduced."""
    require_nonempty(regulons, "regulon table")
    Z = _standardise_usage(usage, eps)
    # A tissue expresses only part of each regulon, so partial overlap is expected; only
    # total disagreement (an isoform-ID format mismatch) fails. The fraction is logged.
    members = regulons["isoform_id"].unique()
    check_join(int(np.isin(members, Z.columns).sum()), len(members),
               "regulon member isoforms present in usage data", min_fraction=0.0)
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

    act, zs, ps, summ, skipped = {}, {}, {}, [], []
    for rbp, reg in regulons.groupby("rbp"):
        reg = reg[reg["isoform_id"].isin(col_pos)]
        if len(reg) < min_size:
            skipped.append(f"{rbp} ({len(reg)})")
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
    log_filter("activity", f"regulons with >= {min_size} members in the usage data",
               regulons["rbp"].nunique(), len(act))
    if skipped:
        print(f"[activity] skipped, members present: {skipped[:20]}"
              + (" ..." if len(skipped) > 20 else ""))
    if not act:
        raise DataCheckError(f"no regulon had >= {min_size} members in the usage data")
    to_df = lambda d: pd.DataFrame(d, index=Z.index)
    params = pd.DataFrame([{"seed": seed, "n_perm": n_perm, "weighted": weighted,
                            "min_size": min_size, "eps": eps,
                            "null_bins": "expression decile x isoforms per gene (cap 5)"}])
    return {"activity": to_df(act), "z": to_df(zs), "p": to_df(ps),
            "summary": pd.DataFrame(summ), "params": params}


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
