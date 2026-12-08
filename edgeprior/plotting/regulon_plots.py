"""Regulon and regulon-activity figures (Component 7, idea 8)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist
from scipy.stats import kruskal, mannwhitneyu, spearmanr

from ..runlog import write_tsv
from .common import (DIVERGING, GROUP_COLORS, SIGN_COLORS, Gallery, bh, label_every, plt)
from ..regulon import _standardise_usage


# --------------------------------------------------------------------------- loading

def _read(p, **kw):
    p = Path(p)
    return pd.read_csv(p, sep="\t", **kw) if p.exists() else None


def load_regulon_dir(d) -> dict:
    d = Path(d)
    out = {"activity": _read(d / "activity_activity.tsv", index_col=0),
           "z": _read(d / "activity_z.tsv", index_col=0),
           "p": _read(d / "activity_p.tsv", index_col=0),
           "summary": _read(d / "activity_summary.tsv"),
           "regulons": _read(d / "regulons.tsv"),
           "isoform_priors": _read(d / "isoform_priors.tsv"),
           "edges": _read(d / "edges_annotated.tsv")}
    if out["summary"] is not None:
        out["summary"] = out["summary"].drop(columns=[c for c in out["summary"].columns
                                                      if c.startswith("Unnamed")])
    for k in ("activity", "z", "p"):
        if out[k] is not None:
            out[k].index = out[k].index.astype(str)
    return out


def _order(M: np.ndarray, axis: int = 0) -> np.ndarray:
    """Leaf order from average-linkage clustering on correlation distance."""
    X = M if axis == 0 else M.T
    if X.shape[0] < 3:
        return np.arange(X.shape[0])
    X = np.nan_to_num(X)
    X = X + 1e-9 * np.random.default_rng(0).normal(size=X.shape)   # avoid zero-variance rows
    return leaves_list(linkage(pdist(X, "correlation"), "average"))


def _groups(meta: pd.DataFrame | None, group_col: str | None, index) -> pd.Series | None:
    if meta is None or not group_col:
        return None
    g = meta[group_col].reindex(index)
    return g if g.notna().any() else None


def _group_palette(groups: pd.Series) -> dict:
    levels = list(pd.unique(groups.dropna()))
    return {g: GROUP_COLORS[i % len(GROUP_COLORS)] for i, g in enumerate(levels)}


# --------------------------------------------------------------------------- regulon structure

def fig_regulon_sizes(summary: pd.DataFrame, max_rbps: int = 80):
    s = summary.sort_values("size").tail(max_rbps)
    fig, ax = plt.subplots(figsize=(6, max(3, 0.18 * len(s) + 1.2)))
    y = np.arange(len(s))
    ax.barh(y, s["n_pos"], color=SIGN_COLORS[1], label="usage ↑ with RBP activity")
    ax.barh(y, s["n_neg"], left=s["n_pos"], color=SIGN_COLORS[-1],
            label="usage ↓ with RBP activity")
    label_every(ax, list(s["rbp"]))
    ax.set(xlabel="Isoforms in regulon (present in usage data)", title="Regulon size and sign balance")
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


def fig_prior_distribution(ip: pd.DataFrame, threshold: float):
    grp = np.where(ip.get("heldout_rbp", False) == True, "held-out RBP",  # noqa: E712
                   np.where(ip.get("has_training_data", False) == True, "trained RBP",  # noqa: E712
                            "no knockdown"))
    ip = ip.assign(group=grp)
    cols = {"trained RBP": "#0072B2", "held-out RBP": "#E69F00", "no knockdown": "#009E73"}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    for g, c in cols.items():
        v = ip.loc[ip["group"] == g, "prior"]
        if len(v):
            a1.hist(v, bins=50, range=(0, 1), histtype="step", lw=1.8, color=c,
                    label=f"{g} ({ip.loc[ip['group'] == g, 'rbp'].nunique()} RBPs)")
    a1.axvline(threshold, ls="--", color="black", lw=1)
    a1.set_yscale("log")
    a1.set(xlabel="Isoform-level prior", ylabel="RBP–isoform pairs",
           title="Prior distribution (dashed = regulon threshold)")
    a1.legend()
    n = (ip[ip["prior"] >= threshold].groupby(["rbp", "group"]).size()
         .reset_index(name="n").sort_values("n"))
    a2.scatter(np.arange(len(n)), n["n"], c=[cols[g] for g in n["group"]], s=14)
    a2.set_yscale("log")
    a2.set(xlabel="RBPs (ranked)", ylabel=f"Isoforms with prior ≥ {threshold}",
           title="Candidate regulon size per RBP")
    fig.tight_layout()
    return fig


def fig_edge_categories(edges: pd.DataFrame, max_rbps: int = 60):
    t = edges.groupby(["rbp", "category"]).size().unstack(fill_value=0)
    cats = [c for c in ("Supported", "Data-only", "Prior-only") if c in t]
    t = t[cats]
    t = t.loc[t.sum(axis=1).sort_values().tail(max_rbps).index]
    colors = {"Supported": "#009E73", "Data-only": "#E69F00", "Prior-only": "#56B4E9"}
    fig, ax = plt.subplots(figsize=(6.5, max(3, 0.18 * len(t) + 1.2)))
    left = np.zeros(len(t))
    for c in cats:
        ax.barh(np.arange(len(t)), t[c], left=left, color=colors[c], label=c)
        left += t[c].to_numpy()
    label_every(ax, list(t.index))
    ax.set(xlabel="RBP → isoform edges", title="Prior vs co-expression support")
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- activity

def fig_activity_heatmap(z: pd.DataFrame, groups: pd.Series | None, clip: float = 3.0,
                         max_samples: int = 500):
    Z = z.copy()
    if len(Z) > max_samples:
        Z = Z.sample(max_samples, random_state=0)
    rbp_order = _order(Z.to_numpy(), axis=1)
    if groups is not None:
        g = groups.reindex(Z.index)
        pc = np.nan_to_num(Z.to_numpy() - Z.to_numpy().mean(0)) @ \
            np.linalg.svd(np.nan_to_num(Z.to_numpy() - Z.to_numpy().mean(0)), full_matrices=False)[2][0]
        samp_order = np.lexsort((pc, g.astype(str).to_numpy()))
    else:
        samp_order = _order(Z.to_numpy(), axis=0)
    M = Z.to_numpy()[samp_order][:, rbp_order].T
    fig_h = max(3.5, 0.16 * M.shape[0] + 1.5)
    fig, ax = plt.subplots(figsize=(max(6, min(14, 0.05 * M.shape[1] + 5)), fig_h))
    im = ax.imshow(M, aspect="auto", cmap=DIVERGING, vmin=-clip, vmax=clip, interpolation="nearest")
    label_every(ax, list(Z.columns[rbp_order]))
    ax.set_xticks([])
    ax.set_xlabel(f"Samples / metacells (n = {M.shape[1]})")
    if groups is not None:
        pal = _group_palette(groups)
        gs = groups.reindex(Z.index).iloc[samp_order]
        for i, v in enumerate(gs):
            ax.add_patch(plt.Rectangle((i - 0.5, -1.6), 1, 1, color=pal.get(v, "white"),
                                       clip_on=False))
        ax.set_ylim(M.shape[0] - 0.5, -1.7)
        for k, (lvl, c) in enumerate(pal.items()):
            ax.plot([], [], "s", color=c, label=str(lvl))
        ax.legend(loc="upper left", bbox_to_anchor=(1.12, 1), title=groups.name, frameon=False)
    fig.colorbar(im, ax=ax, label="Activity z vs matched random sets", shrink=0.6, pad=0.02)
    ax.set_title("RBP regulon activity" + (" (samples ordered by group, then PC1)"
                                           if groups is not None else " (clustered)"))
    fig.tight_layout()
    return fig


def fig_significance(p: pd.DataFrame, alpha: float = 0.05, max_rbps: int = 80):
    q = pd.DataFrame(bh(p.to_numpy().ravel()).reshape(p.shape), index=p.index, columns=p.columns)
    frac = (q < alpha).mean().sort_values().tail(max_rbps)
    fig, ax = plt.subplots(figsize=(5.5, max(3, 0.18 * len(frac) + 1.2)))
    ax.barh(np.arange(len(frac)), frac.values, color="#0072B2")
    label_every(ax, list(frac.index))
    ax.set(xlabel=f"Fraction of samples with q < {alpha} (BH over all tests)", xlim=(0, 1),
           title="How often each regulon deviates from its null")
    fig.tight_layout()
    return fig, q


def group_stats(activity: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    g = groups.reindex(activity.index)
    levels = list(pd.unique(g.dropna()))
    rows = []
    for r in activity.columns:
        vals = [activity.loc[g == lv, r].dropna().to_numpy() for lv in levels]
        if any(len(v) < 2 for v in vals):
            continue
        if len(levels) == 2:
            stat, p = mannwhitneyu(vals[1], vals[0], alternative="two-sided")
            sd = np.sqrt((vals[0].var(ddof=1) + vals[1].var(ddof=1)) / 2) or np.nan
            eff = (vals[1].mean() - vals[0].mean()) / sd
            rows.append({"rbp": r, "test": "Mann-Whitney", "effect": eff,
                         "effect_desc": f"Cohen's d ({levels[1]} - {levels[0]})", "p": p})
        else:
            stat, p = kruskal(*vals)
            n = sum(len(v) for v in vals)
            eta = max(0.0, (stat - len(levels) + 1) / (n - len(levels)))
            rows.append({"rbp": r, "test": "Kruskal-Wallis", "effect": eta,
                         "effect_desc": "epsilon-squared", "p": p})
        for lv, v in zip(levels, vals):
            rows[-1][f"mean_{lv}"] = v.mean()
    t = pd.DataFrame(rows)
    if len(t):
        t["q"] = bh(t["p"])
        t = t.sort_values("p")
    return t


def fig_volcano(stats: pd.DataFrame, alpha: float = 0.05, n_label: int = 8):
    fig, ax = plt.subplots(figsize=(6, 4.5))
    sig = stats["q"] < alpha
    y = -np.log10(stats["p"].clip(lower=1e-300))
    ax.scatter(stats.loc[~sig, "effect"], y[~sig], s=14, color="grey", alpha=0.6)
    ax.scatter(stats.loc[sig, "effect"], y[sig], s=20, color="#D55E00", label=f"q < {alpha}")
    for _, r in stats.head(n_label).iterrows():
        ax.annotate(r["rbp"], (r["effect"], -np.log10(max(r["p"], 1e-300))), fontsize=7,
                    xytext=(3, 2), textcoords="offset points")
    if stats["test"].iloc[0] == "Mann-Whitney":
        ax.axvline(0, color="black", lw=0.6)
    ax.set(xlabel=stats["effect_desc"].iloc[0], ylabel="-log10 p",
           title="Differential regulon activity between groups")
    if sig.any():
        ax.legend()
    fig.tight_layout()
    return fig


def fig_group_boxes(activity: pd.DataFrame, groups: pd.Series, stats: pd.DataFrame, top_k: int = 8):
    top = list(stats.head(top_k)["rbp"])
    if not top:
        return None
    g = groups.reindex(activity.index)
    pal = _group_palette(g)
    levels = list(pal)
    ncol = min(4, len(top))
    nrow = int(np.ceil(len(top) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 3 * nrow), squeeze=False)
    rng = np.random.default_rng(0)
    qmap = stats.set_index("rbp")["q"]
    for ax, r in zip(axes.ravel(), top):
        data = [activity.loc[g == lv, r].dropna().to_numpy() for lv in levels]
        bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False)
        for patch, lv in zip(bp["boxes"], levels):
            patch.set(facecolor=pal[lv], alpha=0.35)
        for i, (v, lv) in enumerate(zip(data, levels), 1):
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=8, color=pal[lv], alpha=0.8)
        ax.set_xticks(range(1, len(levels) + 1))
        ax.set_xticklabels([str(lv) for lv in levels], rotation=20)
        ax.set_title(f"{r}  (q = {qmap[r]:.2g})", fontsize=9)
        ax.set_ylabel("Regulon activity")
    for ax in axes.ravel()[len(top):]:
        ax.axis("off")
    fig.tight_layout()
    return fig


def fig_rbp_correlation(activity: pd.DataFrame, max_rbps: int = 120):
    A = activity.loc[:, activity.std() > 0]
    if A.shape[1] > max_rbps:
        A = A[A.std().sort_values().tail(max_rbps).index]
    C = A.corr(method="spearman").to_numpy()
    o = _order(C)
    C = C[o][:, o]
    names = list(A.columns[o])
    fig, ax = plt.subplots(figsize=(0.14 * len(names) + 3.5, 0.14 * len(names) + 3))
    im = ax.imshow(C, cmap=DIVERGING, vmin=-1, vmax=1)
    label_every(ax, names, "y")
    label_every(ax, names, "x")
    fig.colorbar(im, ax=ax, label="Spearman ρ of activity", shrink=0.6)
    ax.set_title("Co-varying regulons (possible cooperative / antagonistic RBPs)")
    fig.tight_layout()
    return fig


def fig_activity_vs_expression(activity: pd.DataFrame, expr: pd.DataFrame, n_scatter: int = 6):
    common = [r for r in activity.columns if r in expr.columns]
    idx = activity.index.intersection(expr.index)
    if not common or len(idx) < 4:
        return None, None
    rows = []
    for r in common:
        rho, p = spearmanr(activity.loc[idx, r], np.log1p(expr.loc[idx, r]))
        rows.append({"rbp": r, "rho": rho, "p": p})
    t = pd.DataFrame(rows).dropna()
    t["q"] = bh(t["p"])
    t = t.sort_values("rho")
    fig = plt.figure(figsize=(12, max(4, 0.16 * len(t) + 1.5)))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.3, 1, 1, 1])
    a0 = fig.add_subplot(gs[:, 0])
    cols = np.where(t["q"] < 0.05, "#0072B2", "#bbbbbb")
    a0.barh(np.arange(len(t)), t["rho"], color=cols)
    a0.axvline(0, color="black", lw=0.6)
    label_every(a0, list(t["rbp"]))
    a0.set(xlabel="Spearman ρ (activity vs log mRNA)", title="Activity vs own expression")
    pick = list(t["rbp"].tail(n_scatter // 2)) + list(t["rbp"].head(n_scatter - n_scatter // 2))
    for k, r in enumerate(pick[:6]):
        ax = fig.add_subplot(gs[k // 3, 1 + k % 3])
        ax.scatter(np.log1p(expr.loc[idx, r]), activity.loc[idx, r], s=10, color="#0072B2", alpha=0.7)
        rr = t.set_index("rbp").loc[r]
        ax.set_title(f"{r}  ρ={rr['rho']:.2f}", fontsize=9)
        ax.set_xlabel("log1p TPM", fontsize=8)
        ax.set_ylabel("activity", fontsize=8)
    fig.suptitle("Discordance (low ρ) can reflect post-translational control or AS-NMD "
                 "autoregulation", fontsize=9, y=1.0)
    fig.tight_layout()
    return fig, t


def _embedding_from_usage(usage: pd.DataFrame, index) -> pd.DataFrame:
    Z = _standardise_usage(usage.loc[usage.index.intersection(index)], 0.01).fillna(0)
    U, S, _ = np.linalg.svd(Z.to_numpy() - Z.to_numpy().mean(0), full_matrices=False)
    return pd.DataFrame(U[:, :2] * S[:2], index=Z.index, columns=["PC1", "PC2"])


def fig_embedding(activity: pd.DataFrame, emb: pd.DataFrame, rbps: list[str],
                  groups: pd.Series | None):
    idx = activity.index.intersection(emb.index)
    E = emb.loc[idx].iloc[:, :2]
    panels = ([("group", None)] if groups is not None else []) + [(r, r) for r in rbps]
    ncol = min(4, len(panels))
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.1 * nrow), squeeze=False)
    s = max(4, 40 - 0.02 * len(idx))
    for ax, (title, r) in zip(axes.ravel(), panels):
        if r is None:
            g = groups.reindex(idx)
            pal = _group_palette(g)
            for lv, c in pal.items():
                m = (g == lv).to_numpy()
                ax.scatter(E.iloc[m, 0], E.iloc[m, 1], s=s, color=c, label=str(lv))
            ax.legend(fontsize=7, markerscale=1.5)
            ax.set_title(str(groups.name))
        else:
            v = activity.loc[idx, r]
            lim = np.nanpercentile(np.abs(v), 98) or 1
            sc = ax.scatter(E.iloc[:, 0], E.iloc[:, 1], c=v, cmap=DIVERGING, vmin=-lim, vmax=lim, s=s)
            plt.colorbar(sc, ax=ax, shrink=0.75)
            ax.set_title(f"{r} activity", fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel(E.columns[0], fontsize=8)
        ax.set_ylabel(E.columns[1], fontsize=8)
    for ax in axes.ravel()[len(panels):]:
        ax.axis("off")
    fig.tight_layout()
    return fig


def fig_regulon_detail(rbp: str, usage: pd.DataFrame, regulons: pd.DataFrame,
                       activity: pd.DataFrame, max_members: int = 60):
    reg = regulons[regulons["rbp"] == rbp]
    Z = _standardise_usage(usage, 0.01)
    reg = reg[reg["isoform_id"].isin(Z.columns)]
    if reg.empty or rbp not in activity:
        return None
    reg = reg.sort_values(["sign", "weight"], ascending=[False, False])
    if len(reg) > max_members:
        reg = pd.concat([g.head(max_members // 2) for _, g in reg.groupby("sign", sort=False)])
        reg = reg.sort_values(["sign", "weight"], ascending=[False, False])
    idx = activity.index.intersection(Z.index)
    order = activity.loc[idx, rbp].sort_values().index
    M = Z.loc[order, reg["isoform_id"]].to_numpy().T
    fig = plt.figure(figsize=(9, 0.16 * len(reg) + 2.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, max(3, 0.16 * len(reg))],
                          width_ratios=[0.03, 1], hspace=0.05, wspace=0.02)
    at = fig.add_subplot(gs[0, 1])
    at.plot(np.arange(len(order)), activity.loc[order, rbp].to_numpy(), color="black")
    at.set_xlim(-0.5, len(order) - 0.5)
    at.set_xticks([])
    at.set_ylabel("activity", fontsize=8)
    at.set_title(f"{rbp} regulon: member usage (z of logit) with samples ordered by activity")
    asg = fig.add_subplot(gs[1, 0])
    asg.imshow(reg["sign"].to_numpy()[:, None], aspect="auto",
               cmap=plt.matplotlib.colors.ListedColormap([SIGN_COLORS[-1], SIGN_COLORS[1]]),
               vmin=-1, vmax=1)
    asg.set_xticks([])
    label_every(asg, [f"{i} ({g})" for i, g in zip(reg["isoform_id"], reg["gene_id"])])
    ah = fig.add_subplot(gs[1, 1])
    ah.imshow(M, aspect="auto", cmap=DIVERGING, vmin=-2.5, vmax=2.5, interpolation="nearest")
    ah.set_xticks([])
    ah.set_yticks([])
    ah.set_xlabel("Samples (low → high activity). Left strip: red = usage expected ↑, blue = ↓")
    return fig


# --------------------------------------------------------------------------- driver

def make_regulon_figures(regulon_dir, out, metadata=None, group_col=None, sample_col=None,
                         rbp_expr=None, usage=None, embedding=None, detail_rbps=None,
                         threshold: float = 0.5, top_k: int = 8, formats=("png",)):
    gal = Gallery(out, "edgeprior regulons and activity", formats)
    R = load_regulon_dir(regulon_dir)
    act, z, p = R["activity"], R["z"], R["p"]
    meta = None
    if metadata:
        meta = pd.read_csv(metadata, sep="\t")
        meta = meta.set_index(sample_col or meta.columns[0])
        meta.index = meta.index.astype(str)
    groups = _groups(meta, group_col, act.index) if act is not None else None
    if groups is not None:
        groups.name = group_col

    if R["summary"] is not None and len(R["summary"]):
        gal.save(fig_regulon_sizes(R["summary"]), "regulon_sizes", "Regulon sizes",
                 "Isoforms per regulon split by edge sign. Very unbalanced regulons rely on one "
                 "direction of the RNA map and are more sensitive to gene-level confounding.")
    if R["isoform_priors"] is not None:
        gal.save(fig_prior_distribution(R["isoform_priors"], threshold), "prior_distribution",
                 "Isoform-level priors",
                 "Distribution of RBP→isoform priors by whether the RBP was trained on, held out, "
                 "or had no knockdown; right, how many isoforms pass the regulon threshold.")
    if R["edges"] is not None and "category" in R["edges"]:
        gal.save(fig_edge_categories(R["edges"]), "edge_categories", "Edge support categories",
                 "Supported = high prior and detected by co-expression; Data-only = co-expression "
                 "only (candidate novel/indirect); Prior-only = RBP likely inactive or underpowered.")
    if act is None or act.empty:
        gal.note("No activity", "activity_*.tsv not found: run `edgeprior regulons --usage ...`.")
        gal.write_index()
        return gal

    gal.save(fig_activity_heatmap(z, groups), "activity_heatmap", "Regulon activity heatmap",
             "Activity z-score of each regulon against expression-matched random isoform sets, "
             "per sample or metacell.")
    f, q = fig_significance(p)
    write_tsv(q, Path(out) / "activity_q.tsv", index=True)
    gal.save(f, "activity_significance", "Per-sample significance",
             "Share of samples in which each regulon's activity departs from its null after BH "
             "correction across all sample × RBP tests.")
    if act.shape[1] >= 3:
        gal.save(fig_rbp_correlation(act), "activity_correlation", "Regulon co-activity",
                 "Spearman correlation of activity across samples, clustered. Blocks suggest "
                 "shared programmes; also check that they are not driven by overlapping members.")
    stats = None
    if groups is not None and groups.nunique() >= 2:
        stats = group_stats(act, groups)
        if len(stats):
            write_tsv(stats, Path(out) / "group_differences.tsv", index=False)
            gal.save(fig_volcano(stats), "group_volcano", f"Differential activity by {group_col}",
                     "Per-RBP test of activity between groups (Mann-Whitney for two groups, "
                     "Kruskal-Wallis otherwise), BH-corrected. With pseudobulk, groups should be "
                     "donors × condition to avoid pseudoreplication.")
            f = fig_group_boxes(act, groups, stats, top_k)
            if f:
                gal.save(f, "group_boxplots", "Top differential regulons",
                         "Activity distributions for the most significant RBPs.")
    if rbp_expr:
        expr = pd.read_csv(rbp_expr, sep="\t", index_col=0)
        expr.index = expr.index.astype(str)
        f, t = fig_activity_vs_expression(act, expr)
        if f:
            write_tsv(t, Path(out) / "activity_vs_expression.tsv", index=False)
            gal.save(f, "activity_vs_expression", "Activity vs RBP mRNA",
                     "Correlation between each regulon's activity and the RBP's own mRNA level "
                     "(blue: q < 0.05). Activity is most informative where these disagree.")
    U = None
    if usage:
        U = pd.read_csv(usage, sep="\t", index_col=0)
        U.index = U.index.astype(str)
    show = list(detail_rbps or [])
    if not show:
        if stats is not None and len(stats):
            sig = stats[stats["q"] < 0.05]
            show = list((sig if len(sig) >= 2 else stats).head(4)["rbp"])
        else:
            show = list(act.std().sort_values(ascending=False).head(4).index)
    emb = None
    if embedding:
        emb = pd.read_csv(embedding, sep="\t", index_col=0)
        emb.index = emb.index.astype(str)
    elif U is not None:
        emb = _embedding_from_usage(U, act.index)
    if emb is not None:
        gal.save(fig_embedding(act, emb, show, groups), "activity_embedding", "Activity on embedding",
                 "Regulon activity painted on the supplied embedding (UMAP of metacells, say) or, "
                 "if none is given, on the first two principal components of isoform usage.")
    if U is not None and R["regulons"] is not None:
        for r in show:
            f = fig_regulon_detail(r, U, R["regulons"], act)
            if f:
                gal.save(f, f"regulon_detail_{r}", f"{r}: regulon member usage",
                         "Each row is a member isoform, samples ordered by activity. A coherent "
                         "regulon shows red-strip rows rising and blue-strip rows falling left to "
                         "right; a few dominating rows indicate the score rests on few isoforms.")
    gal.write_index()
    return gal
