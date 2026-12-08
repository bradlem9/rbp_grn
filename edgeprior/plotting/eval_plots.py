"""Evaluation figures: ranking performance, calibration, per-RBP breakdown,
split-scheme / ablation comparison, feature importance and an RNA-map check."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve, roc_curve

from ..runlog import write_tsv
from .common import (DIVERGING, Gallery, channel_sort_key, color_for, label_every, plt,
                     pretty)
from ..evaluate import classification_metrics, expected_calibration_error

SCHEME_NAMES = {"rbp": "held-out RBPs", "gene": "held-out genes", "chrom": "held-out chromosomes",
                "rbp_gene": "held-out RBPs × genes", "cell_line": "cross cell line"}


# --------------------------------------------------------------------------- loading

def load_eval_dir(d) -> dict:
    d = Path(d)
    out = {}
    for f in sorted(d.glob("cv_*_folds.tsv")):
        scheme = f.name[len("cv_"):-len("_folds.tsv")]
        item = {"folds": pd.read_csv(f, sep="\t")}
        oof = d / f"cv_{scheme}_oof.tsv"
        if oof.exists() and oof.stat().st_size > 1:
            item["oof"] = pd.read_csv(oof, sep="\t")
        out[scheme] = item
    if not out:
        raise FileNotFoundError(f"no cv_*_folds.tsv in {d}")
    return out


def _methods(oof: pd.DataFrame) -> dict:
    m = {"edge_prior": "p_edge_prior"}
    for c in oof.columns:
        if c.startswith("score_"):
            m[c[len("score_"):]] = c
    return m


# --------------------------------------------------------------------------- figures

def fig_pr_roc(oof: pd.DataFrame, scheme: str):
    y = oof["y"].to_numpy()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2))
    for i, (m, col) in enumerate(_methods(oof).items()):
        s = oof[col].to_numpy(dtype=float)
        ok = ~np.isnan(s)
        if len(np.unique(y[ok])) < 2:
            continue
        met = classification_metrics(y[ok], s[ok], calibrated=False)
        p, r, _ = precision_recall_curve(y[ok], s[ok])
        fpr, tpr, _ = roc_curve(y[ok], s[ok])
        lw = 2.2 if m == "edge_prior" else 1.3
        # drop sklearn's synthetic (recall 0, precision 1) end point; step interpolation
        # matches average precision and handles tied scores honestly
        a1.plot(r[:-1], p[:-1], color=color_for(m, i), lw=lw, drawstyle="steps-post",
                label=f"{pretty(m)} (AUPRC {met['auprc']:.3f})")
        a2.plot(fpr, tpr, color=color_for(m, i), lw=lw,
                label=f"{pretty(m)} (AUROC {met['auroc']:.3f})")
    base = y.mean()
    a1.axhline(base, ls="--", color="grey", lw=1)
    a1.text(0.01, base, f"base rate {base:.3f}", va="bottom", ha="left", fontsize=8, color="grey")
    a1.set(xlabel="Recall", ylabel="Precision", xlim=(0, 1), ylim=(0, 1.02),
           title=f"Precision-recall, pooled out-of-fold ({SCHEME_NAMES.get(scheme, scheme)})")
    a2.plot([0, 1], [0, 1], ls="--", color="grey", lw=1)
    a2.set(xlabel="False positive rate", ylabel="True positive rate", xlim=(0, 1), ylim=(0, 1.02),
           title="ROC")
    a1.legend(loc="upper right")
    a2.legend(loc="lower right")
    return fig


def fig_fold_metrics(folds: pd.DataFrame, scheme: str):
    f = folds[folds["fold"] != "pooled"]
    methods = list(dict.fromkeys(["edge_prior"] + list(f["method"].unique())))
    metrics = [m for m in ("auprc", "auroc", "precision@recall0.25") if m in f]
    fig, axes = plt.subplots(1, len(metrics), figsize=(4.2 * len(metrics), 4))
    axes = np.atleast_1d(axes)
    rng = np.random.default_rng(0)
    for ax, met in zip(axes, metrics):
        for i, m in enumerate(methods):
            v = f.loc[f["method"] == m, met].dropna().to_numpy()
            if not len(v):
                continue
            x = i + rng.uniform(-0.12, 0.12, len(v))
            ax.scatter(x, v, s=22, color=color_for(m, i), alpha=0.85, zorder=3)
            ax.hlines(v.mean(), i - 0.3, i + 0.3, color="black", lw=2, zorder=4)
        if met in ("auprc", "precision@recall0.25"):
            br = f.loc[f["method"] == "edge_prior", "base_rate"]
            ax.axhline(br.mean(), ls="--", color="grey", lw=1)
        if met == "auroc":
            ax.axhline(0.5, ls="--", color="grey", lw=1)
        ax.set_xticks(range(len(methods)))
        ax.set_xticklabels([pretty(m) for m in methods], rotation=30, ha="right")
        ax.set_title(met.upper() if met != "precision@recall0.25" else "Precision @ 25% recall")
    fig.suptitle(f"Per-fold metrics ({SCHEME_NAMES.get(scheme, scheme)}); bar = mean, "
                 "dashed = base rate / chance", fontsize=10)
    fig.tight_layout()
    return fig


def fig_calibration(oof: pd.DataFrame, n_bins: int = 10):
    y = oof["y"].to_numpy()
    p = oof["p_edge_prior"].to_numpy()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(5, 6), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 1.2]})
    # quantile bins resolve the crowded low-probability region better than fixed bins
    edges = np.unique(np.quantile(p, np.linspace(0, 1, n_bins + 1)))
    idx = np.clip(np.searchsorted(edges, p, side="right") - 1, 0, len(edges) - 2)
    mp, fp, lo, hi = [], [], [], []
    for b in range(len(edges) - 1):
        m = idx == b
        if m.sum() < 5:
            continue
        k, n = y[m].sum(), m.sum()
        mp.append(p[m].mean())
        fp.append(k / n)
        se = np.sqrt(max(fp[-1] * (1 - fp[-1]), 1e-9) / n)
        lo.append(max(0, fp[-1] - 1.96 * se))
        hi.append(min(1, fp[-1] + 1.96 * se))
    mp, fp = np.array(mp), np.array(fp)
    a1.plot([0, 1], [0, 1], ls="--", color="grey", lw=1, label="perfect calibration")
    a1.errorbar(mp, fp, yerr=[fp - np.array(lo), np.array(hi) - fp], fmt="o-",
                color=color_for("edge_prior"), capsize=3, label="edge prior")
    ece = expected_calibration_error(y, p)
    a1.text(0.03, 0.93, f"ECE = {ece:.3f}\nn = {len(y):,}", transform=a1.transAxes, va="top")
    lim = min(1, max(mp.max(), fp.max()) * 1.15 + 0.02) if len(mp) else 1
    a1.set(xlim=(0, lim), ylim=(0, lim), ylabel="Observed fraction positive",
           title="Reliability (quantile bins, 95% CI)")
    a1.legend(loc="lower right")
    a2.hist(p[y == 0], bins=40, range=(0, lim), color="grey", alpha=0.7, label="negatives")
    a2.hist(p[y == 1], bins=40, range=(0, lim), color=color_for("edge_prior"), alpha=0.8,
            label="positives")
    a2.set_yscale("log")
    a2.set(xlabel="Predicted probability", ylabel="Pairs")
    a2.legend()
    fig.tight_layout()
    return fig


def per_rbp_table(oof: pd.DataFrame) -> pd.DataFrame:
    rows = []
    meth = _methods(oof)
    for r, g in oof.groupby("rbp"):
        if g["y"].sum() < 3 or g["y"].sum() == len(g):
            continue
        row = {"rbp": r, "n": len(g), "n_pos": int(g["y"].sum()), "base_rate": g["y"].mean()}
        for m, col in meth.items():
            met = classification_metrics(g["y"], g[col], calibrated=False)
            row[f"auprc_{m}"] = met.get("auprc", np.nan)
        rows.append(row)
    t = pd.DataFrame(rows)
    if len(t):
        t["lift_edge_prior"] = t["auprc_edge_prior"] / t["base_rate"]
    return t.sort_values("auprc_edge_prior", ascending=False) if len(t) else t


def fig_per_rbp(t: pd.DataFrame, scheme: str, max_rbps: int = 60):
    t = t.head(max_rbps).iloc[::-1]
    comp = "auprc_pwm_occ_z_max" if "auprc_pwm_occ_z_max" in t else None
    h = max(3.5, 0.18 * len(t) + 1)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, h), sharey=True,
                                 gridspec_kw={"width_ratios": [2.2, 1]})
    y = np.arange(len(t))
    a1.barh(y, t["auprc_edge_prior"], color=color_for("edge_prior"), label="Edge prior")
    if comp:
        a1.scatter(t[comp], y, marker="|", s=90, color=color_for("pwm_occ_z_max"), zorder=3,
                   label="PWM occupancy z (max)")
    a1.scatter(t["base_rate"], y, marker="|", s=90, color="black", zorder=3, label="base rate")
    label_every(a1, list(t["rbp"]))
    a1.set(xlabel="AUPRC", title=f"Per-RBP AUPRC, out-of-fold ({SCHEME_NAMES.get(scheme, scheme)})")
    a1.legend(loc="lower right")
    a2.barh(y, t["lift_edge_prior"], color="#56B4E9")
    a2.axvline(1, ls="--", color="grey", lw=1)
    a2.set(xlabel="Lift (AUPRC / base rate)")
    for yi, n in zip(y, t["n_pos"]):
        a2.text(a2.get_xlim()[1], yi, f" {n}", va="center", fontsize=6, color="grey")
    fig.tight_layout()
    return fig


def fig_scheme_comparison(evals: dict):
    """evals: {label: {scheme: {...}}}. Edge-prior AUPRC (mean ± sd over folds) per
    scheme, one bar group per evaluation directory (e.g. full vs ablations)."""
    rows = []
    for lab, d in evals.items():
        for scheme, item in d.items():
            f = item["folds"]
            f = f[f["fold"] != "pooled"]
            for m in f["method"].unique():
                v = f.loc[f["method"] == m, "auprc"].dropna()
                br = f.loc[f["method"] == m, "base_rate"].mean()
                rows.append({"run": lab, "scheme": scheme, "method": m, "mean": v.mean(),
                             "sd": v.std(), "base_rate": br})
    t = pd.DataFrame(rows)
    schemes = sorted(t["scheme"].unique(), key=lambda s: list(SCHEME_NAMES).index(s)
                     if s in SCHEME_NAMES else 99)
    runs = list(evals)
    series = [(r, "edge_prior") for r in runs] + \
             [(runs[0], m) for m in ("pwm_occ_z_max", "random") if m in set(t["method"])]
    w = 0.8 / len(series)
    fig, ax = plt.subplots(figsize=(max(5, 1.6 * len(schemes) * len(series) / 2 + 2), 4))
    for i, (r, m) in enumerate(series):
        sub = t[(t["run"] == r) & (t["method"] == m)].set_index("scheme").reindex(schemes)
        x = np.arange(len(schemes)) + (i - (len(series) - 1) / 2) * w
        lab = (f"{pretty(m)} [{r}]" if m == "edge_prior" and len(runs) > 1 else pretty(m))
        col = color_for(m) if m != "edge_prior" or i == 0 else ["#56B4E9", "#009E73", "#CC79A7",
                                                                 "#F0E442"][(i - 1) % 4]
        ax.bar(x, sub["mean"], w, yerr=sub["sd"], color=col, label=lab, capsize=2)
    base = t[t["method"] == "edge_prior"].groupby("scheme")["base_rate"].mean().reindex(schemes)
    for j, b in enumerate(base):
        ax.hlines(b, j - 0.45, j + 0.45, ls="--", color="grey", lw=1)
    ax.set_xticks(range(len(schemes)))
    ax.set_xticklabels([SCHEME_NAMES.get(s, s) for s in schemes], rotation=15)
    ax.set(ylabel="AUPRC (mean ± SD over folds)",
           title="Performance by split scheme" + (" and run" if len(runs) > 1 else ""))
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    return fig, t


def fig_precision_at_recall(folds: pd.DataFrame, scheme: str):
    pooled = folds[folds["fold"] == "pooled"]
    cols = [c for c in pooled.columns if c.startswith("precision@recall")]
    if pooled.empty or not cols:
        return None
    fig, ax = plt.subplots(figsize=(6, 3.6))
    methods = list(pooled["method"])
    w = 0.8 / len(methods)
    for i, m in enumerate(methods):
        v = pooled.loc[pooled["method"] == m, cols].to_numpy().ravel()
        ax.bar(np.arange(len(cols)) + (i - (len(methods) - 1) / 2) * w, v, w,
               color=color_for(m, i), label=pretty(m))
    ax.axhline(pooled["base_rate"].iloc[0], ls="--", color="grey", lw=1, label="base rate")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"{float(c.split('recall')[1]):.0%} recall" for c in cols])
    ax.set(ylabel="Precision", title=f"Precision at fixed recall ({SCHEME_NAMES.get(scheme, scheme)})")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return fig


def fig_feature_importance(model_dir, top: int = 25):
    meta = json.loads((Path(model_dir) / "training_summary.json").read_text())
    imp = pd.Series(meta.get("top_features", {}), dtype=float)
    if imp.empty:
        return None, None
    imp = imp / imp.sum()
    grp = imp.groupby(imp.index.map(lambda s: s.split("__")[0] if "__" in s else s)).sum()
    grp = grp.reindex(sorted(grp.index, key=channel_sort_key))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, max(4, 0.2 * min(top, len(imp)) + 1)),
                                 gridspec_kw={"width_ratios": [1.6, 1]})
    t = imp.sort_values().tail(top)
    a1.barh(range(len(t)), t.values, color=color_for("edge_prior"))
    a1.set_yticks(range(len(t)))
    a1.set_yticklabels(t.index, fontsize=7)
    a1.set(xlabel="Share of split-based importance (top features)",
           title="Edge-prior feature importance")
    a2.bar(range(len(grp)), grp.values, color="#56B4E9")
    a2.set_xticks(range(len(grp)))
    a2.set_xticklabels(grp.index, rotation=40, ha="right")
    a2.set(ylabel="Summed share", title="Aggregated by region channel / group")
    fig.tight_layout()
    return fig, imp


def rna_map_table(X: pd.DataFrame, y, dpsi, rbps) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Mean occupancy z per channel for: positives where the RBP promotes inclusion
    (dPSI_KD < 0), positives where it promotes skipping (dPSI_KD > 0), negatives."""
    zc = sorted([c for c in X.columns if c.endswith("__occ_z") and not c.startswith("all__")],
                key=lambda c: channel_sort_key(c.split("__")[0]))
    grp = np.where(y == 0, "negative", np.where(dpsi < 0, "promotes inclusion",
                                                 "promotes skipping"))
    df = X[zc].copy()
    df.columns = [c.split("__")[0] for c in zc]
    df["group"], df["rbp"] = grp, np.asarray(rbps)
    long = df.melt(id_vars=["group", "rbp"], var_name="channel", value_name="occ_z").dropna()
    summ = long.groupby(["group", "channel"])["occ_z"].agg(["mean", "sem", "size"]).reset_index()
    # per RBP: enrichment over that RBP's own negatives
    per = long.groupby(["rbp", "group", "channel"])["occ_z"].mean().unstack("group")
    for g in ("promotes inclusion", "promotes skipping"):
        if g in per and "negative" in per:
            per[f"delta {g}"] = per[g] - per["negative"]
    return summ, per.reset_index()


def fig_rna_map(summ: pd.DataFrame):
    chans = sorted(summ["channel"].unique(), key=channel_sort_key)
    fig, ax = plt.subplots(figsize=(max(5, 1.4 * len(chans) + 2), 4))
    cols = {"promotes inclusion": "#D55E00", "promotes skipping": "#0072B2", "negative": "grey"}
    for i, (g, c) in enumerate(cols.items()):
        s = summ[summ["group"] == g].set_index("channel").reindex(chans)
        ax.errorbar(np.arange(len(chans)) + (i - 1) * 0.12, s["mean"], yerr=1.96 * s["sem"],
                    fmt="o-", color=c, capsize=3, label=f"{g} (n={int(s['size'].max()):,})")
    ax.axhline(0, color="black", lw=0.6)
    ax.set_xticks(range(len(chans)))
    ax.set_xticklabels(chans)
    ax.set(ylabel="Mean motif occupancy z (vs shuffled)", xlabel="Region (transcript 5' → 3')",
           title="RNA-map check: where the RBP's own motif sits, by knockdown outcome")
    ax.legend()
    fig.tight_layout()
    return fig


def fig_rna_map_per_rbp(per: pd.DataFrame, max_rbps: int = 40):
    cols = [c for c in per.columns if str(c).startswith("delta ")]
    if not cols:
        return None
    wide = per.pivot(index="rbp", columns="channel", values=cols)
    chans = sorted(per["channel"].unique(), key=channel_sort_key)
    wide = wide.reindex(columns=pd.MultiIndex.from_product([cols, chans]))
    order = wide.abs().max(axis=1).sort_values(ascending=False).head(max_rbps).index
    M = wide.loc[order].to_numpy(dtype=float)
    lim = np.nanpercentile(np.abs(M), 98) if np.isfinite(M).any() else 1
    fig, ax = plt.subplots(figsize=(1.0 * M.shape[1] + 3, 0.22 * len(order) + 1.8))
    im = ax.imshow(M, aspect="auto", cmap=DIVERGING, vmin=-lim, vmax=lim)
    ax.set_xticks(range(M.shape[1]))
    ax.set_xticklabels([f"{c.replace('delta ', '')}\n{ch}" for c, ch in wide.columns],
                       fontsize=7, rotation=90)
    label_every(ax, list(order))
    for k in range(1, len(cols)):
        ax.axvline(k * len(chans) - 0.5, color="black", lw=1)
    fig.colorbar(im, ax=ax, label="Δ occupancy z vs own negatives", shrink=0.6)
    ax.set_title("Per-RBP RNA map (strongest RBPs)")
    fig.tight_layout()
    return fig


def fig_heldout(report: dict):
    per = pd.DataFrame(report.get("per_rbp", {})).T
    if per.empty or "auprc" not in per:
        return None
    per = per.dropna(subset=["auprc"]).sort_values("auprc")
    fig, ax = plt.subplots(figsize=(6, max(3, 0.25 * len(per) + 1.2)))
    y = np.arange(len(per))
    ax.barh(y, per["auprc"], color=color_for("edge_prior"), label="AUPRC")
    ax.scatter(per["base_rate"], y, marker="|", s=100, color="black", zorder=3, label="base rate")
    label_every(ax, list(per.index))
    a = report["all_heldout"]
    ax.set(xlabel="AUPRC", title=f"Held-out RBPs (never trained on): pooled AUPRC "
                                 f"{a.get('auprc', np.nan):.3f} vs base {a['base_rate']:.3f}")
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- driver

def make_eval_figures(eval_dirs: dict, out, model_dir=None, features_dir=None,
                      labels_path=None, heldout_json=None, formats=("png",),
                      max_rna_map_rows: int = 300_000):
    gal = Gallery(out, "edgeprior evaluation", formats)
    evals = {lab: load_eval_dir(d) for lab, d in eval_dirs.items()}
    first_label = next(iter(evals))
    for lab, d in evals.items():
        tag = "" if len(evals) == 1 else f"{lab}_"
        for scheme, item in d.items():
            nm = SCHEME_NAMES.get(scheme, scheme)
            gal.save(fig_fold_metrics(item["folds"], scheme), f"{tag}{scheme}_fold_metrics",
                     f"{lab}: per-fold metrics, {nm}",
                     "Each dot is one test fold; black bar is the mean. The edge prior should sit "
                     "above the PWM baselines and well above the dashed base rate.")
            f = fig_precision_at_recall(item["folds"], scheme)
            if f:
                gal.save(f, f"{tag}{scheme}_precision_at_recall", f"{lab}: precision at fixed recall, {nm}",
                         "Pooled out-of-fold precision when recovering 10/25/50% of knockdown-"
                         "responsive pairs; the operating points relevant for hard pruning.")
            if "oof" not in item or lab != first_label:
                continue
            oof = item["oof"]
            gal.save(fig_pr_roc(oof, scheme), f"{scheme}_pr_roc", f"PR and ROC curves, {nm}",
                     "Pooled out-of-fold predictions. AUPRC is the primary metric because "
                     "positives are rare; AUROC is shown for completeness.")
            gal.save(fig_calibration(oof), f"{scheme}_calibration", f"Calibration, {nm}",
                     "Reliability of the calibrated probabilities on unseen folds. Points on the "
                     "diagonal mean a prior of p corresponds to a fraction p of responsive pairs "
                     "(in ENCODE cell lines; the base rate may differ in the study tissue).")
            t = per_rbp_table(oof)
            if len(t):
                write_tsv(t, Path(out) / f"{scheme}_per_rbp_auprc.tsv", index=False)
                gal.save(fig_per_rbp(t, scheme), f"{scheme}_per_rbp", f"Per-RBP performance, {nm}",
                         "AUPRC per RBP (bars) with the PWM baseline and base rate as ticks; "
                         "right: lift over base rate with number of positives. RBPs near lift 1 "
                         "get little from the prior.")
    fig, tab = fig_scheme_comparison(evals)
    write_tsv(tab, Path(out) / "scheme_comparison.tsv", index=False)
    gal.save(fig, "scheme_comparison", "Split schemes" + (" and ablations" if len(evals) > 1 else ""),
             "Mean ± SD AUPRC over folds. Held-out-RBP and RBP×gene splits are the honest "
             "estimates for RBPs without knockdowns; cross-cell-line tests context transfer.")
    if model_dir and (Path(model_dir) / "training_summary.json").exists():
        f, imp = fig_feature_importance(model_dir)
        if f:
            gal.save(f, "feature_importance", "Feature importance",
                     "Split-based importance of the final model (top features, normalised). "
                     "Use TreeSHAP (EdgePriorModel.explain) for signed, per-pair attributions.")
    if heldout_json and Path(heldout_json).exists():
        f = fig_heldout(json.loads(Path(heldout_json).read_text()))
        if f:
            gal.save(f, "heldout_rbps", "Held-out RBP validation",
                     "Priors for RBPs excluded from training, scored against their own knockdowns: "
                     "the non-circular network-level check.")
    if features_dir and labels_path:
        from ..features import FeatureStore
        from ..pipeline import training_table
        store = FeatureStore.load(features_dir)
        lab = pd.read_csv(labels_path, sep="\t")
        lab = lab[lab["label"].notna()]
        if len(lab) > max_rna_map_rows:
            lab = lab.sample(max_rna_map_rows, random_state=0)
        X, y, meta = training_table(store, lab, verbose=False)
        summ, per = rna_map_table(X, y, meta["dpsi"].to_numpy(), meta["rbp"].to_numpy())
        write_tsv(summ, Path(out) / "rna_map_summary.tsv", index=False)
        write_tsv(per, Path(out) / "rna_map_per_rbp.tsv", index=False)
        gal.save(fig_rna_map(summ), "rna_map", "RNA map from knockdown labels",
                 "Mean shuffle-normalised occupancy of the RBP's own motif in each region, for "
                 "pairs where knockdown lowered inclusion (RBP promotes inclusion), raised it "
                 "(promotes skipping), or had no effect. Canonical splicing RBPs show downstream-"
                 "intron enrichment for inclusion and upstream/exonic enrichment for skipping.")
        f = fig_rna_map_per_rbp(per)
        if f:
            gal.save(f, "rna_map_per_rbp", "Per-RBP RNA map",
                     "Occupancy-z difference between each RBP's responsive and non-responsive "
                     "events, by region and direction.")
    gal.write_index()
    return gal
