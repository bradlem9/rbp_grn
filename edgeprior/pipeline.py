"""High-level train / predict steps shared by the CLI and the demo."""
from __future__ import annotations


import numpy as np
import pandas as pd

from .config import Config
from .evaluate import classification_metrics
from .features import FeatureStore, all_pairs, build_pair_matrix, pair_meta
from .model import EdgePriorModel, load_bundle, save_bundle
from .runlog import DataCheckError, check_join, log_filter, require_nonempty


def event_type_of(event_id) -> str | None:
    """Event type from a SUPPA2-style id ("gene;SE:chr:..."); None if not that format."""
    parts = str(event_id).split(";", 1)
    return parts[1].split(":", 1)[0] if len(parts) == 2 and ":" in parts[1] else None


def training_table(store: FeatureStore, labels: pd.DataFrame, verbose: bool = True):
    lab = labels[labels["label"].notna()].copy()
    log_filter("train", "label rows with a positive or negative label", len(labels), len(lab))
    # Labels for event types the event table does not build (e.g. SUPPA2 AF/AL events) are
    # expected not to match; count them separately so they don't mask a real ID mismatch.
    built = set(store.events["event_type"])
    etype = lab["event_id"].map(event_type_of)
    buildable = etype.isna() | etype.isin(built)
    log_filter("train", f"labeled rows of event types in the event table {sorted(built)}",
               len(lab), int(buildable.sum()))
    lab = lab[buildable]
    n0 = len(lab)
    lab = lab[lab["event_id"].isin(set(store.event_ids))].reset_index(drop=True)
    check_join(len(lab), n0, "labeled (RBP, event) rows matching featurized events")
    if verbose:
        print(f"[train] {len(lab)} labeled rows used ({lab['label'].sum():.0f} positives)")
        missing = sorted(set(lab["rbp"]) - set(store.rbps))
        if missing:
            print(f"[train] {len(missing)} labeled RBPs have no motif (sequence features "
                  f"NaN; only external/event features inform them): {missing[:10]}")
    X = build_pair_matrix(store, lab[["rbp", "event_id"]])
    meta = pair_meta(store, lab[["rbp", "event_id"]])
    meta["cell_line"] = lab["cell_line"].to_numpy()
    meta["dpsi"] = lab["dpsi"].to_numpy()
    return X, lab["label"].to_numpy().astype(int), meta


def choose_heldout(labels: pd.DataFrame, cfg: Config) -> list[str]:
    if cfg.heldout_rbps:
        return sorted(cfg.heldout_rbps)
    rbps = sorted(labels.loc[labels["label"].notna(), "rbp"].unique())
    k = int(round(cfg.heldout_fraction * len(rbps)))
    rng = np.random.default_rng(cfg.model.seed)
    return sorted(rng.choice(rbps, size=k, replace=False).tolist()) if k else []


def train(store: FeatureStore, labels: pd.DataFrame, cfg: Config, outdir,
          verbose: bool = True):
    heldout = choose_heldout(labels, cfg)
    X, y, meta = training_table(store, labels[~labels["rbp"].isin(heldout)], verbose)
    if verbose:
        print(f"[train] held-out RBPs (never trained on): {len(heldout)}; "
              f"training RBPs: {meta['rbp'].nunique()}")
    prior = EdgePriorModel(cfg.model).fit(X, y, groups=meta["gene_id"])
    # calibration-slice metrics (unseen genes, seen RBPs)
    direction = None
    pos = (y == 1) & meta["dpsi"].notna().to_numpy()
    y_dir = (meta.loc[pos, "dpsi"] < 0).astype(int).to_numpy()
    if pos.sum() >= 50 and len(np.unique(y_dir)) == 2:
        direction = EdgePriorModel(cfg.model).fit(X.loc[pos], y_dir,
                                                  groups=meta.loc[pos, "gene_id"])
    elif verbose:
        print("[train] too few positives for the direction model; signs will come "
              "from observed knockdowns only")
    summary = {
        "config": cfg.to_dict(),
        "heldout_rbps": heldout,
        "training_rbps": sorted(meta["rbp"].unique()),
        "n_rows": int(len(y)), "n_pos": int(y.sum()),
        "per_rbp": meta.assign(y=y).groupby("rbp")["y"].agg(["size", "sum"])
                       .rename(columns={"size": "n", "sum": "n_pos"}).to_dict("index"),
        "prior_fit": prior.fit_info_,
        "direction_fit": direction.fit_info_ if direction else None,
        "top_features": prior.feature_importance().head(30).to_dict(),
    }
    save_bundle(outdir, prior, direction, summary)
    if verbose:
        print(f"[train] saved model bundle to {outdir}")
    return prior, direction, summary


def observed_summary(labels: pd.DataFrame) -> pd.DataFrame:
    lab = labels[labels["label"].notna()]
    g = lab.groupby(["rbp", "event_id"])
    obs = pd.DataFrame({"observed_label": g["label"].max()})
    posd = lab[lab["label"] == 1].groupby(["rbp", "event_id"])["dpsi"].mean()
    obs["observed_dpsi"] = posd.reindex(obs.index)
    return obs.reset_index()


def predict(model_dir, store: FeatureStore, cfg: Config, labels: pd.DataFrame | None = None,
            rbps=None, binding_cols=None, min_prior_out: float = 0.0,
            verbose: bool = True) -> pd.DataFrame:
    prior, direction, meta = load_bundle(model_dir)
    heldout, trained = set(meta["heldout_rbps"]), set(meta["training_rbps"])
    if rbps is not None:
        unknown = sorted(set(rbps) - set(store.rbps))
        if unknown:
            raise DataCheckError(f"{len(unknown)} requested RBPs have no motif features in "
                                 f"the feature store: {unknown[:10]}")
    rbps = list(rbps) if rbps is not None else store.rbps
    n_pairs = 0
    out = []
    for r in rbps:                                    # chunk by RBP to bound memory
        pairs = all_pairs(store, [r])
        X = build_pair_matrix(store, pairs)
        m = pair_meta(store, pairs)
        m["prior"] = prior.predict_proba(X)
        m["p_promotes_inclusion"] = direction.predict_proba(X) if direction else np.nan
        direct = (X.get("all__occ_z_max", pd.Series(np.nan, index=X.index))
                  >= cfg.features.direct_z_threshold)
        for c in binding_cols or []:
            if c in X:
                direct |= X[c].fillna(0) > 0
        m["direct_binding"] = direct.to_numpy()
        m["has_training_data"] = r in trained
        m["heldout_rbp"] = r in heldout
        n_pairs += len(m)
        out.append(m[m["prior"] >= min_prior_out])
    pred = require_nonempty(pd.concat(out, ignore_index=True), "prediction table")
    log_filter("predict", f"(RBP, event) pairs with prior >= {min_prior_out}", n_pairs, len(pred))
    if labels is not None:
        pred = pred.merge(observed_summary(labels), on=["rbp", "event_id"], how="left")
    if verbose:
        print(f"[predict] {len(pred)} (RBP, event) priors for {len(rbps)} RBPs")
    return pred


def heldout_report(pred: pd.DataFrame) -> dict:
    """Precision/recall-type metrics restricted to held-out RBPs (the only
    non-circular network-level validation)."""
    h = pred[pred["heldout_rbp"] & pred.get("observed_label", pd.Series(np.nan)).notna()]
    if h.empty:
        return {}
    rep = {"all_heldout": classification_metrics(h["observed_label"], h["prior"])}
    rep["per_rbp"] = {r: classification_metrics(g["observed_label"], g["prior"])
                      for r, g in h.groupby("rbp")}
    return rep
