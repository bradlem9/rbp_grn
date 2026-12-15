"""Command-line interface:  python -m edgeprior <command> ...

  labels     knockdown results      -> labels.tsv
  featurize  events+regions+motifs  -> feature store directory
  evaluate   leakage-aware CV of the prior vs PWM/random/external baselines
  train      fit prior (+ direction model) excluding held-out RBPs
  predict    calibrated P(RBP regulates event) for every (RBP, event) pair
  regulons   map priors to isoforms, build signed regulons, optional activity
  plot-eval      figures for evaluation, feature importance, held-out RBPs
  plot-regulons  figures for regulon composition and activity
  demo       synthetic end-to-end run (sanity check of the whole pipeline)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from .config import Config
from .runlog import run_log, write_text, write_tsv


def _cfg(path):
    return Config.from_json(path) if path else Config()


def _motifs(args):
    from .motifs import load_cisbp_dir, load_meme
    ms = []
    rbp_map = None
    if args.motif_map:
        mm = pd.read_csv(args.motif_map, sep="\t")
        rbp_map = dict(zip(mm.iloc[:, 0].astype(str), mm.iloc[:, 1].astype(str)))
    for p in args.meme or []:
        ms += load_meme(p, rbp_map, source=Path(p).stem)
    if args.cisbp_dir:
        ms += load_cisbp_dir(args.cisbp_dir, args.cisbp_info)
    return ms


def cmd_labels(a):
    from .labels import build_labels
    cfg = _cfg(a.config)
    ex = pd.read_csv(a.experiments, sep="\t")
    lab = build_labels(ex, cfg.labels, base_dir=Path(a.experiments).parent)
    write_tsv(lab, a.out)


def cmd_featurize(a):
    from .features import featurize
    from .io_utils import read_list
    from .motifs import MotifBank
    cfg = _cfg(a.config)
    if a.n_jobs:
        cfg.features.n_jobs = a.n_jobs
    ms = _motifs(a)
    if a.rbps:
        keep = set(read_list(a.rbps))
        ms = [m for m in ms if m.rbp in keep]
    bank = MotifBank(ms, cfg.features.pseudocount, cfg.features.rel_score_threshold)
    ev = pd.read_csv(a.events, sep="\t")
    reg = pd.read_csv(a.regions, sep="\t")
    store = featurize(ev, reg, bank, cfg.features)
    for spec in a.external or []:
        name, path = spec.split("=", 1)
        store.add_external(path, name)
    store.save(a.out)
    print(f"[featurize] wrote {a.out}")


def cmd_evaluate(a):
    from .evaluate import calibration_table, cross_validate, summarize
    from .features import FeatureStore
    from .pipeline import training_table
    cfg = _cfg(a.config)
    store = FeatureStore.load(a.features)
    lab = pd.read_csv(a.labels, sep="\t")
    X, y, meta = training_table(store, lab)
    out = Path(a.out)
    for scheme in a.scheme:
        fm, oof = cross_validate(X, y, meta, cfg.model, scheme, a.n_splits,
                                 extra_baselines=a.baseline, drop_features=a.drop)
        if len(oof) == 0:
            print(f"[evaluate] WARNING scheme '{scheme}' produced no usable test folds "
                  f"(e.g. a single cell line for cell_line splits); no files written for it")
            continue
        write_tsv(fm, out / f"cv_{scheme}_folds.tsv")
        write_tsv(oof, out / f"cv_{scheme}_oof.tsv")
        write_tsv(summarize(fm), out / f"cv_{scheme}_summary.tsv", index=True)
        write_tsv(calibration_table(oof["y"], oof["p_edge_prior"]),
                  out / f"cv_{scheme}_calibration.tsv")
        print(summarize(fm).filter(like="auprc").round(3).to_string())


def cmd_train(a):
    from .features import FeatureStore
    from .io_utils import read_list
    from .pipeline import train
    cfg = _cfg(a.config)
    if a.heldout_rbps:
        cfg.heldout_rbps = read_list(a.heldout_rbps)
    store = FeatureStore.load(a.features)
    lab = pd.read_csv(a.labels, sep="\t")
    train(store, lab, cfg, a.out)


def cmd_predict(a):
    from .features import FeatureStore
    from .io_utils import read_list
    from .pipeline import heldout_report, predict
    cfg = _cfg(a.config)
    store = FeatureStore.load(a.features)
    lab = pd.read_csv(a.labels, sep="\t") if a.labels else None
    rbps = read_list(a.rbps) if a.rbps else None
    pred = predict(a.model, store, cfg, lab, rbps, a.binding_col, a.min_prior)
    write_tsv(pred, a.out)
    rep = heldout_report(pred) if lab is not None else {}
    if rep:
        write_text(Path(a.out).with_suffix(".heldout.json"), json.dumps(rep, indent=2))
        print("[predict] held-out RBP AUPRC:", round(rep["all_heldout"].get("auprc", float("nan")), 3))


def cmd_regulons(a):
    from .regulon import (annotate_with_coexpression, build_regulons,
                          event_priors_to_isoforms, regulon_activity)
    pred = pd.read_csv(a.priors, sep="\t")
    iso = pd.read_csv(a.isoform_map, sep="\t")
    ip = event_priors_to_isoforms(pred, iso, agg=a.agg)
    write_tsv(ip, Path(a.out) / "isoform_priors.tsv")
    score = "prior"
    if a.grn_edges:
        ann = annotate_with_coexpression(ip, pd.read_csv(a.grn_edges, sep="\t"),
                                         a.threshold, a.top_frac)
        write_tsv(ann, Path(a.out) / "edges_annotated.tsv")
    reg = build_regulons(ip, a.threshold, a.min_size, a.max_size, score_col=score)
    write_tsv(reg, Path(a.out) / "regulons.tsv")
    print(f"[regulons] {reg['rbp'].nunique()} regulons, {len(reg)} members")
    if a.usage:
        usage = pd.read_csv(a.usage, sep="\t", index_col=0)
        expr = pd.read_csv(a.iso_expr, sep="\t", index_col=0) if a.iso_expr else None
        iso_gene = iso.drop_duplicates("isoform_id").set_index("isoform_id")["gene_id"]
        res = regulon_activity(usage, reg, expr, iso_gene, n_perm=a.n_perm, seed=a.seed)
        for k, v in res.items():
            write_tsv(v, Path(a.out) / f"activity_{k}.tsv", index=k not in ("summary", "params"))
        print(f"[regulons] activity for {res['activity'].shape[1]} RBPs x "
              f"{res['activity'].shape[0]} samples")


def _named_dirs(items):
    out = {}
    for it in items:
        name, _, path = it.partition("=")
        if not path:
            name, path = Path(it).name, it
        out[name] = path
    return out


def cmd_plot_eval(a):
    from .plotting import make_eval_figures
    make_eval_figures(_named_dirs(a.eval_dir), a.out, a.model, a.features, a.labels,
                      a.heldout_json, tuple(a.format))


def cmd_plot_regulons(a):
    from .plotting import make_regulon_figures
    make_regulon_figures(a.regulon_dir, a.out, a.metadata, a.group_col, a.sample_col,
                         a.rbp_expr, a.usage, a.embedding, a.detail_rbps, a.threshold,
                         a.top_k, tuple(a.format))


def cmd_demo(a):
    from .synthetic import run_demo
    run_demo(a.out, seed=a.seed)


_INPUT_ARGS = ("config", "experiments", "events", "regions", "meme", "motif_map",
               "cisbp_dir", "cisbp_info", "rbps", "external", "features", "labels",
               "heldout_rbps", "model", "priors", "isoform_map", "grn_edges", "usage",
               "iso_expr", "eval_dir", "heldout_json", "regulon_dir", "metadata",
               "rbp_expr", "embedding")


def _input_paths(a) -> list:
    """Every file or directory argument of the command, for the run log."""
    out = []
    for k in _INPUT_ARGS:
        v = getattr(a, k, None)
        for item in (v if isinstance(v, list) else [v]):
            if item:
                out.append(str(item).split("=", 1)[-1] if k in ("external", "eval_dir")
                           else item)
    return out


def main(argv=None):
    p = argparse.ArgumentParser(prog="edgeprior", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--log-dir", default="logs",
                   help="where to write the run log (<step>_<YYYYmmdd-HHMMSS>.log)")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("labels"); s.set_defaults(fn=cmd_labels)
    s.add_argument("--experiments", required=True); s.add_argument("--out", required=True)
    s.add_argument("--config")

    s = sub.add_parser("featurize"); s.set_defaults(fn=cmd_featurize)
    s.add_argument("--events", required=True); s.add_argument("--regions", required=True)
    s.add_argument("--meme", nargs="*", help="MEME motif file(s): RBNS, RNAcompete, ...")
    s.add_argument("--motif-map", help="TSV motif_id<TAB>rbp overriding MEME names")
    s.add_argument("--cisbp-dir"); s.add_argument("--cisbp-info")
    s.add_argument("--rbps", help="restrict to these RBPs (one per line)")
    s.add_argument("--external", nargs="*", help="name=path long TSVs (DeepRiPe, eCLIP, embeddings)")
    s.add_argument("--n-jobs", type=int); s.add_argument("--config")
    s.add_argument("--out", required=True)

    s = sub.add_parser("evaluate"); s.set_defaults(fn=cmd_evaluate)
    s.add_argument("--features", required=True); s.add_argument("--labels", required=True)
    s.add_argument("--scheme", nargs="+", default=["rbp", "rbp_gene", "cell_line"])
    s.add_argument("--n-splits", type=int, default=5)
    s.add_argument("--baseline", nargs="*", help="feature columns to score as baselines")
    s.add_argument("--drop", nargs="*", help="feature prefixes to drop (ablation)")
    s.add_argument("--config"); s.add_argument("--out", required=True)

    s = sub.add_parser("train"); s.set_defaults(fn=cmd_train)
    s.add_argument("--features", required=True); s.add_argument("--labels", required=True)
    s.add_argument("--heldout-rbps"); s.add_argument("--config")
    s.add_argument("--out", required=True)

    s = sub.add_parser("predict"); s.set_defaults(fn=cmd_predict)
    s.add_argument("--model", required=True); s.add_argument("--features", required=True)
    s.add_argument("--labels"); s.add_argument("--rbps")
    s.add_argument("--binding-col", nargs="*", help="ext columns that flag direct binding")
    s.add_argument("--min-prior", type=float, default=0.0)
    s.add_argument("--config"); s.add_argument("--out", required=True)

    s = sub.add_parser("regulons"); s.set_defaults(fn=cmd_regulons)
    s.add_argument("--priors", required=True); s.add_argument("--isoform-map", required=True)
    s.add_argument("--agg", choices=["max", "noisy_or"], default="max")
    s.add_argument("--threshold", type=float, default=0.5)
    s.add_argument("--min-size", type=int, default=5); s.add_argument("--max-size", type=int)
    s.add_argument("--grn-edges", help="TSV rbp, isoform_id, importance (GRNBoost2)")
    s.add_argument("--top-frac", type=float, default=1.0,
                   help="fraction of each target's co-expression regulators counted as "
                        "detected; 1.0 (D22) counts every reported edge")
    s.add_argument("--usage", help="samples x isoforms usage TSV (first col = sample)")
    s.add_argument("--iso-expr", help="samples x isoforms TPM TSV, for null matching")
    s.add_argument("--n-perm", type=int, default=200)
    s.add_argument("--seed", type=int, default=0, help="seed for the permutation null")
    s.add_argument("--out", required=True)

    s = sub.add_parser("plot-eval", help="figures from `evaluate` (and train/predict) outputs")
    s.set_defaults(fn=cmd_plot_eval)
    s.add_argument("--eval-dir", nargs="+", required=True,
                   help="evaluate output dir(s); name=dir to label runs (e.g. full=eval no_eclip=eval2)")
    s.add_argument("--model", help="model dir (feature importance)")
    s.add_argument("--features", help="feature store (with --labels: RNA-map figures)")
    s.add_argument("--labels")
    s.add_argument("--heldout-json", help="priors.heldout.json from predict")
    s.add_argument("--format", nargs="+", default=["png"], choices=["png", "pdf", "svg"])
    s.add_argument("--out", required=True)

    s = sub.add_parser("plot-regulons", help="figures from `regulons` outputs")
    s.set_defaults(fn=cmd_plot_regulons)
    s.add_argument("--regulon-dir", required=True)
    s.add_argument("--metadata", help="sample sheet TSV (first column = sample id)")
    s.add_argument("--sample-col"); s.add_argument("--group-col")
    s.add_argument("--rbp-expr", help="samples x genes (symbols) TPM, e.g. 08_study_usage output")
    s.add_argument("--usage", help="samples x isoforms usage (regulon detail + PCA fallback)")
    s.add_argument("--embedding", help="samples x 2 coordinates TSV (e.g. UMAP of metacells)")
    s.add_argument("--detail-rbps", nargs="*")
    s.add_argument("--threshold", type=float, default=0.5)
    s.add_argument("--top-k", type=int, default=8)
    s.add_argument("--format", nargs="+", default=["png"], choices=["png", "pdf", "svg"])
    s.add_argument("--out", required=True)

    s = sub.add_parser("demo"); s.set_defaults(fn=cmd_demo)
    s.add_argument("--out", default="demo_out"); s.add_argument("--seed", type=int, default=0)

    a = p.parse_args(argv)
    with run_log(f"edgeprior_{a.cmd.replace('-', '_')}", a, inputs=_input_paths(a),
                 log_dir=a.log_dir):
        a.fn(a)


if __name__ == "__main__":
    main()
