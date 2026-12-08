"""Synthetic data with a planted, position-dependent RNA map, and an end-to-end
demo. Used to check that every stage runs and that the model recovers signal it
should recover; it says nothing about performance on real ENCODE data.

Ground truth: an RBP regulates an event when copies of its motif are planted in
a region channel (functional w.p. 0.75). Downstream-intron binding promotes
inclusion (dPSI_KD < 0); upstream-intron / alternative-exon binding promotes
skipping (dPSI_KD > 0). A small fraction of indirect (motif-free) targets,
knockdown false negatives and noise positives are added.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .motifs import Motif, write_meme

CHANNELS = ("up_intron", "alt_exon", "down_intron")
BG = np.array([0.27, 0.20, 0.20, 0.33])
ALPH = np.array(list("ACGU"))


def _rand_seq(rng, n):
    return "".join(ALPH[rng.choice(4, size=n, p=BG)])


def _sample_site(rng, pwm):
    return "".join(ALPH[[rng.choice(4, p=row) for row in pwm]])


def _plant(rng, seq, pwm, copies):
    s = list(seq)
    w = pwm.shape[0]
    for _ in range(copies):
        if len(s) <= w:
            break
        pos = rng.integers(0, len(s) - w)
        s[pos:pos + w] = list(_sample_site(rng, pwm))
    return "".join(s)


def make_synthetic(outdir, seed: int = 0, n_genes: int = 300, n_rbps: int = 30,
                   n_samples: int = 60) -> dict:
    rng = np.random.default_rng(seed)
    out = Path(outdir)
    (out / "kd").mkdir(parents=True, exist_ok=True)

    # --- RBPs and motifs
    rbps = [f"RBP{i:02d}" for i in range(n_rbps)]
    motifs = []
    for r in rbps:
        w = int(rng.integers(5, 8))
        cons = rng.choice(4, size=w)
        pwm = np.full((w, 4), 0.05)
        pwm[np.arange(w), cons] = 0.85
        motifs.append(Motif(f"M_{r}", r, pwm, "synthetic"))
    write_meme(motifs, out / "motifs.meme")
    pwm_of = {m.rbp: m.pwm for m in motifs}

    # --- events and regions
    ev_rows, reg_rows, truth = [], [], []
    for g in range(n_genes):
        chrom = f"chr{int(rng.integers(1, 11))}"
        pos = int(rng.integers(1e5, 1e7))
        for k in range(int(rng.integers(1, 4))):
            e1, s2 = pos, pos + 300
            e2 = s2 + int(rng.integers(60, 180))
            s3 = e2 + 300
            pos = s3 + 1000
            eid = f"G{g:04d};SE:{chrom}:{e1}-{s2}:{e2}-{s3}:+"
            seqs = {"up_intron": _rand_seq(rng, 250), "alt_exon": _rand_seq(rng, e2 - s2),
                    "down_intron": _rand_seq(rng, 250)}
            for r in rbps:
                reg, direction, chan = False, 0, ""
                if rng.random() < 0.10:
                    chan = CHANNELS[int(rng.integers(0, 3))]
                    seqs[chan] = _plant(rng, seqs[chan], pwm_of[r], int(rng.integers(2, 4)))
                    if rng.random() < 0.75:
                        reg = True
                        direction = 1 if chan == "down_intron" else -1  # +1 promotes inclusion
                elif rng.random() < 0.008:                              # indirect target
                    reg, direction = True, int(rng.choice([-1, 1]))
                if reg:
                    truth.append({"rbp": r, "event_id": eid, "direction": direction,
                                  "channel": chan or "indirect"})
            ev_rows.append({"event_id": eid, "gene_id": f"G{g:04d}", "chrom": chrom,
                            "strand": "+", "event_type": "SE",
                            "ss3_score": rng.normal(8, 2), "ss5_score": rng.normal(8, 2)})
            for c in CHANNELS:
                reg_rows.append({"event_id": eid, "channel": c, "sequence": seqs[c]})
    events = pd.DataFrame(ev_rows)
    regions = pd.DataFrame(reg_rows)
    truth = pd.DataFrame(truth)
    events.to_csv(out / "events.tsv", sep="\t", index=False)
    regions.to_csv(out / "regions.tsv", sep="\t", index=False)
    truth.to_csv(out / "truth_edges.tsv", sep="\t", index=False)

    # --- knockdown experiments (generic format)
    tset = {(t.rbp, t.event_id): t.direction for t in truth.itertuples()}
    k562 = rbps[:22]
    hepg2 = rbps[4:22]
    inactive_hepg2 = set(rng.choice(hepg2, size=2, replace=False))
    exps = []
    for cl, lst in (("K562", k562), ("HepG2", hepg2)):
        for r in lst:
            eff = float(rng.uniform(0.55, 0.95))
            if r == "RBP05" and cl == "HepG2":
                eff = 0.3                                          # fails QC
            rows = []
            for eid in events["event_id"]:
                testable = rng.random() < 0.85
                d = tset.get((r, eid), 0)
                if d and not (cl == "HepG2" and r in inactive_hepg2) and rng.random() > 0.2:
                    dpsi = -d * rng.uniform(0.1, 0.4) * eff / 0.75
                    fdr = rng.uniform(1e-6, 0.01)
                elif rng.random() < 0.003:
                    dpsi, fdr = rng.choice([-1, 1]) * 0.12, 0.01
                else:
                    dpsi, fdr = rng.normal(0, 0.02), rng.uniform(0.05, 1)
                rows.append({"event_id": eid, "dpsi": dpsi if testable else np.nan,
                             "fdr": fdr if testable else np.nan, "testable": testable})
            p = f"kd/{r}_{cl}.tsv"
            pd.DataFrame(rows).to_csv(out / p, sep="\t", index=False)
            exps.append({"experiment_id": f"{r}_{cl}_shRNA", "rbp": r, "cell_line": cl,
                         "method": "shRNA", "kd_efficiency": round(eff, 3),
                         "format": "generic", "path": p})
    pd.DataFrame(exps).to_csv(out / "experiments.tsv", sep="\t", index=False)

    # --- isoforms (2-3 per gene) and their event signs
    iso_rows = []
    for g, evs in events.groupby("gene_id")["event_id"]:
        evs = list(evs)
        n_iso = int(rng.integers(2, 4))
        pattern = rng.choice([-1, 1], size=(n_iso, len(evs)))
        pattern[0], pattern[1] = 1, -1                   # every event has both forms
        for i in range(n_iso):
            for j, e in enumerate(evs):
                iso_rows.append({"event_id": e, "isoform_id": f"{g}.T{i}",
                                 "gene_id": g, "sign": int(pattern[i, j])})
    iso = pd.DataFrame(iso_rows)
    iso.to_csv(out / "isoform_events.tsv", sep="\t", index=False)

    # --- sample-level isoform usage driven by latent RBP activities
    samples = [f"S{i:03d}" for i in range(n_samples)]
    A = pd.DataFrame(rng.normal(size=(n_samples, n_rbps)), index=samples, columns=rbps)
    # two conditions; a few RBPs change activity between them (differential-activity demo)
    cond = np.where(np.arange(n_samples) < n_samples // 2, "control", "treated")
    treated = cond == "treated"
    for r, shift in (("RBP00", 1.5), ("RBP01", 1.2), ("RBP02", -1.2), (rbps[-1], -1.5)):
        A.loc[treated, r] += shift
    pd.DataFrame({"sample": samples, "condition": cond}).to_csv(out / "sample_meta.tsv",
                                                                   sep="\t", index=False)
    emb = np.column_stack([np.where(treated, 3.0, 0.0) + rng.normal(0, 1, n_samples),
                           A["RBP03"].to_numpy() + rng.normal(0, 0.5, n_samples)])
    pd.DataFrame(emb, index=samples, columns=["UMAP1", "UMAP2"]).to_csv(out / "embedding.tsv",
                                                                         sep="\t")
    eff_tab = iso.merge(truth, on="event_id")
    eff_tab["b"] = eff_tab["direction"] * eff_tab["sign"] * 0.8
    isoforms = iso.drop_duplicates("isoform_id")[["isoform_id", "gene_id"]]
    eta = pd.DataFrame(rng.normal(0, 0.5, size=(n_samples, len(isoforms))) +
                       rng.normal(0, 1, size=len(isoforms)),
                       index=samples, columns=isoforms["isoform_id"].to_numpy())
    shift = np.zeros(eta.shape)
    col = {c: k for k, c in enumerate(eta.columns)}
    for (r, i), b in eff_tab.groupby(["rbp", "isoform_id"])["b"].sum().items():
        shift[:, col[i]] += b * A[r].to_numpy()
    eta = eta + shift
    u_parts, t_parts = [], []
    for g, ids in isoforms.groupby("gene_id")["isoform_id"]:
        e = np.exp(eta[list(ids)])
        u = e.div(e.sum(axis=1), axis=0)
        gt = np.exp(rng.normal(3, 1) + rng.normal(0, 0.3, size=n_samples))
        u_parts.append(u)
        t_parts.append(u.mul(gt, axis=0))
    usage, tpm = pd.concat(u_parts, axis=1), pd.concat(t_parts, axis=1)
    usage.to_csv(out / "usage.tsv", sep="\t")
    tpm.to_csv(out / "iso_tpm.tsv", sep="\t")
    A.to_csv(out / "true_activity.tsv", sep="\t")
    np.exp(2 + 0.6 * A + rng.normal(0, 0.8, size=A.shape)).to_csv(out / "rbp_expr.tsv", sep="\t")
    return {"rbps": rbps, "kd_rbps": sorted(set(k562) | set(hepg2)), "n_events": len(events),
            "n_true_edges": len(truth)}


def run_demo(outdir="demo_out", seed: int = 0) -> dict:
    from .cli import main as _cli
    from .config import Config
    out = Path(outdir)
    inp = out / "inputs"

    def cli(argv):                      # every step logs to <outdir>/logs/
        _cli(["--log-dir", str(out / "logs")] + list(argv))

    info = make_synthetic(inp, seed)
    print(f"[demo] synthetic data: {info['n_events']} events, {len(info['rbps'])} RBPs "
          f"({len(info['kd_rbps'])} with knockdowns), {info['n_true_edges']} true edges")
    cfg = Config()
    cfg.features.n_shuffles = 3
    cfg.model.max_iter = 250
    cfg.model.min_samples_leaf = 20
    cfg.to_json(out / "config.json")
    c = ["--config", str(out / "config.json")]
    cli(["labels", "--experiments", str(inp / "experiments.tsv"), "--out", str(out / "labels.tsv")] + c)
    cli(["featurize", "--events", str(inp / "events.tsv"), "--regions", str(inp / "regions.tsv"),
         "--meme", str(inp / "motifs.meme"), "--out", str(out / "features")] + c)
    cli(["evaluate", "--features", str(out / "features"), "--labels", str(out / "labels.tsv"),
         "--scheme", "rbp", "cell_line", "--n-splits", "4", "--out", str(out / "eval")] + c)
    cli(["train", "--features", str(out / "features"), "--labels", str(out / "labels.tsv"),
         "--out", str(out / "model")] + c)
    cli(["predict", "--model", str(out / "model"), "--features", str(out / "features"),
         "--labels", str(out / "labels.tsv"), "--out", str(out / "priors.tsv")] + c)
    cli(["regulons", "--priors", str(out / "priors.tsv"),
         "--isoform-map", str(inp / "isoform_events.tsv"), "--threshold", "0.5",
         "--usage", str(inp / "usage.tsv"), "--iso-expr", str(inp / "iso_tpm.tsv"),
         "--n-perm", "100", "--out", str(out / "regulons")])

    cli(["plot-eval", "--eval-dir", str(out / "eval"), "--model", str(out / "model"),
         "--features", str(out / "features"), "--labels", str(out / "labels.tsv"),
         "--heldout-json", str(out / "priors.heldout.json"), "--out", str(out / "figures" / "eval")])
    cli(["plot-regulons", "--regulon-dir", str(out / "regulons"),
         "--metadata", str(inp / "sample_meta.tsv"), "--group-col", "condition",
         "--rbp-expr", str(inp / "rbp_expr.tsv"), "--usage", str(inp / "usage.tsv"),
         "--embedding", str(inp / "embedding.tsv"), "--out", str(out / "figures" / "regulons")])

    # --- compare with ground truth
    act = pd.read_csv(out / "regulons" / "activity_activity.tsv", sep="\t", index_col=0)
    true = pd.read_csv(inp / "true_activity.tsv", sep="\t", index_col=0)
    meta = json.loads((out / "model" / "training_summary.json").read_text())
    held, trained = set(meta["heldout_rbps"]), set(meta["training_rbps"])
    rows = []
    for r in act.columns:
        rho = act[r].corr(true.loc[act.index, r], method="spearman")
        grp = "heldout" if r in held else "trained" if r in trained else "no_knockdown"
        rows.append({"rbp": r, "group": grp, "spearman_vs_truth": rho})
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(out / "activity_vs_truth.tsv", sep="\t", index=False)
    print("[demo] regulon activity vs. true latent activity (mean Spearman by group):")
    print(cmp_.groupby("group")["spearman_vs_truth"].agg(["count", "mean"]).round(3).to_string())
    return {"activity_vs_truth": cmp_}
