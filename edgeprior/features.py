"""Feature construction for (RBP, event) pairs.

Feature groups (planning doc, Component 3):
  * RBP-specific sequence evidence, position-aware: per region channel
    (e.g. up_intron / alt_exon / down_intron) PWM rel_max, soft occupancy,
    occupancy z vs dinucleotide-shuffled copies of the same region, hits, density.
  * Region properties (RBP-agnostic): channel length and GC, event type, plus any
    numeric columns supplied in the events table (MaxEntScan, phyloP, ...).
  * RBP identity: motif-profile descriptors (composition, IC, width).
  * External features: any long table keyed by (rbp, event_id[, channel]) or
    (event_id[, channel]) -- DeepRiPe/RBPNet predictions, eCLIP overlap,
    autoencoder / RNA-LM embeddings. Prefixed ext__<name>__.

Inputs
  events.tsv : event_id, gene_id, chrom, strand, event_type [, numeric props...]
  regions.tsv: event_id, channel, sequence   (transcript orientation, RNA or DNA)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .config import FeatureConfig
from .io_utils import load_table, save_table
from .runlog import atomic_dir, check_join, log_filter, write_text
from .motifs import MotifBank
from .sequence import dinuc_shuffle, encode, gc_content

EVENT_TYPES = ["SE", "A5", "A3", "RI", "MX", "AF", "AL"]
RESERVED = {"event_id", "gene_id", "chrom", "strand", "event_type"}
SEQ_STATS = ["rel_max", "occ", "occ_z", "hits", "density"]


# --------------------------------------------------------------------------- scanning

def _scan_chunk(rows, bank: MotifBank, rbp_index, cfg: FeatureConfig, seed0: int):
    n_rbp = len(rbp_index)
    out = np.full((len(rows), n_rbp, len(SEQ_STATS)), np.nan, dtype=np.float32)
    for r, (i, seq) in enumerate(rows):
        idx = encode(seq)
        obs = bank.scan(idx)                                    # (M, 4)
        if cfg.n_shuffles > 0 and idx.shape[0] >= 3:
            rng = np.random.default_rng(seed0 + int(i))
            null = np.stack([bank.scan(dinuc_shuffle(idx, rng), want_occ_only=True)[:, 1]
                             for _ in range(cfg.n_shuffles)])   # (S, M)
            mu, sd = null.mean(0), np.maximum(null.std(0, ddof=1) if cfg.n_shuffles > 1
                                              else 0.0, cfg.min_shuffle_sd)
            z = (obs[:, 1] - mu) / sd
        else:
            z = np.full(obs.shape[0], np.nan)
        per_motif = np.column_stack([obs[:, 0], obs[:, 1], z, obs[:, 2], obs[:, 3]])
        for k, ks in enumerate(rbp_index):
            blk = per_motif[ks]
            if np.all(np.isnan(blk)):
                continue
            out[r, k] = np.nanmax(blk, axis=0)                  # best motif per RBP
    return out


def sequence_features(regions: pd.DataFrame, bank: MotifBank, cfg: FeatureConfig,
                      verbose: bool = True) -> pd.DataFrame:
    """Return a wide table indexed by (event_id, rbp) with <channel>__<stat> columns."""
    regions = regions.reset_index(drop=True)
    rbps = bank.rbps
    rbp_index = [np.nonzero(bank.motif_rbp == r)[0] for r in rbps]
    rows = list(zip(regions.index, regions["sequence"].astype(str)))
    if verbose:
        print(f"[features] scanning {len(rows)} regions x {len(bank.motifs)} motifs "
              f"({len(rbps)} RBPs), {cfg.n_shuffles} shuffles each")
    if cfg.n_jobs == 1:
        arr = _scan_chunk(rows, bank, rbp_index, cfg, cfg.seed)
    else:
        from joblib import Parallel, delayed
        chunks = np.array_split(np.arange(len(rows)), max(1, cfg.n_jobs * 4))
        parts = Parallel(n_jobs=cfg.n_jobs)(
            delayed(_scan_chunk)([rows[j] for j in c], bank, rbp_index, cfg, cfg.seed)
            for c in chunks if len(c))
        arr = np.concatenate(parts, axis=0)
    n, R, S = arr.shape
    long = pd.DataFrame(arr.reshape(n * R, S), columns=SEQ_STATS)
    long["event_id"] = np.repeat(regions["event_id"].to_numpy(), R)
    long["channel"] = np.repeat(regions["channel"].to_numpy(), R)
    long["rbp"] = np.tile(np.array(rbps), n)
    wide = long.set_index(["event_id", "rbp", "channel"]).unstack("channel")
    wide.columns = [f"{ch}__{st}" for st, ch in wide.columns]
    wide = wide[sorted(wide.columns)]
    # channel-agnostic summaries
    zc = [c for c in wide.columns if c.endswith("__occ_z")]
    hc = [c for c in wide.columns if c.endswith("__hits")]
    wide["all__occ_z_max"] = wide[zc].max(axis=1)
    wide["all__hits_sum"] = wide[hc].sum(axis=1, min_count=1)
    return wide.astype(np.float32)


def event_features(events: pd.DataFrame, regions: pd.DataFrame) -> pd.DataFrame:
    ev = events.set_index("event_id")
    reg = regions.copy()
    reg["len"] = reg["sequence"].str.len().astype(float)
    reg["gc"] = [gc_content(encode(s)) for s in reg["sequence"].astype(str)]
    w = reg.pivot_table(index="event_id", columns="channel", values=["len", "gc"],
                        aggfunc="first")
    w.columns = [f"ev__{ch}__{st}" for st, ch in w.columns]
    out = pd.DataFrame(index=ev.index)
    out["ev__type"] = ev["event_type"].map({t: i for i, t in enumerate(EVENT_TYPES)})
    out = out.join(w)
    num = [c for c in ev.columns if c not in RESERVED and pd.api.types.is_numeric_dtype(ev[c])]
    for c in num:
        out[f"ev__{c}"] = ev[c]
    return out.astype(np.float32)


def load_external(path, name: str) -> pd.DataFrame:
    """Long table -> wide ext features. Keys: event_id (+ rbp) (+ channel)."""
    df = pd.read_csv(path, sep="\t")
    keys = [k for k in ("event_id", "rbp") if k in df.columns]
    vals = [c for c in df.columns if c not in ("event_id", "rbp", "channel")]
    if "channel" in df.columns:
        w = df.pivot_table(index=keys, columns="channel", values=vals, aggfunc="first")
        w.columns = [f"ext__{name}__{ch}__{v}" for v, ch in w.columns]
    else:
        w = df.set_index(keys)[vals]
        w.columns = [f"ext__{name}__{v}" for v in vals]
    return w.astype(np.float32)


# --------------------------------------------------------------------------- store

class FeatureStore:
    """Everything needed to assemble a feature row for any (rbp, event) pair."""

    def __init__(self, seq: pd.DataFrame, events: pd.DataFrame, event_feats: pd.DataFrame,
                 rbp_feats: pd.DataFrame, external: dict | None = None):
        self.seq = seq                  # (event_id, rbp) -> seq feats
        self.events = events.set_index("event_id") if "event_id" in events else events
        self.event_feats = event_feats  # event_id -> ev feats
        self.rbp_feats = rbp_feats      # rbp -> rbp feats
        self.external = external or {}  # name -> wide df (index event_id or (event_id, rbp))

    @property
    def rbps(self) -> list[str]:
        return sorted(self.seq.index.get_level_values("rbp").unique())

    @property
    def event_ids(self) -> list[str]:
        return list(self.event_feats.index)

    def add_external(self, path, name: str) -> None:
        ext = load_external(path, name)
        # External tables may cover only some RBPs (eCLIP, DeepRiPe panels), but they are
        # built over the same events, so nearly every event should appear in them.
        ext_events = set(ext.index.get_level_values("event_id"))
        check_join(sum(e in ext_events for e in self.event_ids), len(self.event_ids),
                   f"external features '{name}': featurized events present")
        self.external[name] = ext

    def save(self, outdir) -> None:
        """Write the store as a directory that appears only once complete."""
        with atomic_dir(outdir) as tmp:
            save_table(self.seq.reset_index(), tmp / "seq_features")
            save_table(self.events.reset_index(), tmp / "events")
            save_table(self.event_feats, tmp / "event_features")
            save_table(self.rbp_feats, tmp / "rbp_features")
            for k, v in self.external.items():
                save_table(v.reset_index(), tmp / f"ext_{k}")
            write_text(tmp / "external.json", json.dumps(
                {k: list(v.index.names) for k, v in self.external.items()}))

    @classmethod
    def load(cls, outdir) -> "FeatureStore":
        outdir = Path(outdir)
        seq = load_table(outdir / "seq_features").set_index(["event_id", "rbp"])
        seq = seq.drop(columns=[c for c in seq.columns if c.startswith("Unnamed")])
        events = load_table(outdir / "events")
        events = events.drop(columns=[c for c in events.columns if c.startswith("Unnamed")])
        ev = load_table(outdir / "event_features")
        ev.index.name = "event_id"
        rb = load_table(outdir / "rbp_features")
        rb.index.name = "rbp"
        ext = {}
        meta = outdir / "external.json"
        if meta.exists():
            for k, idx in json.loads(meta.read_text()).items():
                t = load_table(outdir / f"ext_{k}")
                ext[k] = t.drop(columns=[c for c in t.columns if c.startswith("Unnamed")]).set_index(idx)
        return cls(seq, events, ev, rb, ext)


def featurize(events: pd.DataFrame, regions: pd.DataFrame, bank: MotifBank,
              cfg: FeatureConfig, verbose: bool = True) -> FeatureStore:
    ev = events.copy()
    if cfg.exclude_event_types:
        drop = ev["event_type"].isin(cfg.exclude_event_types)
        log_filter("features", f"events, excluding types {sorted(set(cfg.exclude_event_types))}",
                   len(ev), int((~drop).sum()))
        ev = ev[~drop]
    keep_ids = set(ev["event_id"])
    reg = regions[regions["event_id"].isin(keep_ids)]
    log_filter("features", "region rows belonging to kept events", len(regions), len(reg))
    with_regions = set(reg["event_id"])
    check_join(len(with_regions), len(keep_ids), "events with at least one region sequence")
    if len(with_regions) < len(keep_ids):
        print(f"[features] {len(keep_ids) - len(with_regions)} events have no region "
              f"sequences; they get event-level features only")
    seq = sequence_features(reg, bank, cfg, verbose)
    return FeatureStore(seq, ev.reset_index(drop=True), event_features(ev, reg),
                        bank.rbp_descriptors())


def build_pair_matrix(store: FeatureStore, pairs: pd.DataFrame) -> pd.DataFrame:
    """pairs: DataFrame with rbp, event_id (+ any meta). Returns feature matrix
    aligned to pairs' row order (NaN where a feature is unavailable)."""
    key = pd.MultiIndex.from_frame(pairs[["event_id", "rbp"]])
    X = store.seq.reindex(key).reset_index(drop=True)
    X = pd.concat([X, store.event_feats.reindex(pairs["event_id"]).reset_index(drop=True),
                   store.rbp_feats.reindex(pairs["rbp"]).reset_index(drop=True)], axis=1)
    for name, ext in store.external.items():
        if list(ext.index.names) == ["event_id"]:
            part = ext.reindex(pairs["event_id"])
        else:
            part = ext.reindex(pd.MultiIndex.from_frame(pairs[list(ext.index.names)]))
        X = pd.concat([X, part.reset_index(drop=True)], axis=1)
    X.index = pairs.index
    return X


def all_pairs(store: FeatureStore, rbps=None) -> pd.DataFrame:
    rbps = list(rbps) if rbps is not None else store.rbps
    ev = store.event_ids
    return pd.DataFrame({"rbp": np.repeat(rbps, len(ev)), "event_id": np.tile(ev, len(rbps))})


def pair_meta(store: FeatureStore, pairs: pd.DataFrame) -> pd.DataFrame:
    meta = store.events.reindex(pairs["event_id"])[["gene_id", "chrom", "event_type"]]
    meta = meta.reset_index(drop=True)
    meta.index = pairs.index
    return pd.concat([pairs, meta], axis=1)
