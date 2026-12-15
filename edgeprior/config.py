"""Configuration dataclasses. Every threshold named as a parameter in the
planning doc is exposed here so it can be varied in sensitivity analyses."""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field

from .runlog import write_text


@dataclass
class LabelConfig:
    # Positive: |dPSI| >= min_abs_dpsi AND FDR < max_fdr (D3: 0.10 / 0.10; the user chose
    # FDR < 0.10 over the 0.05 first proposed, to keep more true splicing changes)
    min_abs_dpsi: float = 0.10
    max_fdr: float = 0.10
    # Negative: testable, not positive, and |dPSI| < neg_max_abs_dpsi.
    # Events between neg_max_abs_dpsi and min_abs_dpsi are a grey zone -> unlabeled.
    neg_max_abs_dpsi: float = 0.05
    # rMATS testability: mean (IJC+SJC) per replicate, required in BOTH conditions
    min_junction_reads: float = 10.0
    # Drop knockdown experiments with efficiency (fractional depletion, 0-1) below this
    min_kd_efficiency: float = 0.5


@dataclass
class FeatureConfig:
    pseudocount: float = 0.01          # added to PWM probabilities before log-odds
    rel_score_threshold: float = 0.8   # relative PWM score counted as a hit
    n_shuffles: int = 5                # dinucleotide shuffles per region for the null
    min_shuffle_sd: float = 0.1        # floor on null SD so z-scores stay finite
    seed: int = 0
    exclude_event_types: tuple = ("AF",)  # alt. first exons: promoter choice, not RBP
    direct_z_threshold: float = 2.0    # occupancy z needed to flag an edge as "direct"
    n_jobs: int = 1


@dataclass
class ModelConfig:
    backend: str = "auto"              # "auto" | "lightgbm" | "sklearn"
    learning_rate: float = 0.05
    max_iter: int = 400
    max_leaf_nodes: int = 31
    min_samples_leaf: int = 40
    l2: float = 1.0
    balance_classes: bool = True
    calibration: str = "isotonic"      # "isotonic" | "platt" | "none"
    calibration_fraction: float = 0.2  # held-out share used only for calibration
    calibration_group: str = "gene_id" # grouping so calibration rows are unseen genes
    seed: int = 0


@dataclass
class Config:
    labels: LabelConfig = field(default_factory=LabelConfig)
    features: FeatureConfig = field(default_factory=FeatureConfig)
    model: ModelConfig = field(default_factory=ModelConfig)
    # RBPs never shown to the prior; all network-level precision/recall claims
    # should be computed on these only (validation section of the plan).
    heldout_rbps: list = field(default_factory=list)
    heldout_fraction: float = 0.2

    @classmethod
    def from_dict(cls, d: dict) -> "Config":
        d = dict(d or {})
        feats = dict(d.get("features", {}))
        if "exclude_event_types" in feats:
            feats["exclude_event_types"] = tuple(feats["exclude_event_types"])
        return cls(
            labels=LabelConfig(**d.get("labels", {})),
            features=FeatureConfig(**feats),
            model=ModelConfig(**d.get("model", {})),
            heldout_rbps=list(d.get("heldout_rbps", [])),
            heldout_fraction=float(d.get("heldout_fraction", 0.2)),
        )

    @classmethod
    def from_json(cls, path) -> "Config":
        with open(path) as fh:
            return cls.from_dict(json.load(fh))

    def to_dict(self) -> dict:
        d = asdict(self)
        d["features"]["exclude_event_types"] = list(d["features"]["exclude_event_types"])
        return d

    def to_json(self, path) -> None:
        write_text(path, json.dumps(self.to_dict(), indent=2))
