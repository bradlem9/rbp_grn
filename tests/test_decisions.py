"""Thresholds the user signed off (docs/decisions.md): labels (D3, D4), the
co-expression layer (D22) and, with tests/test_study_usage.py, usage filters (D23)."""
import numpy as np
import pandas as pd

from edgeprior.config import LabelConfig
from edgeprior.labels import assign_labels
from edgeprior.regulon import annotate_with_coexpression


def _events(dpsi, fdr):
    return pd.DataFrame({"event_id": [f"G{i}" for i in range(len(dpsi))],
                         "dpsi": dpsi, "fdr": fdr, "testable": True})


def test_label_thresholds_d3_d4():
    cfg = LabelConfig()
    assert (cfg.min_abs_dpsi, cfg.max_fdr, cfg.neg_max_abs_dpsi) == (0.10, 0.10, 0.05)
    # dPSI at/over 0.10 with FDR under 0.10 is positive; FDR 0.05-0.10 was negative before
    df = _events([0.20, 0.20, 0.20, 0.08, 0.02],
                 [0.01, 0.07, 0.50, 0.01, 0.80])
    lab = dict(zip(df["event_id"], assign_labels(df, cfg)))
    assert lab["G0"] == 1 and lab["G1"] == 1       # D3: FDR 0.07 is positive (was unlabeled)
    assert np.isnan(lab["G2"])                      # |dPSI| 0.20 but FDR 0.50: not labelled
    assert np.isnan(lab["G3"])                      # D4 grey zone: 0.05 <= |dPSI| < 0.10
    assert lab["G4"] == 0                           # weak and testable -> negative

    # the same events under the previously proposed FDR 0.05
    old = dict(zip(df["event_id"], assign_labels(df, LabelConfig(max_fdr=0.05))))
    assert np.isnan(old["G1"])


def _priors_and_grn():
    priors = pd.DataFrame({"rbp": ["R1", "R2"], "isoform_id": ["T1", "T1"],
                           "gene_id": "G1", "prior": [0.9, 0.9], "sign": 1})
    # R1 is the strongest of 10 regulators of T1, R2 the weakest
    grn = pd.DataFrame({"rbp": ["R1", "R2"] + [f"X{i}" for i in range(8)],
                        "isoform_id": "T1",
                        "importance": [10.0, 0.1] + list(np.linspace(1, 9, 8))})
    return priors, grn


def test_d22_every_reported_regulator_counts_as_detected():
    priors, grn = _priors_and_grn()
    m = annotate_with_coexpression(priors, grn).set_index("rbp")
    assert m.loc["R1", "category"] == "Supported"
    assert m.loc["R2", "category"] == "Supported"      # weakest edge still counts (D22)
    assert bool(m.loc["R2", "detected"])


def test_top_frac_still_restricts_when_set():
    priors, grn = _priors_and_grn()
    m = annotate_with_coexpression(priors, grn, top_frac=0.1).set_index("rbp")
    assert m.loc["R1", "category"] == "Supported"
    assert m.loc["R2", "category"] == "Prior-only"


def test_pair_without_a_coexpression_edge_is_never_detected():
    """top_frac 1.0 must not make prior-only pairs look co-expression-detected."""
    priors, grn = _priors_and_grn()
    priors = pd.concat([priors, pd.DataFrame([{"rbp": "R3", "isoform_id": "T1",
                                               "gene_id": "G1", "prior": 0.9, "sign": 1}])])
    m = annotate_with_coexpression(priors, grn).set_index("rbp")
    assert m.loc["R3", "category"] == "Prior-only" and not bool(m.loc["R3", "detected"])
