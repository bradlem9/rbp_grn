"""05_motifs RBNS PWM builder: real enrichment gives a motif, flat tables give none (D10)."""
import importlib.util
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

DP = Path(__file__).resolve().parent.parent / "data_procurement"
sys.path.insert(0, str(DP))                       # 05_motifs imports its sibling encode_api
_spec = importlib.util.spec_from_file_location("motifs05", DP / "05_motifs.py")
m05 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m05)

KMERS = ["".join(p) for p in itertools.product("ACGU", repeat=5)]


def _table(planted: dict, noise_sd=0.05, seed=0):
    rng = np.random.default_rng(seed)
    r = {k: 1 + abs(rng.normal(0, noise_sd)) for k in KMERS}
    r.update(planted)
    return pd.Series(r).sort_values(ascending=False)


def _consensus(pwm):
    return "".join("ACGU"[i] for i in pwm.argmax(1))


def test_enriched_table_gives_expected_motif():
    pwm = m05.kmers_to_pwm(_table({"GCAUG": 8, "UGCAU": 6, "CAUGA": 3, "GCACG": 3}), top=10)
    assert pwm is not None and "GCAUG" in _consensus(pwm)


def test_flat_table_gives_no_motif():
    assert m05.kmers_to_pwm(_table({}, noise_sd=0.01), top=10) is None


def test_min_enrichment_boundary():
    flat = dict.fromkeys(KMERS, 1.0)
    at = pd.Series({**flat, "GCAUG": 1.5, "UGCAU": 1.4}).sort_values(ascending=False)
    below = pd.Series({**flat, "GCAUG": 1.49, "UGCAU": 1.4}).sort_values(ascending=False)
    assert m05.kmers_to_pwm(at, top=10) is not None        # R = 1.5 is enough
    assert m05.kmers_to_pwm(below, top=10) is None
