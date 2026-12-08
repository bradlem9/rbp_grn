"""Training-table join: real ID mismatches fail; unbuilt event types are set aside."""
import numpy as np
import pandas as pd
import pytest

from edgeprior.config import FeatureConfig
from edgeprior.features import featurize
from edgeprior.motifs import Motif, MotifBank
from edgeprior.pipeline import event_type_of, training_table
from edgeprior.runlog import DataCheckError

IDS = [f"G{i};SE:chr1:{100 * i}-{100 * i + 10}:{100 * i + 20}-{100 * i + 30}:+" for i in range(8)]


def _store():
    rng = np.random.default_rng(1)
    ev = pd.DataFrame({"event_id": IDS, "gene_id": [i.split(";")[0] for i in IDS],
                       "chrom": "chr1", "strand": "+", "event_type": "SE"})
    reg = pd.DataFrame([{"event_id": e, "channel": "alt",
                         "sequence": "".join(rng.choice(list("ACGU"), 50))} for e in IDS])
    bank = MotifBank([Motif("m", "RBPX", np.full((4, 4), 0.25) + np.eye(4) * 0.5)])
    return featurize(ev, reg, bank, FeatureConfig(n_shuffles=2), verbose=False)


def _labels(ids):
    return pd.DataFrame({"rbp": "RBPX", "event_id": ids, "cell_line": "K562",
                         "label": [i % 2 for i in range(len(ids))], "dpsi": -0.2})


def test_event_type_of():
    assert event_type_of(IDS[0]) == "SE"
    assert event_type_of("G;AF:chr1:1-2:3:4-5:+") == "AF"
    assert event_type_of("plain_id") is None


def test_training_table_matches_and_sets_aside_unbuilt_types():
    af = [f"G{i};AF:chr1:1-2:3:4-5:+" for i in range(20)]   # more AF than SE labels
    X, y, meta = training_table(_store(), _labels(IDS + af), verbose=False)
    assert len(y) == len(IDS)


def test_training_table_fails_on_id_mismatch():
    other = [i.replace("chr1", "1") for i in IDS]            # e.g. Ensembl contig naming
    with pytest.raises(DataCheckError):
        training_table(_store(), _labels(other), verbose=False)
