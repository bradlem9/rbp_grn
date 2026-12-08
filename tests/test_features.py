"""Feature store: round trip, atomic save, and external-table event checks."""
import numpy as np
import pandas as pd
import pytest

from edgeprior.config import FeatureConfig
from edgeprior.features import FeatureStore, featurize
from edgeprior.motifs import Motif, MotifBank
from edgeprior.runlog import DataCheckError


def _store():
    rng = np.random.default_rng(0)
    ev = pd.DataFrame({"event_id": [f"E{i}" for i in range(6)], "gene_id": "G",
                       "chrom": "chr1", "strand": "+", "event_type": ["SE"] * 5 + ["AF"]})
    reg = pd.DataFrame([{"event_id": e, "channel": c,
                         "sequence": "".join(rng.choice(list("ACGU"), 60))}
                        for e in ev["event_id"] for c in ("up_flank", "alt")])
    bank = MotifBank([Motif("m", "RBPX", np.full((4, 4), 0.25) + np.eye(4) * 0.5)])
    return featurize(ev, reg, bank, FeatureConfig(n_shuffles=2), verbose=False)


def test_featurize_drops_af_and_round_trips(tmp_path):
    st = _store()
    assert "E5" not in st.event_ids and len(st.event_ids) == 5
    st.save(tmp_path / "fs")
    back = FeatureStore.load(tmp_path / "fs")
    pd.testing.assert_frame_equal(back.seq.sort_index(), st.seq.sort_index(),
                                  check_dtype=False)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["fs"]   # no temporary dirs left


def test_external_table_must_share_events(tmp_path):
    st = _store()
    good = pd.DataFrame({"event_id": st.event_ids, "score": 1.0})
    good.to_csv(tmp_path / "good.tsv", sep="\t", index=False)
    st.add_external(tmp_path / "good.tsv", "good")
    bad = pd.DataFrame({"event_id": ["other1", "other2"], "score": 1.0})
    bad.to_csv(tmp_path / "bad.tsv", sep="\t", index=False)
    with pytest.raises(DataCheckError):
        st.add_external(tmp_path / "bad.tsv", "bad")
