"""Smoke tests: python -m pytest tests -q   (or: python tests/test_smoke.py)"""
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from edgeprior.config import Config, FeatureConfig, ModelConfig
from edgeprior.labels import load_rmats_se, load_suppa_dpsi, assign_labels
from edgeprior.motifs import Motif, MotifBank, load_cisbp_dir, load_meme, write_meme
from edgeprior.sequence import dinuc_counts, dinuc_shuffle, encode


def test_dinuc_shuffle_preserves_counts():
    rng = np.random.default_rng(1)
    s = encode("ACGUUGCAUGCAUGGGAUUCAGCUAGCUAGCNNACGU" * 4)
    for _ in range(20):
        sh = dinuc_shuffle(s, rng)
        assert (dinuc_counts(s) == dinuc_counts(sh)).all()
        assert sh[0] == s[0] and sh[-1] == s[-1]


def test_pwm_scan_finds_site():
    m = Motif("m", "X", np.array([[.97, .01, .01, .01], [.01, .01, .97, .01], [.01, .01, .01, .97]]))
    bank = MotifBank([m])
    hit = bank.scan(encode("CCCCAGUCCCC"))[0]
    miss = bank.scan(encode("CCCCCCCCCCC"))[0]
    assert hit[0] > 0.99 and hit[2] == 1 and miss[2] == 0 and hit[1] > miss[1]
    assert np.isnan(bank.scan(encode("AG"))[0][1])       # too short -> NaN


def test_meme_and_cisbp_roundtrip():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        m = Motif("M1", "PTBP1", np.array([[.1, .2, .3, .4], [.4, .3, .2, .1]]))
        write_meme([m], d / "x.meme")
        got = load_meme(d / "x.meme")[0]
        assert got.rbp == "PTBP1" and np.allclose(got.pwm, m.pwm)
        (d / "pwms").mkdir()
        pd.DataFrame({"Pos": [1, 2], "A": [.1, .4], "C": [.2, .3], "G": [.3, .2], "U": [.4, .1]}) \
            .to_csv(d / "pwms" / "M001_0.6.txt", sep="\t", index=False)
        pd.DataFrame({"Motif_ID": ["M001_0.6"], "RBP_Name": ["HNRNPA1"]}) \
            .to_csv(d / "info.txt", sep="\t", index=False)
        c = load_cisbp_dir(d / "pwms", d / "info.txt")[0]
        assert c.rbp == "HNRNPA1" and np.allclose(c.pwm, m.pwm)


def test_rmats_and_suppa_loaders():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        pd.DataFrame({
            "ID": [1, 2], "GeneID": ['"ENSG1"', '"ENSG2"'], "chr": ["chr1", "chr2"], "strand": ["+", "-"],
            "exonStart_0base": [199, 499], "exonEnd": [300, 600], "upstreamES": [0, 300],
            "upstreamEE": [100, 400], "downstreamES": [399, 699], "downstreamEE": [500, 800],
            "IJC_SAMPLE_1": ["20,30", "1,2"], "SJC_SAMPLE_1": ["5,5", "0,1"],
            "IJC_SAMPLE_2": ["10,12", "3,3"], "SJC_SAMPLE_2": ["20,18", "1,1"],
            "PValue": [1e-5, 0.5], "FDR": [1e-4, 0.8], "IncLevel1": ["0.8,0.8", "0.5,0.5"],
            "IncLevel2": ["0.3,0.3", "0.5,0.5"], "IncLevelDifference": [0.5, 0.0]
        }).to_csv(d / "SE.MATS.JCEC.txt", sep="\t", index=False)
        r = load_rmats_se(d / "SE.MATS.JCEC.txt", kd_is_sample1=False)
        assert r.loc[r.event_id == "ENSG1;SE:chr1:100-200:300-400:+", "dpsi"].item() == -0.5
        assert r.set_index("event_id")["testable"].tolist().count(True) == 1
        (d / "x.dpsi").write_text("ctrl-kd_dPSI\tctrl-kd_p-val\nE1;SE:chr1:1-2:3-4:+\t0.3\t0.001\n"
                                  "E2;SE:chr1:5-6:7-8:+\t0.01\t0.9\n")
        s = load_suppa_dpsi(d / "x.dpsi")
        lab = assign_labels(s, Config().labels)
        assert lab.tolist() == [1.0, 0.0]


def test_backends_and_explain():
    rng = np.random.default_rng(0)
    X = pd.DataFrame(rng.normal(size=(600, 5)), columns=list("abcde"))
    X.iloc[::7, 2] = np.nan
    y = (X["a"] + 0.5 * rng.normal(size=600) > 1).astype(int)
    groups = np.arange(600) // 3
    from edgeprior.model import EdgePriorModel
    for backend in ("sklearn", "lightgbm"):
        for cal in ("isotonic", "platt", "none"):
            m = EdgePriorModel(ModelConfig(backend=backend, calibration=cal, max_iter=50,
                                           min_samples_leaf=10)).fit(X, y, groups)
            p = m.predict_proba(X)
            assert p.min() >= 0 and p.max() <= 1
    sh = EdgePriorModel(ModelConfig(backend="lightgbm", max_iter=30)).fit(X, y, groups).explain(X, 50)
    assert sh.abs().mean().idxmax() == "a"


def test_plotting_minimal():
    """Plot functions run on tiny synthetic eval/regulon outputs."""
    import tempfile
    from edgeprior.plotting import make_eval_figures, make_regulon_figures
    rng = np.random.default_rng(0)
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "eval").mkdir()
        n = 400
        y = (rng.random(n) < 0.1).astype(int)
        oof = pd.DataFrame({"rbp": rng.choice(["A", "B", "C"], n), "y": y,
                            "p_edge_prior": np.clip(0.1 + 0.3 * y + rng.normal(0, .1, n), 0, 1),
                            "score_random": rng.random(n), "fold": "rbp0"})
        oof.to_csv(d / "eval" / "cv_rbp_oof.tsv", sep="\t", index=False)
        pd.DataFrame([{"fold": "rbp0", "method": m, "auprc": a, "auroc": .7, "base_rate": .1,
                       "precision@recall0.25": a} for m, a in (("edge_prior", .4), ("random", .1))]
                     ).to_csv(d / "eval" / "cv_rbp_folds.tsv", sep="\t", index=False)
        make_eval_figures({"run": d / "eval"}, d / "fig_eval")
        (d / "reg").mkdir()
        samples = [f"S{i}" for i in range(20)]
        act = pd.DataFrame(rng.normal(size=(20, 4)), index=samples, columns=list("WXYZ"))
        for k in ("activity", "z"):
            act.to_csv(d / "reg" / f"activity_{k}.tsv", sep="\t")
        pd.DataFrame(rng.random((20, 4)), index=samples, columns=list("WXYZ")) \
            .to_csv(d / "reg" / "activity_p.tsv", sep="\t")
        pd.DataFrame({"rbp": list("WXYZ"), "size": 6, "n_pos": 3, "n_neg": 3}) \
            .to_csv(d / "reg" / "activity_summary.tsv", sep="\t")
        pd.DataFrame({"sample": samples, "grp": ["a"] * 10 + ["b"] * 10}) \
            .to_csv(d / "meta.tsv", sep="\t", index=False)
        g = make_regulon_figures(d / "reg", d / "fig_reg", metadata=d / "meta.tsv", group_col="grp")
        assert (d / "fig_reg" / "activity_heatmap.png").exists() and len(g.items) >= 4


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v(); print("ok", k)
