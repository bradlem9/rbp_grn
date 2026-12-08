"""Gradient-boosted edge-prior model with group-aware probability calibration.

Baseline model of the plan (Component 3, model 1): boosted trees on the pair
feature table, calibrated with isotonic or Platt scaling on a held-out slice of
*unseen genes*, so that the probabilities can be thresholded and combined with
co-expression evidence downstream (Component 1).

A second instance of the same class is used as the *direction* model: trained on
positive pairs only, it predicts P(RBP promotes inclusion | RBP regulates event),
i.e. P(dPSI_KD < 0). This supplies regulon signs for RBPs without knockdowns.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupShuffleSplit

from .config import ModelConfig
from .runlog import atomic_dir, atomic_path, write_text


def _lightgbm_available() -> bool:
    try:
        import lightgbm  # noqa: F401
        return True
    except ImportError:
        return False


class EdgePriorModel:
    def __init__(self, cfg: ModelConfig | None = None):
        self.cfg = cfg or ModelConfig()
        self.estimator_ = None
        self.calibrator_ = None
        self.feature_names_: list[str] = []
        self.backend_: str | None = None
        self.fit_info_: dict = {}

    # ------------------------------------------------------------------ internals
    def _make(self):
        c = self.cfg
        backend = c.backend
        if backend == "auto":
            backend = "lightgbm" if _lightgbm_available() else "sklearn"
        self.backend_ = backend
        if backend == "lightgbm":
            from lightgbm import LGBMClassifier
            return LGBMClassifier(n_estimators=c.max_iter, learning_rate=c.learning_rate,
                                  num_leaves=c.max_leaf_nodes, min_child_samples=c.min_samples_leaf,
                                  reg_lambda=c.l2, subsample=0.8, subsample_freq=1,
                                  colsample_bytree=0.8, random_state=c.seed, verbose=-1)
        from sklearn.ensemble import HistGradientBoostingClassifier
        return HistGradientBoostingClassifier(learning_rate=c.learning_rate, max_iter=c.max_iter,
                                              max_leaf_nodes=c.max_leaf_nodes,
                                              min_samples_leaf=c.min_samples_leaf,
                                              l2_regularization=c.l2, early_stopping=False,
                                              random_state=c.seed)

    @staticmethod
    def _weights(y: np.ndarray, balance: bool) -> np.ndarray | None:
        if not balance:
            return None
        pos = y.mean()
        if pos in (0, 1):
            return None
        return np.where(y == 1, 0.5 / pos, 0.5 / (1 - pos))

    def _align(self, X: pd.DataFrame) -> pd.DataFrame:
        return X.reindex(columns=self.feature_names_).astype(np.float32)

    # ------------------------------------------------------------------ API
    def fit(self, X: pd.DataFrame, y, groups=None) -> "EdgePriorModel":
        y = np.asarray(y).astype(int)
        self.feature_names_ = list(X.columns)
        X = X.astype(np.float32)
        c = self.cfg
        cal_idx = np.array([], dtype=int)
        tr_idx = np.arange(len(y))
        if c.calibration != "none" and c.calibration_fraction > 0:
            g = np.asarray(groups) if groups is not None else np.arange(len(y))
            gss = GroupShuffleSplit(n_splits=1, test_size=c.calibration_fraction,
                                    random_state=c.seed)
            tr_idx, cal_idx = next(gss.split(X, y, g))
            if len(np.unique(y[cal_idx])) < 2 or len(np.unique(y[tr_idx])) < 2:
                warnings.warn("calibration split lacks one class; skipping calibration")
                tr_idx, cal_idx = np.arange(len(y)), np.array([], dtype=int)
        self.estimator_ = self._make()
        w = self._weights(y[tr_idx], c.balance_classes)
        self.estimator_.fit(X.iloc[tr_idx], y[tr_idx], sample_weight=w)
        self.calibrator_ = None
        if len(cal_idx):
            raw = self.predict_raw(X.iloc[cal_idx])
            if c.calibration == "isotonic":
                self.calibrator_ = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1)
                self.calibrator_.fit(raw, y[cal_idx])
            elif c.calibration == "platt":
                lr = LogisticRegression(C=1e6)
                lr.fit(_logit(raw)[:, None], y[cal_idx])
                self.calibrator_ = lr
        self.fit_info_ = {"n_train": int(len(tr_idx)), "n_calibration": int(len(cal_idx)),
                          "pos_rate_train": float(y[tr_idx].mean()),
                          "pos_rate_calibration": float(y[cal_idx].mean()) if len(cal_idx) else None,
                          "backend": self.backend_}
        return self

    def predict_raw(self, X: pd.DataFrame) -> np.ndarray:
        return self.estimator_.predict_proba(self._align(X))[:, 1]

    def predict_proba(self, X: pd.DataFrame) -> np.ndarray:
        raw = self.predict_raw(X)
        if self.calibrator_ is None:
            return raw
        if isinstance(self.calibrator_, IsotonicRegression):
            return self.calibrator_.predict(raw)
        return self.calibrator_.predict_proba(_logit(raw)[:, None])[:, 1]

    def feature_importance(self) -> pd.Series:
        est = self.estimator_
        if hasattr(est, "feature_importances_"):
            imp = est.feature_importances_
        else:
            return pd.Series(dtype=float)
        return pd.Series(imp, index=self.feature_names_).sort_values(ascending=False)

    def explain(self, X: pd.DataFrame, max_rows: int = 5000) -> pd.DataFrame:
        """TreeSHAP values (log-odds of the *uncalibrated* model) for up to
        max_rows pairs: shows which features (position, motif, embedding) drive
        each prior (Component 6, edge-prior interpretation). Needs `shap`."""
        import shap
        Xa = self._align(X)
        if len(Xa) > max_rows:
            Xa = Xa.sample(max_rows, random_state=self.cfg.seed)
        vals = shap.TreeExplainer(self.estimator_).shap_values(Xa)
        if isinstance(vals, list):
            vals = vals[1]
        if vals.ndim == 3:
            vals = vals[:, :, 1]
        return pd.DataFrame(vals, index=Xa.index, columns=self.feature_names_)

    def save(self, path) -> None:
        with atomic_path(path) as tmp:
            joblib.dump(self, tmp)

    @staticmethod
    def load(path) -> "EdgePriorModel":
        return joblib.load(path)


def _logit(p: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    p = np.clip(p, eps, 1 - eps)
    return np.log(p / (1 - p))


def save_bundle(outdir, prior: EdgePriorModel, direction: EdgePriorModel | None,
                meta: dict) -> None:
    """Write the bundle as a directory that appears only once all files are written, so
    a prediction step can never load a new prior with a stale summary or vice versa."""
    with atomic_dir(outdir) as tmp:
        prior.save(tmp / "edge_prior.joblib")
        if direction is not None:
            direction.save(tmp / "direction.joblib")
        write_text(tmp / "training_summary.json", json.dumps(meta, indent=2, default=str))


def load_bundle(outdir):
    outdir = Path(outdir)
    prior = EdgePriorModel.load(outdir / "edge_prior.joblib")
    d = outdir / "direction.joblib"
    direction = EdgePriorModel.load(d) if d.exists() else None
    meta = json.loads((outdir / "training_summary.json").read_text())
    return prior, direction, meta
