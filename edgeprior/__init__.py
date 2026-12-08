"""edgeprior: a standalone RBP -> splicing-event edge-prior model.

Implements Component 3 of the RBP-aware isoform GRN thesis plan: a supervised
model, trained on ENCODE RBP knockdown outcomes, that returns a calibrated
P(RBP functionally regulates splicing event). Event-level priors are mapped to
isoforms (Component 2 event/isoform table) to define signed RBP regulons, which
can then be scored for per-sample / per-metacell activity (Component 7, idea 8).
"""
from .config import Config, LabelConfig, FeatureConfig, ModelConfig
from .motifs import Motif, MotifBank, load_meme, load_cisbp_dir
from .labels import build_labels, load_rmats_se, load_suppa_dpsi, load_generic
from .features import FeatureStore, featurize, build_pair_matrix
from .model import EdgePriorModel
from .evaluate import cross_validate, classification_metrics, calibration_table
from .regulon import (event_priors_to_isoforms, build_regulons,
                      annotate_with_coexpression, regulon_activity,
                      activity_vs_expression)

__version__ = "0.1.0"
