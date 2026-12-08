"""Figures for edgeprior evaluation outputs and regulon-activity results.

    python -m edgeprior plot-eval     --eval-dir results/eval ... --out figures/eval
    python -m edgeprior plot-regulons --regulon-dir results/regulons ... --out figures/regulons

Each command writes PNG (and optionally PDF/SVG) files, any statistics tables the
figures are based on, and an index.html gallery with a caption per figure.
"""
from .eval_plots import make_eval_figures
from .regulon_plots import make_regulon_figures
