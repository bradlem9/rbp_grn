#!/usr/bin/env python
"""Thin wrapper: python scripts/plot_evaluation.py --eval-dir results/eval --out figures/eval ...
(identical to `python -m edgeprior plot-eval`; run with --help for all options)."""
import sys

from edgeprior.cli import main

main(["plot-eval"] + sys.argv[1:])
