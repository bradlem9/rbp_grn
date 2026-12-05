#!/usr/bin/env python
"""Thin wrapper: python scripts/plot_regulons.py --regulon-dir results/regulons --out figures/regulons ...
(identical to `python -m edgeprior plot-regulons`; run with --help for all options)."""
import sys

from edgeprior.cli import main

main(["plot-regulons"] + sys.argv[1:])
