#!/usr/bin/env python
"""Verify the SUPPA2 dPSI sign convention empirically (no prior knowledge needed):
recompute mean(PSI_KD) - mean(PSI_ctrl) from the per-condition .psi files and
correlate it with the .dpsi column. edgeprior expects dPSI = KD - control, i.e.
a strongly positive correlation with kd_is_cond2=1. If it is negative, set
kd_is_cond2=0 in experiments.tsv for every row.

Usage: python 03b_check_dpsi_sign.py [--suppa-dir data/suppa] [--n 5]
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suppa-dir", default="data/suppa")
    ap.add_argument("--experiments", default="data/labels_input/experiments.tsv")
    ap.add_argument("--n", type=int, default=5)
    a = ap.parse_args()
    d = Path(a.suppa_dir)
    ex = pd.read_csv(a.experiments, sep="\t").head(a.n)
    for r in ex.itertuples():
        dp = pd.read_csv(r.path, sep="\t")
        dcol = [c for c in dp.columns if c.endswith("_dPSI")][0]
        kd = pd.read_csv(d / "psi" / f"{r.experiment_id}.psi", sep="\t").mean(axis=1)
        key = "CTRL_" + "_".join(sorted(r.controls.split(",")))
        ct = pd.read_csv(d / "psi" / f"{key}.psi", sep="\t").mean(axis=1)
        manual = (kd - ct).reindex(dp.index)
        ok = manual.notna() & dp[dcol].notna()
        rho = manual[ok].corr(dp.loc[ok, dcol])
        verdict = "OK (dPSI = KD - control)" if rho > 0.5 else \
                  "FLIPPED -> set kd_is_cond2=0" if rho < -0.5 else "UNCLEAR, inspect"
        print(f"{r.experiment_id} {r.rbp:>10}: corr(manual, SUPPA)={rho:+.3f}  {verdict}")


if __name__ == "__main__":
    main()
