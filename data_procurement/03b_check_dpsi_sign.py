#!/usr/bin/env python
"""Verify the SUPPA2 dPSI sign convention empirically (no prior knowledge needed):
recompute mean(PSI_KD) - mean(PSI_ctrl) from the per-condition .psi files and
correlate it with the .dpsi column. edgeprior expects dPSI = KD - control, i.e.
a strongly positive correlation with kd_is_cond2=1. If it is negative, set
kd_is_cond2=0 in experiments.tsv for every row. Exits non-zero unless every checked
experiment is OK, so it can gate the next step.

Usage: python 03b_check_dpsi_sign.py [--suppa-dir data/suppa] [--n 5]
       (--n 0 checks every experiment, as the pipeline does)
"""
import argparse
from pathlib import Path

import pandas as pd

from edgeprior.runlog import DataCheckError, run_log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suppa-dir", default="data/suppa")
    ap.add_argument("--experiments", default="data/labels_input/experiments.tsv")
    ap.add_argument("--n", type=int, default=5, help="experiments to check; 0 = all")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    with run_log("03b_check_dpsi_sign", a, log_dir=a.log_dir, inputs=[a.experiments]):
        check(a)


def check(a):
    d = Path(a.suppa_dir)
    bad = []
    ex = pd.read_csv(a.experiments, sep="\t")
    if a.n > 0:
        ex = ex.head(a.n)
    if ex.empty:
        raise DataCheckError(f"no experiments in {a.experiments}")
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
        if not verdict.startswith("OK"):
            bad.append(r.experiment_id)
    print(f"dPSI sign checked for {len(ex)} experiments: {len(ex) - len(bad)} OK")
    if bad:
        raise DataCheckError(f"dPSI sign not confirmed for {len(bad)} of {len(ex)} "
                             f"experiments: {bad}")


if __name__ == "__main__":
    main()
