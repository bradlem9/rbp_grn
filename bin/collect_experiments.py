#!/usr/bin/env python3
"""Join the Route A experiments table with the diffSplice results.

    collect_experiments.py --partial experiments_partial.tsv --dpsi-dir dpsi --out experiments.tsv

Every experiment in the partial table (from 03_route_a_suppa.py --prepare-only) must have
its result at <dpsi-dir>/<ENCSR>.dpsi with at least one event row; every result must
belong to an experiment. Anything else fails (a missing or empty diffSplice result would
otherwise drop that knockdown silently). The output is the partial table unchanged, with
path = dpsi/<ENCSR>.dpsi relative to the experiments file, as `edgeprior labels` expects.
Standard library only.
"""
import argparse
import csv
import os
import sys


def log(msg):
    sys.stderr.write("[collect_experiments] %s\n" % msg)
    sys.stderr.flush()


def n_rows(path):
    with open(path) as fh:
        return max(sum(1 for line in fh if line.strip()) - 1, 0)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--partial", required=True)
    ap.add_argument("--dpsi-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    with open(a.partial, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = reader.fieldnames
        rows = list(reader)
    if not rows:
        log("FAILED: no experiments in %s" % a.partial)
        return 1
    have = {f[: -len(".dpsi")] for f in os.listdir(a.dpsi_dir) if f.endswith(".dpsi")}
    want = [r["experiment_id"] for r in rows]
    problems = []
    missing = sorted(set(want) - have)
    extra = sorted(have - set(want))
    if missing:
        problems.append("no diffSplice result for %s" % missing)
    if extra:
        problems.append("diffSplice results without an experiment: %s" % extra)
    for r in rows:
        e = r["experiment_id"]
        if e in missing:
            continue
        n = n_rows(os.path.join(a.dpsi_dir, e + ".dpsi"))
        if n == 0:
            problems.append("%s: diffSplice result has no events" % e)
        r["path"] = "dpsi/%s.dpsi" % e
    for p in problems:
        log("FAILED: " + p)
    if problems:
        return 1
    tmp = a.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, a.out)
    log("%d experiments in, %d with a diffSplice result, %d written"
        % (len(rows), len(have & set(want)), len(rows)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
