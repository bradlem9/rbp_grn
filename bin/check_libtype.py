#!/usr/bin/env python3
"""Summarise Salmon's detected library type and mapping rate per sample, and fail on
inconsistencies.

    check_libtype.py --samplesheet S.csv --out libtype_summary.tsv
        --min-percent-mapped 1 <sample>=<salmon_dir> ...

Salmon runs with --libType A, so strandedness is detected, not assumed (project rule:
detect or assert). For each sample this reads <salmon_dir>/lib_format_counts.json
(expected_format, compatible_fragment_ratio, strand_mapping_bias) and
<salmon_dir>/aux_info/meta_info.json (percent_mapped, num_processed). Field names checked
against Salmon 2.11.0 output in the cloud session on 2026-12-08.

Fails (exit 1) when:
  - a samplesheet sample has no Salmon result, or a result has no samplesheet row;
  - samples disagree on the detected library type (one library protocol is expected
    within a study; a mix usually means a metadata or sample error);
  - the samplesheet gives a strandedness other than "auto" and Salmon detected another;
  - a sample's mapping rate is below --min-percent-mapped (near-zero mapping means the
    wrong reference, species or files).
The summary table is written in every case, before failing, so the reason can be read.
Standard library only.
"""
import argparse
import csv
import json
import os
import sys

# samplesheet vocabulary (as in nf-core/rnaseq) -> Salmon paired-end library types
STRANDEDNESS = {"unstranded": "IU", "forward": "ISF", "reverse": "ISR"}
COLUMNS = ["sample", "group", "expected_format", "compatible_fragment_ratio",
           "strand_mapping_bias", "percent_mapped", "num_processed", "samplesheet_strandedness"]


def log(msg):
    sys.stderr.write("[check_libtype] %s\n" % msg)
    sys.stderr.flush()


def read_sample(sample, path):
    with open(os.path.join(path, "lib_format_counts.json")) as fh:
        lfc = json.load(fh)
    with open(os.path.join(path, "aux_info", "meta_info.json")) as fh:
        meta = json.load(fh)
    return {"sample": sample, "expected_format": lfc["expected_format"],
            "compatible_fragment_ratio": lfc["compatible_fragment_ratio"],
            "strand_mapping_bias": lfc["strand_mapping_bias"],
            "percent_mapped": meta["percent_mapped"], "num_processed": meta["num_processed"]}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-percent-mapped", type=float, required=True)
    ap.add_argument("results", nargs="+", help="<sample>=<salmon output directory>")
    a = ap.parse_args(argv)

    with open(a.samplesheet, newline="") as fh:
        sheet = {r["sample"]: r for r in csv.DictReader(fh)}
    dirs = {}
    for item in a.results:
        sample, sep, path = item.partition("=")
        if not sep or not sample or sample in dirs:
            log("bad or duplicate result argument: %r" % item)
            return 2
        dirs[sample] = path

    problems = []
    missing = sorted(set(sheet) - set(dirs))
    extra = sorted(set(dirs) - set(sheet))
    if missing:
        problems.append("no Salmon result for samplesheet samples %s" % missing)
    if extra:
        problems.append("Salmon results for samples not in the samplesheet %s" % extra)

    rows = []
    for sample in sorted(set(dirs) & set(sheet)):
        r = read_sample(sample, dirs[sample])
        r["group"] = sheet[sample].get("group", "")
        r["samplesheet_strandedness"] = sheet[sample].get("strandedness", "auto") or "auto"
        rows.append(r)
        want = r["samplesheet_strandedness"]
        if want != "auto":
            if want not in STRANDEDNESS:
                problems.append("%s: unknown strandedness %r (use auto, %s)"
                                % (sample, want, ", ".join(STRANDEDNESS)))
            elif STRANDEDNESS[want] != r["expected_format"]:
                problems.append("%s: samplesheet says %s (%s) but Salmon detected %s"
                                % (sample, want, STRANDEDNESS[want], r["expected_format"]))
        if r["percent_mapped"] < a.min_percent_mapped:
            problems.append("%s: %.2f%% of fragments mapped, below %.2f%%"
                            % (sample, r["percent_mapped"], a.min_percent_mapped))
        log("%s: %s, %.2f%% mapped, compatible fragment ratio %.3f"
            % (sample, r["expected_format"], r["percent_mapped"],
               r["compatible_fragment_ratio"]))

    formats = sorted({r["expected_format"] for r in rows})
    if len(formats) > 1:
        by = {f: [r["sample"] for r in rows if r["expected_format"] == f] for f in formats}
        problems.append("samples disagree on the library type: %s" % by)

    tmp = a.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, a.out)
    log("%d samples in the samplesheet, %d Salmon results, %d summarised; library type(s) %s"
        % (len(sheet), len(dirs), len(rows), formats))

    if not rows:
        problems.append("no samples to summarise")
    for p in problems:
        log("FAILED: " + p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
