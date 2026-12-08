#!/usr/bin/env python
"""Route B (optional, heavier): ENCODE GRCh38 BAMs -> rMATS skipped-exon dPSI.
Gives junction read counts, so "testable" is defined by coverage rather than by
TPM. BAMs are several GB each: they are streamed per control group and deleted
after use unless --keep-bams. Budget roughly 30-60 min CPU per knockdown.

Only SE events are converted to SUPPA2-style ids (see edgeprior.labels), so the
SUPPA2 event table from the SAME GTF must be used in 04_build_event_tables.py.

NOT APPROVED: route B downloads ENCODE BAMs (several TB in total; docs/decisions.md D26).
The script refuses to run without --allow-bam-download, to be passed only after the
download is approved. Strandedness is not assumed: --lib-type is required (check it with
RSeQC infer_experiment.py on one BAM first).

Usage:
  python 03c_route_b_rmats.py --gtf <GENCODE GTF> --lib-type <fr-firstrand|...> \
     --threads 8 --scratch <scratch dir> --allow-bam-download [--limit 3]
"""
import argparse
import shutil
import subprocess
from pathlib import Path

import os

import numpy as np
import pandas as pd

from edgeprior.runlog import DataCheckError, run_log, write_tsv

from encode_api import download

RMATS = shutil.which("rmats.py") or "rmats.py"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--encode-dir", default="data/encode")
    ap.add_argument("--out", default="data/rmats")
    ap.add_argument("--scratch", default="data/bams")
    ap.add_argument("--labels-dir", default="data/labels_input")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--lib-type", required=True,
                    help="rMATS --libType; verify with RSeQC infer_experiment.py, do not assume")
    ap.add_argument("--keep-bams", action="store_true")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--allow-bam-download", action="store_true",
                    help="required: confirms the BAM download (several TB) was approved")
    ap.add_argument("--log-dir", default="logs")
    a = ap.parse_args()
    if not a.allow_bam_download:
        raise SystemExit("route B downloads ENCODE BAMs (several TB) and is not approved "
                         "(docs/decisions.md D26); pass --allow-bam-download once it is")
    with run_log("03c_route_b_rmats", a, log_dir=a.log_dir, inputs=[a.gtf]):
        build(a)


def build(a):
    enc, out, scr = Path(a.encode_dir), Path(a.out), Path(a.scratch)
    out.mkdir(parents=True, exist_ok=True)
    kd = pd.read_csv(enc / "kd_experiments.tsv", sep="\t").fillna({"controls": ""})
    kd = kd[kd["controls"] != ""].sort_values("controls")   # group by shared controls
    if a.limit:
        kd = kd.head(a.limit)
    files = pd.read_csv(enc / "kd_files.tsv", sep="\t")
    bams = files[(files["output_type"] == "alignments") & (files["assembly"] == "GRCh38")
                 & (files["file_format"] == "bam")]
    by_exp = {e: g.drop_duplicates("bio_reps") for e, g in bams.groupby("experiment")}
    prev = pd.read_csv(Path(a.labels_dir) / "experiments.tsv", sep="\t") \
        if (Path(a.labels_dir) / "experiments.tsv").exists() else None
    rows = []

    def fetch(acc):
        paths = []
        for r in by_exp[acc].itertuples():
            paths.append(download(r.href, scr / f"{r.accession}.bam", r.md5sum))
        return paths

    for ctrl_set, grp in kd.groupby("controls", sort=False):
        ctrl = [c for c in ctrl_set.split(",") if c in by_exp]
        if not ctrl:
            continue
        cpaths = [p for c in ctrl for p in fetch(c)]
        for r in grp.itertuples():
            od = out / r.accession
            res = od / "SE.MATS.JCEC.txt"
            if r.accession not in by_exp:
                continue
            if not res.exists():
                kpaths = fetch(r.accession)
                meta = by_exp[r.accession].iloc[0]
                rl = int(meta.get("read_length") or meta.get("mapped_read_length") or 100)
                paired = str(meta.get("run_type", "paired-ended")).startswith("paired")
                # run in a temporary directory, renamed to od only when rMATS succeeds
                tmp_od = od.parent / f".{od.name}.tmp{os.getpid()}"
                shutil.rmtree(tmp_od, ignore_errors=True)
                tmp_od.mkdir(parents=True)
                (tmp_od / "b1.txt").write_text(",".join(map(str, kpaths)))
                (tmp_od / "b2.txt").write_text(",".join(map(str, cpaths)))
                # UNVERIFIED: rMATS flags written from memory; check against the pinned
                # rMATS --help when route B moves into the pipeline.
                cmd = [RMATS, "--b1", str(tmp_od / "b1.txt"), "--b2", str(tmp_od / "b2.txt"),
                       "--gtf", a.gtf, "--od", str(tmp_od), "--tmp", str(tmp_od / "tmp"),
                       "-t", "paired" if paired else "single", "--readLength", str(rl),
                       "--variable-read-length", "--libType", a.lib_type,
                       "--nthread", str(a.threads)]
                print(f"rMATS {r.accession} ({r.rbp} {r.cell_line})")
                try:
                    subprocess.run(cmd, check=True)
                    if not (tmp_od / "SE.MATS.JCEC.txt").exists():
                        raise DataCheckError(f"rMATS produced no SE.MATS.JCEC.txt for "
                                             f"{r.accession}")
                    shutil.rmtree(tmp_od / "tmp")
                    os.replace(tmp_od, od)
                except BaseException:
                    shutil.rmtree(tmp_od, ignore_errors=True)
                    raise
                if not a.keep_bams:
                    for p in kpaths:
                        Path(p).unlink(missing_ok=True)
            eff = np.nan
            if prev is not None and r.accession in set(prev["experiment_id"]):
                eff = prev.set_index("experiment_id").loc[r.accession, "kd_efficiency"]
            rows.append({"experiment_id": f"{r.accession}_rmats", "rbp": r.rbp,
                         "cell_line": r.cell_line, "method": r.method, "kd_efficiency": eff,
                         "format": "rmats_se", "kd_is_sample1": 1, "path": str(res.resolve())})
        if not a.keep_bams:
            for p in cpaths:
                Path(p).unlink(missing_ok=True)
    write_tsv(pd.DataFrame(rows), Path(a.labels_dir) / "experiments_rmats.tsv")
    print(f"wrote {len(rows)} rows -> {a.labels_dir}/experiments_rmats.tsv "
          "(use instead of, not together with, the SUPPA rows for the same knockdowns)")


if __name__ == "__main__":
    main()
