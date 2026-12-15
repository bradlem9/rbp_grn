"""06_eclip_features: boundary-exact overlap between 1-based regions and BED peaks."""
import gzip
import subprocess
import sys
from pathlib import Path

import pandas as pd

DP = Path(__file__).resolve().parent.parent / "data_procurement"


def _setup(tmp_path, peak_strand="+"):
    enc = tmp_path / "encode"
    (enc / "eclip_raw").mkdir(parents=True)
    pd.DataFrame({"accession": ["ENCFFP"], "rbp": ["RBPX"], "href": ["/p"], "md5sum": [None]}
                 ).to_csv(enc / "eclip_files.tsv", sep="\t", index=False)
    # BED: 0-based half-open. Region below is 1-based closed [101, 200] = half-open [100, 200)
    bed = [("chr1", 50, 100, peak_strand, 5, 5),    # ends exactly at region start: no overlap
           ("chr1", 199, 250, peak_strand, 5, 5),   # covers base 200 (1-based): overlap
           ("chr1", 200, 300, peak_strand, 5, 5),   # starts after base 200: no overlap
           ("chr1", 120, 130, "-", 5, 5),           # opposite strand: no overlap
           ("chr1", 120, 130, peak_strand, 1, 5)]   # fails log2FC >= 3: filtered out
    with gzip.open(enc / "eclip_raw" / "ENCFFP.bed.gz", "wt") as fh:
        for c, s, e, st, fc, p in bed:
            fh.write(f"{c}\t{s}\t{e}\tpk\t0\t{st}\t{fc}\t{p}\n")
    pd.DataFrame({"event_id": ["E1", "E2"], "channel": ["alt", "alt"], "chrom": ["chr1", "chr1"],
                  "start": [101, 1000], "end": [200, 1100], "strand": ["+", "+"]}
                 ).to_csv(tmp_path / "coords.tsv", sep="\t", index=False)
    return enc


def _run(tmp_path, enc):
    return subprocess.run([sys.executable, DP / "06_eclip_features.py", "--encode-dir", enc,
                           "--coords", tmp_path / "coords.tsv", "--out",
                           tmp_path / "eclip.tsv.gz", "--log-dir", tmp_path / "logs"],
                          capture_output=True, text=True)


def test_overlap_counts_at_interval_boundaries(tmp_path):
    r = _run(tmp_path, _setup(tmp_path))
    assert r.returncode == 0, r.stdout + r.stderr
    df = pd.read_csv(tmp_path / "eclip.tsv.gz", sep="\t").set_index("event_id")
    assert df.loc["E1", "peaks_alt"] == 1 and df.loc["E2", "peaks_alt"] == 0
    assert "5 in, 4 kept, 1 removed" in r.stdout


def test_unstranded_peaks_fail(tmp_path):
    r = _run(tmp_path, _setup(tmp_path, peak_strand="."))
    assert r.returncode != 0 and "must be stranded" in r.stdout + r.stderr
    assert not (tmp_path / "eclip.tsv.gz").exists()


def test_raw_dir_is_used_instead_of_the_encode_dir(tmp_path):
    """The pipeline downloads into the task directory, never beside the staged inputs."""
    enc = _setup(tmp_path)
    raw = tmp_path / "elsewhere"
    (enc / "eclip_raw").rename(raw)
    r = subprocess.run([sys.executable, DP / "06_eclip_features.py", "--encode-dir", enc,
                        "--raw-dir", raw, "--coords", tmp_path / "coords.tsv",
                        "--out", tmp_path / "eclip.tsv.gz", "--log-dir", tmp_path / "logs"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert not (enc / "eclip_raw").exists()
    df = pd.read_csv(tmp_path / "eclip.tsv.gz", sep="\t").set_index("event_id")
    assert df.loc["E1", "peaks_alt"] == 1
