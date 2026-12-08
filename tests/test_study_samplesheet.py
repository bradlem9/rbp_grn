"""data_procurement/09_study_samplesheet.py: selection, strata, URLs and refusals."""
import importlib.util
from pathlib import Path

import pandas as pd
import pytest

from edgeprior.runlog import DataCheckError

REPO = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location(
    "ss09", REPO / "data_procurement" / "09_study_samplesheet.py")
ss = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ss)

CASES = ["DCM", "HCM"]


def _runs(n_case=8, n_ctrl=8, extra=()):
    rows = []
    i = 0
    for etio, n in (("DCM", n_case // 2), ("HCM", n_case - n_case // 2), ("NF", n_ctrl)):
        for k in range(n):
            i += 1
            run = f"SRR{100 + i}"
            rows.append({
                "run_accession": run, "sample_alias": f"GSM{100 + i}",
                "library_layout": "PAIRED",
                # mates deliberately listed 2 then 1 for one run
                "fastq_ftp": (f"ftp.sra.ebi.ac.uk/x/{run}_2.fastq.gz;ftp.sra.ebi.ac.uk/x/{run}_1.fastq.gz"
                              if i == 1 else
                              f"ftp.sra.ebi.ac.uk/x/{run}_1.fastq.gz;ftp.sra.ebi.ac.uk/x/{run}_2.fastq.gz"),
                "fastq_bytes": "200;100" if i == 1 else "100;200",
                "fastq_md5": ("b" * 32 + ";" + "a" * 32) if i == 1 else ("a" * 32 + ";" + "b" * 32),
                "etiology": etio, "sex": "male" if k % 2 else "female",
                "age": "50", "race": "x"})
    rows += list(extra)
    return pd.DataFrame(rows)


def test_balanced_by_group_and_sex_and_reproducible():
    a = ss.build(_runs(), CASES, "NF", 4, "sex", seed=1)
    b = ss.build(_runs(), CASES, "NF", 4, "sex", seed=1)
    assert a.equals(b)
    assert a.groupby("group").size().to_dict() == {"case": 4, "control": 4}
    assert (a.groupby(["group", "sex"]).size() == 2).all()
    assert set(a.loc[a.group == "case", "etiology"]) <= {"DCM", "HCM"}
    assert a["sample"].is_unique


def test_mates_urls_and_checksums():
    s = ss.build(_runs(), CASES, "NF", 0, "sex", seed=1)
    r = s.set_index("run").loc["SRR101"]
    assert r.fastq_1 == "https://ftp.sra.ebi.ac.uk/x/SRR101_1.fastq.gz"
    assert r.fastq_2.endswith("_2.fastq.gz")
    assert (r.bytes_1, r.md5_1) == (100, "a" * 32)
    assert (r.bytes_2, r.md5_2) == (200, "b" * 32)
    assert len(s) == 16 and set(s.strandedness) == {"auto"}


def test_rows_without_etiology_are_dropped():
    extra = [dict(_runs().iloc[0], run_accession="SRR999", sample_alias="GSM999",
                  etiology=None)]
    s = ss.build(_runs(extra=extra), CASES, "NF", 0, "sex", seed=1)
    assert "GSM999" not in set(s["sample"])


@pytest.mark.parametrize("kwargs, msg", [
    (dict(n=9), "only 8 available"),
    (dict(control="Donor"), "etiologies not in the run table"),
])
def test_refusals(kwargs, msg):
    args = dict(cases=CASES, control="NF", n=2, strat="sex", seed=1) | kwargs
    with pytest.raises(DataCheckError, match=msg):
        ss.build(_runs(), args["cases"], args["control"], args["n"], args["strat"],
                 args["seed"])


def test_single_end_or_bad_md5_refused():
    df = _runs()
    df.loc[0, "fastq_md5"] = "abc;" + "b" * 32
    with pytest.raises(DataCheckError, match="bad MD5"):
        ss.build(df, CASES, "NF", 0, "sex", seed=1)
    df = _runs()
    df.loc[0, "fastq_ftp"] = "ftp.sra.ebi.ac.uk/x/SRR101.fastq.gz"
    with pytest.raises(DataCheckError, match="paired run"):
        ss.build(df, CASES, "NF", 0, "sex", seed=1)


def test_committed_pilot_metadata_selects_12():
    runs = pd.read_csv(REPO / "assets" / "GSE141910_runs.tsv", sep="\t", dtype=str,
                       keep_default_na=False, na_values=[""])
    s = ss.build(runs, ss.DEFAULT_CASES, ss.DEFAULT_CONTROL, 6, "sex", 20261208)
    assert s.groupby("group").size().to_dict() == {"case": 6, "control": 6}
    assert (s.groupby(["group", "sex"]).size() == 3).all()
