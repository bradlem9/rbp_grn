"""End-to-end route A on synthetic data with the real SUPPA2 (03 -> labels).

Runs the scripts as the user would, in a temporary directory. Requires suppa.py on PATH
(provided by the pixi environment).
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from route_a_fixture import PLANTED, make_route_a

REPO = Path(__file__).resolve().parent.parent
DP = REPO / "data_procurement"
pytestmark = pytest.mark.skipif(shutil.which("suppa.py") is None,
                                reason="SUPPA2 not on PATH (run through `pixi run`)")


def _run(args, cwd):
    r = subprocess.run([sys.executable] + [str(a) for a in args], cwd=cwd,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    return r.stdout


@pytest.fixture(scope="module")
def route_a(tmp_path_factory):
    root = tmp_path_factory.mktemp("route_a")
    fx = make_route_a(root)
    _run([DP / "03_route_a_suppa.py", "--gtf", fx["gtf"], "--annotation", "V29",
          "--threads", "1"], root)
    return root, fx


def test_route_a_outputs_and_no_temporaries(route_a):
    root, _ = route_a
    ex = pd.read_csv(root / "data/labels_input/experiments.tsv", sep="\t")
    assert ex["experiment_id"].tolist() == ["ENCSRKD1"]
    assert 0.75 < ex["kd_efficiency"].iloc[0] < 0.9          # planted 80% depletion
    assert (root / "data/suppa/dpsi/ENCSRKD1/ENCSRKD1.dpsi").exists()
    assert not [p for p in (root / "data").rglob(".*")]       # no temporary files left
    assert len(list((root / "logs").glob("03_route_a_suppa_*.log"))) == 1


def test_route_a_resume_reuses_complete_outputs(route_a):
    root, fx = route_a
    out = _run([DP / "03_route_a_suppa.py", "--gtf", fx["gtf"], "--annotation", "V29"], root)
    assert "1 already complete, running 0" in out


def test_dpsi_sign_and_labels_recover_planted_events(route_a):
    root, _ = route_a
    out = _run([DP / "03b_check_dpsi_sign.py", "--n", "1"], root)
    assert "OK (dPSI = KD - control)" in out
    _run(["-m", "edgeprior", "labels", "--experiments",
          "data/labels_input/experiments.tsv", "--out", "labels.tsv"], root)
    lab = pd.read_csv(root / "labels.tsv", sep="\t")
    genes = lab.loc[lab["label"] == 1, "event_id"].str.extract(r"ENSG(\d+)")[0].astype(int)
    assert set(genes) == set(PLANTED)


def test_route_a_fails_on_transcript_id_mismatch(tmp_path):
    fx = make_route_a(tmp_path)
    gtf = fx["gtf"].read_text().replace('transcript_id "ENST', 'transcript_id "XENST')
    fx["gtf"].write_text(gtf)                    # IDs no longer match the quantifications
    r = subprocess.run([sys.executable, DP / "03_route_a_suppa.py", "--gtf", fx["gtf"],
                        "--annotation", "V29", "--threads", "1"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode != 0
    assert "event transcripts found in ENCODE quantifications" in r.stdout + r.stderr


def _revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def test_event_tables_extract_minus_strand_regions(route_a):
    root, fx = route_a
    _run([DP / "04_build_event_tables.py", "--ioe", "data/suppa/events.ioe",
          "--genome", fx["genome"], "--from-dpsi", "data/suppa/dpsi", "--flank", "250"], root)
    out = root / "data/edgeprior_inputs"
    ev = pd.read_csv(out / "events.tsv", sep="\t")
    assert len(ev) == 400 and set(ev["event_type"]) == {"SE"}
    genome = "".join(fx["genome"].read_text().split(">chrM")[0].splitlines()[1:])
    # gene 0 is on the minus strand: exons 1000-1100, 1400-1500 (skipped), 1800-1900,
    # GTF 1-based closed; python slices below are 0-based half-open
    eid = ev.loc[ev["gene_id"] == "ENSG00000.1", "event_id"].item()
    assert eid.endswith(":-")
    reg = pd.read_csv(out / "regions.tsv", sep="\t").query("event_id == @eid") \
        .set_index("channel")["sequence"]
    assert reg["alt"] == _revcomp(genome[1399:1500])          # skipped exon 1400-1500
    assert reg["up_flank"] == _revcomp(genome[1500:1750])     # intron after it, 250 nt
    assert reg["down_flank"] == _revcomp(genome[1149:1399])   # intron before it, 250 nt
    iso = pd.read_csv(out / "isoform_events.tsv", sep="\t").query("event_id == @eid")
    assert dict(zip(iso["isoform_id"], iso["sign"])) == {"ENST000001.1": 1, "ENST000002.1": -1}


def test_event_tables_fail_on_contig_name_mismatch(route_a, tmp_path):
    root, fx = route_a
    renamed = tmp_path / "genome_ensembl_names.fa"
    renamed.write_text(fx["genome"].read_text().replace(">chr1", ">1").replace(">chrM", ">MT"))
    r = subprocess.run([sys.executable, DP / "04_build_event_tables.py", "--ioe",
                        root / "data/suppa/events.ioe", "--genome", renamed,
                        "--out", tmp_path / "out", "--log-dir", tmp_path / "logs"],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "no contig names shared" in r.stdout + r.stderr
    assert not (tmp_path / "out").exists()


def test_download_only_needs_no_gtf_and_stops_before_suppa(tmp_path):
    make_route_a(tmp_path)
    (tmp_path / "data/suppa/tq").rename(tmp_path / "quant")   # pre-downloaded, md5 unknown
    out = _run([DP / "03_route_a_suppa.py", "--download-only", "--annotation", "V29",
                "--tq-dir", "quant"], tmp_path)
    assert "download-only: 4 quantification files complete" in out
    assert not (tmp_path / "data/suppa/psi").exists()
    assert list((tmp_path / "logs").glob("03_route_a_download_*.log"))
    r = subprocess.run([sys.executable, DP / "03_route_a_suppa.py", "--annotation", "V29"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode != 0 and "--gtf is required" in r.stderr


def test_prepare_only_writes_plan_and_conditions(tmp_path):
    """Pipeline mode: events from separate generateEvents output, no SUPPA2 run."""
    fx = make_route_a(tmp_path)
    ev = tmp_path / "ev"
    ev.mkdir()
    r = subprocess.run(["suppa.py", "generateEvents", "-i", fx["gtf"], "-o", ev / "events",
                        "-f", "ioe", "-e", "SE", "SS", "MX", "RI", "FL"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    out = tmp_path / "prep"
    _run([DP / "03_route_a_suppa.py", "--prepare-only", "--ioe-files",
          *sorted(ev.glob("events_*.ioe")), "--gtf", fx["gtf"], "--annotation", "V29",
          "--tq-dir", "data/suppa/tq", "--out", out], tmp_path)
    plan = pd.read_csv(out / "plan.tsv", sep="\t")
    assert plan.to_dict("records") == [{"experiment_id": "ENCSRKD1",
                                        "kd_condition": "ENCSRKD1",
                                        "ctrl_condition": "CTRL_ENCSRCT1"}]
    assert sorted(p.name for p in (out / "tpm").iterdir()) == ["CTRL_ENCSRCT1.tpm",
                                                              "ENCSRKD1.tpm"]
    part = pd.read_csv(out / "experiments_partial.tsv", sep="\t")
    assert part["path"].tolist() == ["dpsi/ENCSRKD1.dpsi"]
    assert 0.75 < part["kd_efficiency"].iloc[0] < 0.9
    assert (out / "events.ioe").exists() and not (out / "psi").exists()


def test_prepare_only_fails_on_missing_quantification(tmp_path):
    fx = make_route_a(tmp_path)
    (tmp_path / "data/suppa/tq" / "ENCFFKD11.tsv").unlink()      # an RSEM file
    ioe = tmp_path / "e_SE_strict.ioe"
    ioe.write_text("seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts\n"
                   "chr1\tG\tG;SE:chr1:1-2:3-4:+\tT1\tT1,T2\n")
    r = subprocess.run([sys.executable, DP / "03_route_a_suppa.py", "--prepare-only",
                        "--ioe-files", ioe, "--gtf", fx["gtf"], "--annotation", "V29",
                        "--tq-dir", "data/suppa/tq", "--out", "prep"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode != 0 and "quantification files missing" in r.stdout + r.stderr


def _prepare(tmp_path, fx):
    ioe = tmp_path / "e_SE_strict.ioe"
    ioe.write_text("seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts\n"
                   "chr1\tG\tG;SE:chr1:1-2:3-4:+\tT1\tT1,T2\n")
    return subprocess.run([sys.executable, DP / "03_route_a_suppa.py", "--prepare-only",
                           "--ioe-files", ioe, "--gtf", fx["gtf"], "--annotation", "V29",
                           "--tq-dir", "data/suppa/tq", "--out", "prep"],
                          cwd=tmp_path, capture_output=True, text=True)


def test_rsem_chosen_over_kallisto(tmp_path):
    """ENCODE lists RSEM and kallisto files per replicate (cluster run 2026-12-11: picking
    by accession took kallisto and failed with KeyError 'TPM'). Only RSEM is used."""
    fx = make_route_a(tmp_path)
    for k in (tmp_path / "data/suppa/tq").glob("ENCFFA*.tsv"):
        k.unlink()                         # kallisto files absent: must not be needed
    r = _prepare(tmp_path, fx)
    out = r.stdout + r.stderr
    assert "RSEM quantification files (kallisto files are not used): 8 in, 4 kept" in out
    assert "[check] 4 quantification files have the RSEM columns" in out


def test_non_rsem_content_fails_listing_files(tmp_path):
    fx = make_route_a(tmp_path)
    tq = tmp_path / "data/suppa/tq"
    (tq / "ENCFFKD12.tsv").write_text((tq / "ENCFFAKD12.tsv").read_text())   # kallisto body
    r = _prepare(tmp_path, fx)
    assert r.returncode != 0
    assert "1 of 4 quantification files are not RSEM" in r.stdout + r.stderr
    assert "ENCFFKD12.tsv (target_id" in r.stdout + r.stderr


def test_two_rsem_files_for_one_replicate_fail(tmp_path):
    fx = make_route_a(tmp_path)
    kf = pd.read_csv(fx["encode"] / "kd_files.tsv", sep="\t")
    extra = kf[kf["accession"] == "ENCFFKD11"].assign(accession="ENCFFKD19")
    pd.concat([kf, extra]).to_csv(fx["encode"] / "kd_files.tsv", sep="\t", index=False)
    r = _prepare(tmp_path, fx)
    assert r.returncode != 0 and "share an experiment and replicate" in r.stdout + r.stderr
