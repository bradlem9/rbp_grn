"""07b_vannostrand_regulators on a workbook with the paper's two-row header layout."""
import subprocess
import sys
from pathlib import Path

import openpyxl
import pandas as pd

DP = Path(__file__).resolve().parent.parent / "data_procurement"
ROWS = [("A1CF", "ENSG00000148584", [0, 0, 0, 1]), ("AARS", "ENSG00000090861", [1, 0, 0, 0]),
        ("RBFOX2", "ENSG00000100320", [0, 1, 0, 0]), ("SF3B1", "ENSG00000115524", [1, 0, 1, 0]),
        ("PTBP1", "ENSG00000011304", [0, 1, 0, 0]), ("HNRNPK", "ENSG00000165119", [0, 1, 0, 0]),
        ("U2AF2", "ENSG00000063244", [1, 1, 1, 0])]


def _setup(tmp_path, gtf_version_suffix=".5"):
    wb = openpyxl.Workbook()
    ws = wb.active
    funcs = ["Essential Genes", "Splicing regulation", "Spliceosome", "RNA modification"]
    ws.append(["RBP name", "GeneID", "Functions", None, None, None, "Experiments", None])
    ws.append([None, None] + funcs + ["eCLIP K562", "RNAseq K562"])
    for n, g, f in ROWS:
        ws.append([n, g] + f + [1, 1])
    wb.save(tmp_path / "sd1.xlsx")
    gtf = [f'chr1\tH\tgene\t1\t2\t.\t+\t.\tgene_id "{g}{gtf_version_suffix}"; '
           f'gene_name "{"AARS1" if n == "AARS" else n}";' for n, g, _ in ROWS]
    (tmp_path / "g.gtf").write_text("\n".join(gtf) + "\n")
    (tmp_path / "m.meme").write_text("MOTIF M1 RBFOX2\nMOTIF M2 PTBP1\nMOTIF M3 SF3B1\n"
                                     "MOTIF M4 U2AF2\nMOTIF M5 AARS1\n")
    (tmp_path / "go.txt").write_text("RBFOX2\nAARS1\nQKI\nSF3B1\n")
    pd.DataFrame({"rbp": ["RBFOX2", "PTBP1"]}).to_csv(tmp_path / "kd.tsv", sep="\t", index=False)


def _run(tmp_path):
    return subprocess.run(
        [sys.executable, DP / "07b_vannostrand_regulators.py", "--xlsx", "sd1.xlsx",
         "--gtf", "g.gtf", "--meme", "m.meme", "--go-list", "go.txt", "--kd", "kd.tsv",
         "--out", "out"], cwd=tmp_path, capture_output=True, text=True)


def test_regulator_rule_and_symbol_reconciliation(tmp_path):
    _setup(tmp_path)
    r = _run(tmp_path)
    assert r.returncode == 0, r.stdout + r.stderr
    final = (tmp_path / "out/splicing_rbps_final.txt").read_text().split()
    # AARS is a GO regulator listed under its old symbol; it is written as AARS1 (motif name).
    # SF3B1 is a GO regulator but core spliceosome only in the paper; HNRNPK has no motif;
    # A1CF is not a regulator anywhere.
    assert final == ["AARS1", "PTBP1", "RBFOX2", "U2AF2"]
    tab = pd.read_csv(tmp_path / "out/rbp_regulator_table.tsv", sep="\t").set_index("rbp_vn")
    assert tab.loc["SF3B1", "decision"] == "core spliceosome only"
    assert tab.loc["HNRNPK", "decision"].startswith("no motif")
    assert tab.loc["A1CF", "decision"] == "not annotated as splicing regulator"
    assert len(list((tmp_path / "logs").glob("07b_vannostrand_regulators_*.log"))) == 1


def test_gene_id_mismatch_fails(tmp_path):
    _setup(tmp_path)
    gtf = (tmp_path / "g.gtf").read_text().replace('gene_id "ENSG', 'gene_id "XENSG')
    (tmp_path / "g.gtf").write_text(gtf)
    r = _run(tmp_path)
    assert r.returncode != 0 and "gene IDs found in the GTF" in r.stdout + r.stderr
