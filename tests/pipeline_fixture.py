#!/usr/bin/env python
"""Write a tiny synthetic input set for the pipeline's cloud test runs.

    python tests/pipeline_fixture.py <out_dir> [--strand reverse|forward]
    python tests/pipeline_fixture.py <out_dir> --branch knockdown

Creates, under <out_dir>:
  data/reference/gencode.v99.transcripts.fa.gz   6 transcripts, GENCODE-style headers
  data/reference/GRCh38.primary_assembly.genome.fa.gz  2 contigs containing them
  data/reference/gencode.v99.annotation.gtf      transcript -> gene map
  fastq/<run>_{1,2}.fastq.gz                     4 paired samples (2 case, 2 control)
  data/rna-seq/samplesheet_test.csv              file:/// URLs, sizes and MD5s
  params.yaml                                    -params-file for `-profile test`
Reads are simulated from a dUTP-like protocol (read 1 antisense: Salmon type ISR) unless
--strand forward.

--branch knockdown instead writes the route A fixture (tests/route_a_fixture.py: one shRNA
knockdown of RBPX and its control, 400 genes, 40 with a planted splicing change) as
data/reference/gencode.v29.annotation.gtf, data/reference/GRCh38.primary_assembly.genome.fa,
a phyloP-like data/reference/hg38.phyloP100way.bw (score = position mod 10 / 10),
data/encode/{kd_experiments,kd_files}.tsv and data/encode/quantifications/. It also writes
data/encode/eclip_files.tsv and data/encode/eclip_raw/*.bed.gz: synthetic eCLIP peaks for
RBPX over the alternative segment of every planted event (plus peaks below the D12
thresholds and on the wrong strand, which must be filtered out), so ECLIP_FEATURES runs
without reaching the ENCODE portal. params.yaml runs only the knockdown branch.
Synthetic data only; nothing here comes from a real sample.
"""
import argparse
import gzip
import hashlib
import random
import sys
from pathlib import Path

import yaml

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--strand", choices=["reverse", "forward"], default="reverse")
    ap.add_argument("--branch", choices=["study", "knockdown"], default="study")
    a = ap.parse_args(argv)
    if a.branch == "knockdown":
        return knockdown(a.out.resolve())
    rng = random.Random(7)
    out = a.out.resolve()
    ref = out / "data" / "reference"
    fq = out / "fastq"
    rs = out / "data" / "rna-seq"
    for d in (ref, fq, rs):
        d.mkdir(parents=True, exist_ok=True)

    def seq(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    tx = {}
    for i in range(6):
        name = (f"ENST0000000{i}.1|ENSG0000000{i // 2}.1|-|-|T{i}-201|G{i // 2}|1500|"
                f"protein_coding|")
        tx[name] = seq(1500)
    with gzip.open(ref / "gencode.v99.transcripts.fa.gz", "wt") as fh:
        for k, v in tx.items():
            fh.write(f">{k}\n{v}\n")
    with gzip.open(ref / "GRCh38.primary_assembly.genome.fa.gz", "wt") as fh:
        fh.write(">chr1 1\n" + seq(4000) + "".join(tx.values()) + seq(4000) + "\n")
        fh.write(">chrM M\n" + seq(2000) + "\n")
    with open(ref / "gencode.v99.annotation.gtf", "w") as fh:
        for i, k in enumerate(tx):
            t, g = k.split("|")[:2]
            fh.write(f'chr1\tHAVANA\ttranscript\t{4001 + 1500 * i}\t{4000 + 1500 * (i + 1)}\t.\t+'
                     f'\t.\tgene_id "{g}"; transcript_id "{t}";\n')

    seqs = list(tx.values())
    rows = []
    for j, (sample, group) in enumerate([("GSMT1", "case"), ("GSMT2", "case"),
                                         ("GSMT3", "control"), ("GSMT4", "control")]):
        run = f"SRR90000{j}"
        weights = [5, 1, 3, 3, 1, 5] if group == "case" else [1, 5, 3, 3, 5, 1]
        paths = [fq / f"{run}_1.fastq.gz", fq / f"{run}_2.fastq.gz"]
        with gzip.open(paths[0], "wt") as f1, gzip.open(paths[1], "wt") as f2:
            for r in range(4000):
                s = rng.choices(seqs, weights)[0]
                st = rng.randint(0, len(s) - 300)
                frag = s[st:st + 300]
                m1, m2 = (rc(frag)[:75], frag[:75]) if a.strand == "reverse" else \
                    (frag[:75], rc(frag)[:75])
                f1.write(f"@{run}.{r}/1\n{m1}\n+\n{'I' * 75}\n")
                f2.write(f"@{run}.{r}/2\n{m2}\n+\n{'I' * 75}\n")
        row = {"sample": sample, "run": run, "group": group,
               "etiology": "synthetic", "sex": "", "age": "", "race": "",
               "strandedness": "auto"}
        for m, p in zip((1, 2), paths):
            b = p.read_bytes()
            row[f"fastq_{m}"] = f"file://{p}"
            row[f"bytes_{m}"] = len(b)
            row[f"md5_{m}"] = hashlib.md5(b).hexdigest()
        rows.append(row)
    cols = list(rows[0])
    with open(rs / "samplesheet_test.csv", "w") as fh:
        fh.write(",".join(cols) + "\n")
        for r in rows:
            fh.write(",".join(str(r[c]) for c in cols) + "\n")

    params = {"publish_dir": str(out / "publish"), "data_dir": str(out / "data"),
              "rnaseq_dir": str(rs), "genome_build": "GRCh38",
              "genome_source": "synthetic test fixture", "gencode_release": 99,
              "study_accession": "TEST", "study_batch": "test",
              "download_retry_wait": 0, "run_study": True, "run_knockdown": False}
    (out / "params.yaml").write_text(yaml.safe_dump(params))
    print(out / "params.yaml")
    return 0


def _eclip(out: Path) -> None:
    """Synthetic eCLIP peaks for RBPX: one passing peak inside each planted event's
    alternative exon, plus two that the D12 filters must remove."""
    import gzip

    import pandas as pd

    from route_a_fixture import PLANTED      # genes with a planted splicing change

    enc = out / "data" / "encode"
    raw = enc / "eclip_raw"
    raw.mkdir(parents=True, exist_ok=True)
    gtf = (out / "data" / "reference" / "gencode.v29.annotation.gtf").read_text()
    # middle exon of each planted gene: the SE event's alternative segment
    exons = {}
    for line in gtf.splitlines():
        f = line.split("\t")
        if len(f) > 8 and f[2] == "exon":
            gene = f[8].split('gene_id "')[1].split('"')[0]
            exons.setdefault(gene, []).append((int(f[3]), int(f[4]), f[6]))
    rows = []
    for g in sorted(PLANTED):
        gid = f"ENSG{g:05d}.1"
        spans = sorted(exons.get(gid, []))
        if len(spans) < 3:
            continue
        start, end, strand = spans[len(spans) // 2]
        # GTF is 1-based closed, BED 0-based half-open: [start - 1, end)
        rows.append((start - 1, end, strand, 5.0, 5.0))          # passes D12
        rows.append((start - 1, end, "-" if strand == "+" else "+", 5.0, 5.0))   # wrong strand
        rows.append((start - 1, end, strand, 1.0, 5.0))          # below log2FC >= 3
    with gzip.open(raw / "ENCFFECL1.bed.gz", "wt") as fh:
        for start, end, strand, fc, p in rows:
            fh.write(f"chr1\t{start}\t{end}\tpk\t0\t{strand}\t{fc}\t{p}\n")
    pd.DataFrame([{"accession": "ENCFFECL1", "rbp": "RBPX", "cell_line": "K562",
                   "experiment": "ENCSRECL1", "href": "/files/ENCFFECL1/@@download/ENCFFECL1.bed.gz",
                   "md5sum": None, "file_size": raw.joinpath("ENCFFECL1.bed.gz").stat().st_size,
                   "assembly": "GRCh38", "output_type": "peaks"}]
                 ).to_csv(enc / "eclip_files.tsv", sep="\t", index=False)


def knockdown(out: Path) -> int:
    from route_a_fixture import make_route_a     # tests/ is on sys.path (script directory)
    out.mkdir(parents=True, exist_ok=True)
    fx = make_route_a(out)
    ref = out / "data" / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    fx["gtf"].rename(ref / "gencode.v29.annotation.gtf")
    fx["genome"].rename(ref / "GRCh38.primary_assembly.genome.fa")
    # phyloP-like bigWig: score = position mod 10 / 10 on chr1 (UCSC names, as the real file)
    import pyBigWig
    chroms = {}
    for line in (ref / "GRCh38.primary_assembly.genome.fa").read_text().split(">")[1:]:
        name, *seq = line.splitlines()
        chroms[name.split()[0]] = sum(len(x) for x in seq)
    bw = pyBigWig.open(str(ref / "hg38.phyloP100way.bw"), "w")
    bw.addHeader(list(chroms.items()))
    n = chroms["chr1"]
    bw.addEntries("chr1", 0, values=[(i % 10) / 10 for i in range(n)], span=1, step=1)
    bw.close()
    (out / "data" / "suppa" / "tq").rename(out / "data" / "encode" / "quantifications")
    _eclip(out)
    params = {"publish_dir": str(out / "publish"), "data_dir": str(out / "data"),
              "rnaseq_dir": str(out / "data" / "rna-seq"), "genome_build": "GRCh38",
              "genome_source": "synthetic test fixture", "gencode_release": 29,
              "study_accession": "TEST", "study_batch": "test",
              "run_study": False, "run_knockdown": True,
              "eclip_raw_dir": str(out / "data" / "encode" / "eclip_raw")}
    (out / "params.yaml").write_text(yaml.safe_dump(params))
    print(out / "params.yaml")
    return 0


if __name__ == "__main__":
    sys.exit(main())
