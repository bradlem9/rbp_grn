"""Synthetic inputs for route A (03 -> 03b -> 04 -> edgeprior labels).

Builds, in a directory:
  ref.gtf             400 two-transcript genes on chr1 (one skipped exon each), alternating
                      strands; gene 0 is named RBPX (the knockdown target)
  genome.fa           random chr1 sequence covering every gene, plus chrM
  data/encode/kd_experiments.tsv, kd_files.tsv   one shRNA knockdown (RBPX, K562) and its
                      control, two replicates each, GRCh38 / V29
  data/suppa/tq/ENCFF*.tsv                      RSEM-style transcript quantifications
                      As on ENCODE (seen 2026-12-11), every replicate also has a kallisto
                      "transcript quantifications" file (target_id, ..., tpm), listed with
                      an accession that sorts before the RSEM one.

Genes 1-40 lose 0.3 PSI of the inclusion isoform on knockdown; RBPX mRNA drops 80%.
Coordinates are GTF-style (1-based, closed).
"""
from pathlib import Path

import numpy as np
import pandas as pd

N_GENES = 400
PLANTED = range(1, 41)


def make_route_a(root) -> dict:
    root = Path(root)
    rng = np.random.default_rng(0)
    gtf, tx = [], []
    for g in range(N_GENES):
        gid, name = f"ENSG{g:05d}.1", ("RBPX" if g == 0 else f"GENE{g}")
        b, st = g * 10000 + 1000, ("+" if g % 2 else "-")
        ga = f'gene_id "{gid}"; gene_name "{name}";'
        gtf.append(f"chr1\tHAVANA\tgene\t{b}\t{b + 900}\t.\t{st}\t.\t{ga}")
        for t, exons in ((f"ENST{g:05d}1.1", [(b, b + 100), (b + 400, b + 500), (b + 800, b + 900)]),
                         (f"ENST{g:05d}2.1", [(b, b + 100), (b + 800, b + 900)])):
            ta = ga + f' transcript_id "{t}"; transcript_type "protein_coding";'
            gtf.append(f"chr1\tHAVANA\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t{st}\t.\t{ta}")
            gtf += [f"chr1\tHAVANA\texon\t{s}\t{e}\t.\t{st}\t.\t{ta}" for s, e in exons]
            tx.append((t, gid))
    (root / "ref.gtf").write_text("\n".join(gtf) + "\n")
    seq = "".join(rng.choice(list("ACGT"), N_GENES * 10000 + 5000))
    mt = "".join(rng.choice(list("ACGT"), 16569))
    with open(root / "genome.fa", "w") as fh:
        fh.write(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
        fh.write(">chrM\n" + "\n".join(mt[i:i + 60] for i in range(0, len(mt), 60)) + "\n")

    tx = pd.DataFrame(tx, columns=["transcript_id", "gene_id"])
    base = rng.uniform(0.3, 0.7, N_GENES)
    shift = np.zeros(N_GENES)
    shift[list(PLANTED)] = -0.3
    enc, tq_dir = root / "data" / "encode", root / "data" / "suppa" / "tq"
    enc.mkdir(parents=True)
    tq_dir.mkdir(parents=True)
    files = []
    for acc, sh in (("ENCSRKD1", shift), ("ENCSRCT1", 0 * shift)):
        for rep in (1, 2):
            psi = np.clip(base + sh + rng.normal(0, 0.02, N_GENES), 0.01, 0.99)
            gt = rng.lognormal(3, 0.5, N_GENES)
            tpm = np.column_stack([psi * gt, (1 - psi) * gt]).ravel()
            d = tx.assign(length=1000, effective_length=900, expected_count=tpm * 10,
                          TPM=tpm, FPKM=tpm)
            if acc == "ENCSRKD1":
                d.loc[d["gene_id"] == "ENSG00000.1", "TPM"] *= 0.2
            f = f"ENCFF{acc[-3:]}{rep}"
            d.to_csv(tq_dir / f"{f}.tsv", sep="\t", index=False)
            k = f"ENCFFA{acc[-3:]}{rep}"            # kallisto: sorts first
            d.rename(columns={"transcript_id": "target_id", "effective_length": "eff_length",
                              "expected_count": "est_counts", "TPM": "tpm"})[
                ["target_id", "length", "eff_length", "est_counts", "tpm"]
            ].to_csv(tq_dir / f"{k}.tsv", sep="\t", index=False)
            run = f"gs://encode-processing/caper_out_v04_05/rna/x/call-{{}}/shard-{rep - 1}"
            for acc_f, name in ((f, f"{run.format('rsem_quant')}/rep{rep}{acc}_anno_rsem.isoforms.results"),
                                (k, f"{run.format('kallisto')}/rep{rep}{acc}_abundance.tsv")):
                files.append({"accession": acc_f, "href": f"/files/{acc_f}/@@download/{acc_f}.tsv",
                              "experiment": acc, "output_type": "transcript quantifications",
                              "assembly": "GRCh38", "genome_annotation": "V29",
                              "bio_reps": str(rep), "md5sum": np.nan, "file_size": 1e6,
                              "file_format": "tsv", "submitted_file_name": name})
    pd.DataFrame(files).to_csv(enc / "kd_files.tsv", sep="\t", index=False)
    pd.DataFrame([{"accession": "ENCSRKD1", "rbp": "RBPX", "cell_line": "K562",
                   "method": "shRNA", "controls": "ENCSRCT1", "is_rbp_target": True}]
                 ).to_csv(enc / "kd_experiments.tsv", sep="\t", index=False)
    return {"gtf": root / "ref.gtf", "genome": root / "genome.fa", "encode": enc,
            "suppa": root / "data" / "suppa"}
