# Data procurement for edgeprior

Scripts that assemble every input `edgeprior` needs from public sources, plus
instructions for the parts that cannot be scripted. `run_all.sh` chains route A
end to end; each step can also be run alone and resumes where it stopped.

```bash
pixi install --locked                       # from the repository root; see ../README.md
THREADS=16 pixi run bash data_procurement/run_all.sh
```

These scripts predate the Nextflow pipeline. `run_all.sh` and steps 03, 03c and 06 do heavy
work and must run inside a Slurm job, not on a login node. rMATS (route B) is not in the pixi
environment; it will come from a biocontainers image in the pipeline.

## What comes from where

| Input | Source | Script |
| --- | --- | --- |
| Knockdown labels | ENCODE shRNA and CRISPR RNA-seq (K562, HepG2) + matched controls | 02, 03 (or 03c) |
| Genome, annotation | GENCODE, pinned to the release ENCODE quantified with | 01 |
| Events, regions, isoform map | SUPPA2 events from that GTF + genome FASTA | 03, 04 |
| PWMs | RNAcompete (MEME Suite database) and ENCODE RBNS k-mer enrichments | 05 |
| eCLIP overlap (optional feature) | ENCODE eCLIP peaks, GRCh38 | 06 |
| Regulator list | QuickGO splicing-regulation terms ∩ motif ∩ knockdown | 07 |
| Study-data isoform usage | Your RNA-seq, Salmon on the same annotation | 08 |
| Conservation, splice-site strength (optional) | UCSC phyloP100way; MaxEntScan via `maxentpy` | 01 `--phylop`, 04 |

## Steps

**SUPPA2** comes from bioconda (`suppa` 2.4) in the pixi environment, with statsmodels
pinned below 0.15 because SUPPA2 imports a function that statsmodels 0.15.0 removed.

**02 – ENCODE manifests.** Queries the ENCODE REST API for knockdown experiments, their
`possible_controls`, their transcript quantifications and BAMs, eCLIP peak BEDs and RBNS
enrichment tables. It downloads only metadata and prints what it found: assay titles,
eCLIP output types, and which GENCODE version the quantifications use
(`annotation_report.txt`). **Read that report and set `ANN` accordingly.** Everything
downstream, including your study data, must use that same GTF. It also writes
`download_sizes.tsv`: exact totals from ENCODE's metadata for what later steps would
download, to check against the approvals in `docs/datasets.md` first.

**01 – Reference.** GENCODE GTF, transcript FASTA and GRCh38 primary-assembly genome, and
optionally the phyloP bigWig (~10 GB):
`bash 01_download_reference.sh <release> <out_dir> [--phylop] [--log-dir DIR]`. Downloads
resume after interruption, gzip files are integrity-checked before use, and the GTF's
contigs must all be in the genome. More than 1 GB: run it inside a Slurm job.

**03 – Route A (default): ENCODE RSEM quantifications → SUPPA2.** This route downloads only
the small transcript-quantification TSVs, not reads or BAMs. It:
- builds per-condition TPM tables, pooling all listed controls for each knockdown;
- runs `psiPerEvent` once per condition and caches control PSI;
- runs `diffSplice -m empirical` with the control first and the knockdown second;
- records mRNA depletion of the target, used as `kd_efficiency` for shRNA and left blank for
  CRISPR, where knockouts often keep the mRNA.

Each diffSplice job writes to its own absolute directory. SUPPA merges every
`*.dpsi.temp.*` file it finds in the output directory, and uses the working directory for
relative paths, so shared directories silently mix results. Gene correction (`-gc`) is off
because edgeprior applies BH across events itself.

**03b – Sign check.** Recomputes mean PSI(KD) − mean PSI(control) from the `.psi` files and
correlates it with SUPPA's dPSI. On a synthetic test the correlation was +1.0, confirming that
with control first, SUPPA's dPSI equals knockdown minus control (`kd_is_cond2=1`). Run it on a
few real experiments anyway.

**03c – Route B (optional, not approved): ENCODE BAMs → rMATS.** Gives junction counts and
coverage-based testability, at the cost of multi-GB BAMs per sample. The BAM download is
not approved (`docs/decisions.md` D26), so the script refuses to run without
`--allow-bam-download`; `--lib-type` must be given explicitly rather than assumed. It streams BAMs one control group at a
time and deletes them afterwards. Only skipped-exon events are converted to SUPPA2-style ids.
`edgeprior train` prints how many labeled rows join the event table; expect some loss,
because rMATS and SUPPA2 can pick different flanking exons. Use route B to cross-check SE
labels, or in place of route A for SE, but not both for the same knockdown.

**04 – Event tables (Component 2).** Parses SUPPA2 coordinates for SE, A5, A3, MX and RI
events and writes the tables listed in the script docstring. For each event it extracts, in
transcript orientation:
- `up_flank`: the flank upstream of the alternative segment;
- `alt`: the alternative segment itself (`alt2` holds the second exon for MX);
- `down_flank`: the flank downstream of it.

AF events (promoter choice) and AL events (APA, deferred) are skipped. `--from-dpsi` keeps
only events tested in at least one knockdown. Add your study's events with `--extra-events`
so they also receive priors. Coordinates and strand handling were checked against a toy
genome for all five event types.

**05 – Motifs.** RNAcompete human PWMs come from the MEME Suite motif database. The script
tries recent versions until one downloads; pass `--meme-db-version` to pin one. RBNS PWMs
are built by aligning each RBP's top 5-mers to its best 5-mer, weighted by R − 1. On a
synthetic RBFOX2 table this recovers the GCAUG core. Inspect a few logos (RBFOX2, PTBP3,
HNRNPC) before trusting them.

**06 – eCLIP.** Filters peaks at log2FC ≥ 3 and −log10 p ≥ 3, pools both cell lines, and
counts strand-matched overlaps per channel. It keeps the replicate-merged file (most
biological replicates) per experiment. If you use this feature, also report results with
`--drop ext__eclip`, and don't derive any evaluation labels from eCLIP.

**07 – Regulator list.** QuickGO annotations to GO:0000381 and GO:0043484 (with
descendants), intersected with motif availability and ENCODE knockdowns. GO is incomplete
for splicing regulators. Review `motif_rbps_with_knockdown_not_in_go.txt` by hand.

**07b – Final regulator list (needs the paper's table).** Download Supplementary Data 1 of
Van Nostrand et al. 2020 and run
`python data_procurement/07b_vannostrand_regulators.py --xlsx Supplementary_Data_1.xlsx --gtf <GTF>`.
It reads the sheet's two-row header, reconciles symbols through the Ensembl GeneID (the
paper, ENCODE and motif files don't always use the same symbol), and writes
`splicing_rbps_final.txt` under the names the motif files use. The default rule keeps RBPs
annotated as splicing regulators (paper or GO) that have a motif, and drops core-spliceosome
components not also annotated as regulators. `rbp_regulator_table.tsv` records the decision
and reason for every candidate, for the thesis methods.

**08 – Study data.** Turns Salmon output, or a metacell/pseudobulk TPM matrix, into filtered
isoform usage, isoform TPM (for null matching) and gene TPM by symbol (for
activity-vs-mRNA comparisons). Samples are identified only through `--samplesheet`, a TSV
with a `sample` column and, for Salmon output, a `quant_dir` column; with `--matrix` the
samplesheet lists the matrix's column names.

## Run logs and checks

Every step writes one log, stdout and stderr combined, to `logs/<step>_<YYYYmmdd-HHMMSS>.log`
(change with `--log-dir`), recording the command, arguments, inputs, package versions, git
commit, outputs and whether the run succeeded. Outputs are written under temporary names and
renamed only when complete, so an interrupted step never leaves a file that looks finished,
and a rerun redoes only what is missing.

Steps fail, rather than continue with plausible but wrong data, when inputs disagree: contig
names that don't match, transcript or gene IDs from a different annotation, joins that match
less than a quarter of what they should (`docs/decisions.md` D27), empty results, or a tool that
produced no output. Every filter logs how many rows went in and how many were kept.

## Parts that need manual work

- **Van Nostrand et al. 2020 supplementary tables** (Nature 583:711). Download Supplementary
  Data 1 from the article page. Its RBP functional annotations are the citable basis for the
  final splicing-regulator list, and some papers also list knockdown validation results you
  can compare against the RNA-seq depletion estimate.
- **DeepRiPe / RBPNet features.** Clone the model repository and run it on
  `data/edgeprior_inputs/regions.fa`. Each header is `event_id|channel` and sequences are in
  transcript orientation, DNA alphabet. Reshape the scores to a long TSV with columns
  `event_id, rbp, channel, score`, then pass it as `--external deepripe=that.tsv`. Follow each
  model's own README for installation. They pin older TensorFlow/PyTorch versions, so a
  separate environment is easiest.
- **Your study RNA-seq.** Build a Salmon index from
  `gencode.v<same>.transcripts.fa.gz --gencode`, ideally with genome decoys. Quantify with
  `--numGibbsSamples 20` so Component 5 can reuse the replicates. For single-cell data, only
  full-length or long-read protocols resolve splicing, and you should aggregate to metacells
  before running 08.

## Cluster settings

These scripts are written for a Slurm cluster. Before running them elsewhere, check the wall
time (none is set), partition (`defq`), CPU and memory requests, and mail user against your
site's settings, as described in `../README.md`.

## Rough resource needs

| Step | Disk | Time |
| --- | --- | --- |
| Route A downloads | tens of GB | — |
| SUPPA2 diffSplice (empirical, single-threaded per job) | — | minutes to tens of minutes per knockdown; run the full set on a cluster or overnight with `--threads` |
| Route B | ~100 GB scratch while streaming; several TB to keep all BAMs | 30–60 CPU-minutes per knockdown |
| phyloP bigWig | ~10 GB | — |
| eCLIP peaks | < 1 GB | — |

## What was tested here

The ENCODE and QuickGO network calls could not be run from the sandbox where these scripts
were written. `02` was exercised against mocked API responses. The SUPPA2 route (`03`, `03b`),
event-table builder (`04`), RBNS PWM builder (`05`), eCLIP interval arithmetic (`06`) and
study-usage script (`08`) were run end to end on synthetic GTF/genome/quantification data,
feeding `edgeprior labels` and `featurize` successfully.

On first real use, look at what `02` prints and adjust the query strings if ENCODE's schema
differs. The strings to check are the assay names, `transcript quantifications`, the eCLIP
BED selection and the RBNS `enrichment` output type.
