# Datasets

External data used by this project, where it goes, how big it is, and whether it is
approved for download. Download approvals are recorded in `docs/decisions.md` (D26).

## Storage layout

Raw and downloaded inputs live on NFS under the publish directory, read-only to the
pipeline once downloaded. The pipeline is launched from the BeeGFS project directory, with
`work/` and all caches there. Both locations are parameters in the cluster params file;
scripts never hardcode them.

For this project (set in `conf/params.cluster.yaml`):

| Role | Path (cluster) | Storage |
| --- | --- | --- |
| Project directory (launch, `work/`, `.singularity/`, `logs/`) | `/home/bradlem9/bradlem9/rbp_grn` | BeeGFS |
| Publish directory (final outputs) | `/home/bradlem9/isilon/src/rbp_grn` | NFS |
| Raw and downloaded inputs | `<publish>/data/` | NFS |
| Study RNA-seq | `<publish>/data/rna-seq/` | NFS |

Planned layout under `<publish>/data/`:

```
data/
├── reference/      GRCh38 genome, GENCODE GTF and transcripts, phyloP
├── encode/         manifests, annotation report, download sizes, eCLIP peaks, RBNS tables
│   └── quantifications/   knockdown and control transcript quantifications
├── motifs/         RNAcompete (MEME database) and RBNS-derived PWMs
├── rbp_lists/      GO-based and final splicing-regulator lists
├── literature/     Van Nostrand et al. 2020 Supplementary Data 1 (added by hand)
└── rna-seq/        study FASTQs (added by hand; read-only)
```

## Inventory

Sizes marked *estimate* could not be checked from the development session (the hosts are
not reachable there). The ENCODE manifest step reports exact totals from ENCODE's
`file_size` metadata before anything is downloaded.

| Dataset | Source | Build / release | Size | Status |
| --- | --- | --- | --- | --- |
| ENCODE RBP knockdown transcript quantifications (shRNA and CRISPR, K562 and HepG2, with matched controls) | ENCODE portal | GRCh38, GENCODE release per D2 | ~61 GB, *estimate* (1,956 RSEM files, one per replicate, × ~31 MB; revised 2026-12-11: ENCODE also lists a kallisto file per replicate, which route A does not use) | approved 2026-12-05; increase to be confirmed |
| ENCODE knockdown and control BAMs (route B, rMATS) | ENCODE portal | GRCh38 | several TB, *estimate* | **not approved** |
| GRCh38 primary-assembly genome FASTA | GENCODE (EBI FTP) | GRCh38 | ~0.9 GB compressed, ~3 GB unpacked, *estimate* | approved 2026-12-05 |
| GENCODE comprehensive annotation GTF | GENCODE (EBI FTP) | release per D2 | < 0.1 GB compressed, *estimate* | approved 2026-12-05 |
| GENCODE transcript FASTA | GENCODE (EBI FTP) | release per D2 | < 0.1 GB compressed, *estimate* | approved 2026-12-05 |
| phyloP 100-way conservation bigWig | UCSC (`hg38.phyloP100way.bw`) | hg38 (= GRCh38 coordinates, `chr` contig names) | ~10 GB, *estimate* | approved 2026-12-05 |
| ENCODE eCLIP peak BEDs | ENCODE portal | GRCh38 | < 1 GB, *estimate* | small; no approval needed |
| ENCODE RBNS k-mer enrichment tables | ENCODE portal | build-independent | < 0.1 GB, *estimate* | small; no approval needed |
| RNAcompete PWMs (`Ray2013_rbp_Homo_sapiens.meme`) | MEME Suite motif database tarball | build-independent | < 0.1 GB, *estimate* | small; no approval needed |
| GO splicing-regulator annotations | QuickGO REST API | — | < 1 MB | small; no approval needed |
| Van Nostrand et al. 2020, Supplementary Data 1 | Nature article page (open access) | — | < 1 MB | downloaded by hand |
| Study RNA-seq | user's own data | — | — | placed by hand in `data/rna-seq/` |

## Build and contig-name checks

All coordinate-bearing inputs are GRCh38. Contig names differ by source: GENCODE uses
`chr1 … chrM`, which matches UCSC's hg38 names for primary chromosomes; ENCODE files use
`chr` names. Every join or intersect between these inputs must check that contig names agree
(including the mitochondrial contig) and fail on zero or near-zero overlap. These checks are
part of the library-hardening work and are not yet in the code.

## eCLIP peaks (measured 2026-12-15)

`eclip_files.tsv` lists 250 GRCh38 peak BED files, one per eCLIP experiment, 21,160,491
bytes (0.02 GB) in total. They are downloaded by `ECLIP_FEATURES` inside the pipeline
rather than by a one-off step, because the overlap depends on `region_coords.tsv` from
`BUILD_EVENT_TABLES`. `params.eclip_raw_dir` can point at an existing copy so a rerun does
not fetch them again.

## Study RNA-seq: GSE141910

| Item | Value |
| - | - |
| GEO / SRA / BioProject | GSE141910 / SRP237337 / PRJNA595151 |
| Runs | 366 paired-end, Illumina HiSeq 2500; 361 with GEO characteristics |
| Total FASTQ | 2,229,963,949,849 bytes (~2.2 TB) |
| Pilot (12 samples) | 87,672,988,174 bytes (~88 GB), downloaded by the pipeline |

`assets/GSE141910_runs.tsv` is the run table the samplesheet is built from: ENA read_run
fields (FASTQ paths, sizes, MD5s) joined with the GEO sample characteristics (etiology,
sex, age, race). It was retrieved on 2026-12-08 through the seqout metadata service (a
mirror of SRA/ENA and GEO metadata), because ENA and GEO are not reachable from the
session that wrote it. Every downloaded FASTQ is checked against the MD5 in this table, so
a wrong entry fails the download rather than passing silently.
