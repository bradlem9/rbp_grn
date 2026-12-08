# Decisions

Scientific and design choices for this project, with the reason for each and its status.
The project rules make tools, thresholds, normalisation, statistical models and
multiple-testing methods the user's decision. Defaults marked **awaiting sign-off** were
set during early development without that approval; they stay as they are until each is
accepted or changed here, and a change is made in its own commit that cites the entry.

Status values: **accepted** (user decision, dated), **awaiting sign-off**, **open**
(no default chosen yet).

## Reference and annotation

### D1. Genome build: GRCh38 — accepted 2026-12-05

The project default build is T2T-CHM13v2.0, but the labels for the edge-prior model come
from ENCODE RBP knockdown RNA-seq, whose processed transcript quantifications exist only on
GRCh38. eCLIP peaks and phyloP scores are also GRCh38. Moving to T2T would require
re-quantifying every knockdown and control from FASTQ against a CHM13 annotation and
lifting over or dropping eCLIP and phyloP. The user chose GRCh38 for data compatibility.
Build, source and annotation release are pipeline parameters and are written into every
run report.

### D2. Annotation release — open

Must be the GENCODE release ENCODE used for its knockdown transcript quantifications, so
that transcript IDs and events agree across labels, features and study data.
`data_procurement/02_encode_metadata.py` reports the release counts in
`annotation_report.txt`; the dominant release becomes the project annotation. Expected to be
V29, unconfirmed until that report exists.

## Knockdown labels (`edgeprior/config.py`, `LabelConfig`)

### D3. Positive label: |ΔPSI| ≥ 0.10 and FDR < 0.05 — awaiting sign-off

ΔPSI is knockdown minus control. ENCODE's own splicing analysis (Van Nostrand et al. 2020,
Nature 583:711, Methods: rMATS, |inclusion level difference| > 0.05, P < 0.05, FDR < 0.05)
used a 0.05 effect cut-off. 0.10 was chosen here to bias positives toward robust effects,
because the labels train a classifier and false positives propagate into every prior.
Alternative: match ENCODE (0.05), which roughly increases positives and label noise.

### D4. Negative label: testable and |ΔPSI| < 0.05 — awaiting sign-off

Events with 0.05 ≤ |ΔPSI| < 0.10 are left unlabeled as a grey zone rather than called
negative, so that weak true effects are not trained as "no regulation". Untestable events
are never negatives.

### D5. Knockdown efficiency cut-off: 0.5 (shRNA only) — awaiting sign-off

Experiments where the target's mRNA is depleted by less than 50% (from the RNA-seq itself)
are dropped. CRISPR experiments are not filtered this way because knockouts often leave the
mRNA present. Heuristic; no literature threshold found yet.

### D6. Testability (route B, rMATS): ≥ 10 junction reads per replicate on average, in both conditions — awaiting sign-off

Heuristic minimum coverage for a ΔPSI estimate to be meaningful. Route A (SUPPA2) instead
uses D11.

### D7. Replicate collapsing: positive if any experiment is positive — awaiting sign-off

When an RBP has several knockdowns (cell lines, shRNA and CRISPR), a pair is positive if any
experiment is positive and negative only if all labeled experiments are negative. Chosen
because knockdown labels are dominated by false negatives (incomplete depletion, paralog
compensation). Alternative: require agreement, which lowers recall.

## Events and sequence features

### D8. Event types: SE, A5, A3, MX, RI; alternative first and last exons excluded — awaiting sign-off

Alternative first exons are mostly promoter choice (transcriptional, not RBP-driven).
Alternative last exons overlap alternative polyadenylation, which is deferred.
Implemented in two places: `04_build_event_tables.py --types` builds only SE, A5, A3, MX
and RI, and `edgeprior` additionally drops AF events from any event table by default
(`FeatureConfig.exclude_event_types`).

### D9. Flank length: 250 nt per side; alternative segments longer than 1,000 nt keep both 500-nt ends — awaiting sign-off

Within the 200–300 nt range in the planning document. Most splicing-regulatory binding in
published RNA maps lies within a few hundred nucleotides of the splice sites.

### D10. Motif scoring — awaiting sign-off

- PWM pseudocount 0.01; a window counts as a hit at ≥ 0.8 of the motif's maximum score.
- Occupancy is compared with 5 dinucleotide-shuffled copies of the same region (z-score,
  null SD floored at 0.1), which removes composition and length effects.
- RBNS PWMs are built from each RBP's top 10 enriched 5-mers aligned to the best one and
  weighted by R − 1. This is a simple heuristic, not a published method; consensus
  sequences must be checked against known motifs before use.
- **Minimum enrichment, accepted 2026-12-08:** the most enriched k-mer must reach R ≥ 1.5,
  otherwise the RBP gets no RBNS motif (`05_motifs.py --min-enrichment`). Added because the
  builder accepted any k-mer with R > 1, so a table with no real enrichment (all R ≈ 1.01 in
  a synthetic test) still produced a confident-looking PWM. Consensus sequences should still
  be checked against known motifs.

### D11. SUPPA2 differential splicing: empirical method, transcript TPM threshold 1.0, no gene-level correction — awaiting sign-off

The empirical method is SUPPA2's recommended mode for replicate data. Gene correction is off
because edgeprior applies Benjamini–Hochberg across all events itself.

### D12. eCLIP peaks: fold enrichment ≥ 8 (log2 ≥ 3) and P ≤ 0.001, replicate-merged file, both cell lines pooled — awaiting sign-off

Matches the significance criteria used by Van Nostrand et al. 2020 for reproducible peaks.
eCLIP is used only as a feature, never to make evaluation labels, and every evaluation is
also run without it.

The `direct_binding` flag on an edge is set when the RBP's own motif occupancy z-score is
≥ 2 in any region channel (`FeatureConfig.direct_z_threshold`), or when any column passed
with `predict --binding-col` (for example eCLIP peak overlap) is positive.

## Model and evaluation (`ModelConfig`, `Config`)

### D13. Classifier: gradient-boosted trees (LightGBM; scikit-learn HistGradientBoosting fallback) — awaiting sign-off

The planning document's baseline model. Hyperparameters: learning rate 0.05, 400
iterations, 31 leaves, minimum 40 samples per leaf, L2 1.0. Not tuned.

### D14. Class balancing on; isotonic calibration on 20% of genes held out from fitting — awaiting sign-off

Labels are highly imbalanced. Calibration is done on unseen genes so that probabilities can
be thresholded and combined downstream. Alternative: Platt scaling (smoother, fewer
parameters).

### D15. Held-out RBPs: 20% of knockdown RBPs, chosen at random with seed 0 — awaiting sign-off

These RBPs are never used for training; all network-level validation claims use them only.
A fixed, user-chosen list is supported and may be preferable (for example, keeping
well-studied regulators such as PTBP1 or RBFOX2 out of training as positive controls).

### D16. Evaluation metrics and split schemes — awaiting sign-off

Primary metric AUPRC; also AUROC, precision at 10/25/50% recall, Brier score and expected
calibration error (10 bins). Split schemes: held-out RBPs, held-out genes, held-out
chromosomes, RBPs × genes, and cross-cell-line.

## Regulons and activity (`edgeprior/regulon.py`)

### D17. Event-to-isoform aggregation: maximum event prior per isoform — awaiting sign-off

Conservative; noisy-OR is available but grows with the number of events per isoform.

### D18. Regulon membership: isoform prior ≥ 0.5, known sign, at least 5 members — awaiting sign-off

0.5 is the natural cut-off for a calibrated probability; it is not tuned.

### D19. Activity score and null — awaiting sign-off

- Usage is logit-transformed (clipped to [0.01, 0.99]) and z-scored per isoform.
- Activity = weighted mean z of positive-sign members minus that of negative-sign members.
- Null: 200 random isoform sets per regulon, matched on expression decile and isoforms per
  gene, seed 0. Two-sided empirical p-values.

### D20. Multiple testing: Benjamini–Hochberg — awaiting sign-off

Used for knockdown p-values (SUPPA2 route), per-sample activity tests and group tests.

### D21. Group comparison: Mann–Whitney U with Cohen's d (two groups), Kruskal–Wallis with ε² (more) — awaiting sign-off

Rank-based tests, since activity scores need not be normal. With pseudobulk data, groups
must be defined at donor × condition level to avoid pseudoreplication.

### D22. Co-expression combination with GRNBoost2: top 10% of regulators per target counts as detected; combined score = prior rank^0.5 × importance rank^0.5 — awaiting sign-off

Importances are rank-normalised within each target because they are not comparable across
targets. The final combination rule is an open question in the planning document.

## Study data (`data_procurement/08_study_usage.py`)

### D23. Usage filters: gene mean TPM ≥ 1, isoform mean usage ≥ 0.05, at least 2 expressed isoforms, usage variance ≥ 1e-4 — awaiting sign-off

Heuristic filters to remove unstable usage ratios at low counts.

## Data-integrity checks

### D27. Near-zero overlap: a join that matches under 25% of the expected rows fails — accepted 2026-12-08

The project rules treat zero or near-zero overlap after a join, intersect or merge as a
failure. "Near-zero" needs a number; the user set 25% (`edgeprior.runlog.MIN_JOIN_FRACTION`),
lowered from the 50% first proposed.
It applies where nearly everything should match: knockdown events to the event table,
event priors to isoforms, regulon members to the usage matrix, quantified transcripts to the
annotation, and events to genome contigs. Joins that legitimately cover a subset (eCLIP
exists for about 150 RBPs, DeepRiPe for its own RBP panel) are checked on the shared key
instead (for example, event IDs), not on RBP coverage. A lower value tolerates more ID
mismatch silently; a higher one may fail on real annotation differences.

Joins where partial overlap is the expected biological outcome fail only at zero overlap,
and their matched fraction is logged for review: regulon members present in the study's
usage data (a tissue expresses only part of each regulon) and GRN regulators or targets
present in the priors (GRNBoost2 targets include isoforms without events).

## Study data

### D28. Study RNA-seq: GSE141910 (MAGNet left ventricle) — accepted 2026-12-08

Left-ventricle RNA-seq from non-failing donor hearts and failing hearts (DCM, HCM, PPCM);
366 paired-end runs on SRA (SRP237337), public. GEO's processed files are gene-level only,
so quantification starts from the FASTQs. The edge-prior model is trained on K562/HepG2
knockdowns; cardiac regulators that ENCODE did not knock down (for example RBFOX1, RBM20)
cannot have predicted regulons. Five runs belong to GEO samples that are still private
and have no etiology; they are excluded.

### D29. Pilot: 12 samples, 6 failing vs 6 non-failing, balanced by sex — accepted 2026-12-08

The user chose a 12-sample pilot (6 vs 6) before the full download (~2.2 TB). The failing
group pools DCM, HCM and PPCM ("diseased"). Samples are drawn at random with a recorded
seed (`study_seed` in the params file), 3 male and 3 female per group so that sex does not
confound the comparison; the sex balance is a default proposed by Claude and can be
switched off (`study_stratify_by: null`). Pooled etiologies add heterogeneity; restricting
cases to DCM is the alternative. All 12 samples download at once (~88 GB on BeeGFS).

### D30. Comparison: failing hearts vs non-failing donors — accepted 2026-12-08

Regulon activity contrasts the failing group with the non-failing donors.

### D31. Salmon settings — accepted 2026-12-08

Decoy-aware index (GENCODE transcripts with the whole genome as decoys), `--libType A`
(detected, then checked by CHECK_LIBTYPE), 20 Gibbs samples, `--seqBias --gcBias`. The user
kept Claude's proposed defaults. Salmon 2.11.0's help does not recommend for or against the
bias flags; both are kept, as originally proposed. Salmon 2.11.0 has no option to seed
the Gibbs sampler, so the Gibbs samples differ between runs; the point estimates do not
(deterministic mode is Salmon's default since 2.6.0).

### D32. Near-zero mapping: a sample mapping under 1% of fragments fails the run — awaiting sign-off

Applies the "zero or near-zero overlap is a failure" rule to read mapping (wrong
reference, species or files). Low but non-zero mapping rates are reported in
`libtype_summary.tsv`, not failed. Parameter `min_percent_mapped`.

## Infrastructure

### D24. Pipeline engine: Nextflow for repeated and heavy steps — accepted 2026-12-05

One-off steps (metadata, regulator lists, motifs) stay standalone scripts run through pixi.

### D25. Storage — accepted 2026-12-05

BeeGFS project directory (launch, `work/`, caches) and an NFS publish directory for inputs
and final outputs; raw data under `data/` in the publish directory, study RNA-seq under
`data/rna-seq/`. Exact paths live in the cluster params file, not in scripts.

### D26. Downloads approved — accepted 2026-12-05

ENCODE transcript quantifications, GRCh38 genome, GENCODE GTF and transcript FASTA, and the
phyloP bigWig. ENCODE BAMs (route B) are **not** approved. See `docs/datasets.md`.
