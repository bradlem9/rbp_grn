# Roadmap

What is finished, what is left, and in what order, from the current pipeline to the
submitted thesis. Scientific choices are recorded in [`decisions.md`](decisions.md);
this file tracks *work*, and each phase names the decisions it still needs.

Update the status column as phases land. Nothing below is scheduled against dates: the
ordering is by dependency.

## Where the project is (2026-12-25)

| Piece | State |
| - | - |
| `edgeprior` package (Component 3) and its CLI | written, tested on synthetic data |
| One-off setup steps 1–10 | run on the cluster |
| Pipeline, study branch (FASTQ → Salmon → library check) | run: 12-sample GSE141910 pilot |
| Pipeline, knockdown branch route A (SUPPA2 → dPSI → sign check → event tables) | run: 876 knockdowns, 192,275 events |
| `ECLIP_FEATURES` | merged (PR #15), **not yet run on the cluster** |
| Decisions D1–D32 | all accepted |
| AlterNet integration | not started |

Everything downstream of the event tables — labels, features, model, regulons — exists
only as library code and standalone scripts. The pipeline stops at `ECLIP_FEATURES`.

---

## Phase A — finish the edge-prior model in the pipeline (Component 3)

The remaining `edgeprior` CLI commands become pipeline processes, in dependency order.
Each is one change, wired into `main.nf`, with a `stub:` block, as the earlier ones were.

| # | Process | Wraps | Inputs | Notes |
| - | - | - | - | - |
| A1 | — | — | — | Run `ECLIP_FEATURES` on the cluster; confirm the RBP count and the hit rate in its log |
| A2 | `LABELS` | `edgeprior labels` | `experiments.tsv`, `dpsi/` | D3/D4/D5/D7 thresholds; logs counts per knockdown |
| A3 | `FEATURIZE` | `edgeprior featurize` | `regions.fa`, `events.tsv`, motif bank (step 6), `eclip.tsv.gz` | the heavy step: motif scan with a dinucleotide-shuffle null per region |
| A4 | `EVALUATE` | `edgeprior evaluate` | features, labels | one task per split scheme (rbp, gene, chrom, rbp_gene, cell_line) **plus the no-eCLIP ablation** (`--drop ext__eclip`) |
| A5 | `TRAIN` + `PREDICT` | `edgeprior train`, `predict` | features, labels | calibrated P(RBP regulates event) for every testable pair |
| A6 | `PLOT_EVAL` | `edgeprior plot-eval` | evaluate/train outputs | figures published to NFS |

**Blocking input:** `FEATURIZE` needs the motif bank from one-off step 6 and the
regulator list from steps 7–9; both were run on 2026-12-15.

**Decision checkpoints, promised at first results:**
- **D13** — classifier tuning. Revisit once held-out performance exists.
- **D10** — the RBNS PWM heuristic. Weak or wrong motifs show up as poor held-out
  performance for the affected RBPs, not as an error, so inspect per-RBP metrics.

**Risk.** `FEATURIZE` is the first step whose cost is unknown at real scale: roughly
150 RBPs × 192,275 events × 3–4 region channels, each with a shuffled null. Size it from a
single-chromosome trial before launching the full run.

---

## Phase B — study side: isoform usage and regulon activity (Components 2 and 7)

| # | Process | Wraps | Notes |
| - | - | - | - |
| B1 | `STUDY_USAGE` | `08_study_usage.py` | **not currently in the pipeline or the one-off steps** — the only orphaned script. Reads the Salmon quantifications; D23 filters (gene mean TPM ≥ 1, ≥ 2 expressed isoforms, no usage or variance gate) |
| B2 | `REGULONS` | `edgeprior regulons` | event priors → isoform priors (D17) → signed regulons (D18) |
| B3 | `REGULON_ACTIVITY` | same command | per-sample activity against the expression-matched null (D19), failing vs non-failing (D30), BH correction (D20) |
| B4 | `PLOT_REGULONS` | `edgeprior plot-regulons` | activity heatmap, volcano, category counts |

**Decision needed before B3 reports anything: scale.** The pilot is 12 samples
(6 failing, 6 non-failing). Group comparison on 6 vs 6 detects only large effects. Options:

- stay at 12 for the method demonstration, and say so plainly in the results;
- a middle subset (say 60, balanced) — about 440 GB of FASTQ;
- all 366 samples — about 2.2 TB.

The pipeline handles any of these unchanged: rebuild the samplesheet with
`--n-per-group` and a new `study_batch`. **This is the decision most likely to gate the
thesis timeline**, because the download and quantification are the long pole.

---

## Phase C — AlterNet integration (the thesis's novel contribution)

The first two phases produce the RBP layer. This phase is what the thesis is *for*:
feeding RBP → isoform scores into AlterNet's network construction and its importance
filtering, and showing that doing so reduces false positives.

### What AlterNet does, at the two points we touch

Read from the fork (`src/alternet/runners/run_alternet.py`, `postprocessing.py`):

1. `alternet_pipeline(transcript_data, appris_df, digger_df, tf_list, biomart, …)` runs
   GRNBoost2 `runs` times over the gene-level and transcript-level matrices, aggregates
   edges, then applies a **frequency filter** and an **importance filter** at
   `np.percentile(all_importances, q=80)`, and finally categorises edges
   (isoform-unique, likely-isoform-specific, equivalent, ambiguous, likely-gene-specific,
   gene-specific).
2. The regulator set is `tf_list`, a plain list of 1,797 gene symbols mapped to transcripts
   through biomart.

### Steps

| # | Step | What it involves |
| - | - | - |
| C1 | **Input adapter** | `iso_tpm.tsv` → AlterNet's `transcript_data` layout (`transcript_id`, `gene_id`, one column per sample). **Strip ENSEMBL version suffixes**: AlterNet's biomart, APPRIS and DIGGER tables use unversioned IDs (`ENST00000203407`), GENCODE/Salmon gives `ENST00000203407.5`. A silent empty join here is the single most likely integration bug — assert a minimum match rate, as route A already does |
| C2 | **Baseline run** | Unmodified AlterNet on the study isoform TPMs, to have a before/after. The fork's own example already uses MAGNet non-failing samples keyed by SRR accession, and our pilot runs appear in it, so the cohorts line up |
| C3 | **RBPs as regulators** | Extend `tf_list` with the splicing RBPs from steps 7/9 so GRNBoost2 can infer RBP → isoform edges directly. **Check the overlap first**: the shipped TF list already contains some RBPs (RBFOX2 is in it; QKI and SRSF1 are not), so the union must be deduplicated and the added set reported |
| C4 | **RBP-aware importance filtering** | The core change. An edge whose target isoform carries RBP support should survive a cut that it would otherwise fail, and an unsupported edge should not be privileged. Needs a new decision (see below) and must be switchable off for the ablation |
| C5 | **Does it reduce false positives?** | The claim in the thesis proposal. Needs an evaluation set that is independent of the prior — see below |
| C6 | **Fork hygiene** | Changes land on a branch of `matthewdbradley/alternet_fork`, not vendored into this repository; this repository pins the fork at a commit and calls it |

### Decisions this phase needs (not yet written down)

These are scientific choices, so they go in `decisions.md` with a default and a reason
before any code is written:

- **C4 rule.** How the RBP prior enters the filter. Candidates: a two-tier keep rule
  (keep if importance ≥ 80th percentile **or** isoform prior ≥ *p* and importance ≥ a lower
  percentile); a prior-weighted score (`importance_rank^a × prior^b`, as D22 already does
  for the co-expression combination); or re-ranking within each edge category. The two-tier
  rule is the most interpretable and the easiest to ablate.
- **C5 benchmark.** What counts as a true or false edge. Candidates: held-out ENCODE
  knockdown RBPs (consistent with D15, and already supported by the evaluation code);
  DIGGER domain-interaction evidence, which AlterNet already ships; recovery of known
  cardiac splicing regulators. The held-out-RBP route is the most defensible, because the
  prior never saw those RBPs.
- **Leakage.** eCLIP and the ENCODE knockdowns feed the prior; neither may define the
  benchmark. D12 already states this for the model; restate it for the integration.

---

## Phase D — stretch goals

Named in the thesis proposal, not required for a complete thesis. Attempt only if
Phases A–C are finished and reported.

| # | Goal | Readiness |
| - | - | - |
| D1 | **SHAP on the edge prior** (Component 6) | `edgeprior/model.py` already has it; needs a pipeline step and figures |
| D2 | **SHAP for sample/read ↔ isoform association** | not designed; needs a clear question before any code |
| D3 | **APA in 3′ / single-cell RNA-seq** | not started. A different assay, different quantification and a different event type: treat as a separate project unless time is abundant |

Be ready to drop D2 and D3. They are the parts of the proposal most likely to expand
without bound.

---

## Phase E — writing and reproducibility

Start this during Phase B, not after Phase C. The methods section is largely written
already, in `decisions.md`.

| # | Item | Source |
| - | - | - |
| E1 | **Methods** | `decisions.md` (32 entries, each with a reason) and `run_report.yml` from each run |
| E2 | **Figures** | `PLOT_EVAL` (A6), `PLOT_REGULONS` (B4), and the before/after comparison from C5 |
| E3 | **Reproducibility appendix** | `pixi.lock`, `docs/containers.tsv` (image digests), the pinned AlterNet commit, every seed |
| E4 | **Limitations** | see below — write these as they arise, not at the end |

### Limitations to state plainly

- **Transfer across tissues.** The prior is trained on K562 and HepG2 knockdowns and
  applied to heart tissue. Cardiac splicing regulators that ENCODE never knocked down —
  RBM20 and RBFOX1 among them — cannot have predicted regulons at all. This bounds what
  the method can find in this dataset, and it is not a flaw in the method.
- **Sample size**, if the pilot's 12 samples are the final cohort.
- **Low-usage isoforms.** D22 and D23 deliberately keep them, so some usage ratios rest on
  few reads. Salmon's Gibbs samples (D31) are the way to show that uncertainty.
- **Motif provenance.** The RBNS PWM builder is a heuristic (D10).

---

## Critical path

```
ECLIP_FEATURES (A1, run it)
   └─> LABELS ─> FEATURIZE ─> EVALUATE ─> TRAIN ─> PREDICT          [Phase A]
                                             └─> REGULONS ─> ACTIVITY  [Phase B, needs STUDY_USAGE]
                                                    └─> AlterNet integration  [Phase C]
                                                           └─> thesis results [Phase E]
```

Three things can be done in parallel with Phase A, and should be, because each is slow or
blocking:

1. **Decide the study cohort size** (Phase B) — the download is the long pole.
2. **Run baseline AlterNet** (C2) on the pilot isoform TPMs — it needs no RBP layer, and it
   surfaces the ID-version problem early.
3. **Draft the C4 and C5 decisions** — they need thought, not compute.
