# edgeprior — standalone RBP edge-prior model

Standalone implementation of **Component 3** of the *RBP-Aware Isoform GRN* thesis plan: a
supervised model trained on ENCODE RBP knockdown outcomes that returns a calibrated
**P(RBP functionally regulates splicing event)**. It also covers the two hand-offs the prior
exists for: mapping event priors onto isoforms to define **signed RBP regulons**, and scoring
**regulon activity** per sample or metacell (Component 7, idea 8). It does not depend on the
AlterNet fork; its outputs are plain TSVs that the RBP layer (Component 1) can consume.

## Status

This repository is being brought in line with the lab's workflow rules. The Nextflow
pipeline (`main.nf`) covers the study RNA-seq (FASTQ download, Salmon quantification, a
library-type check) and route A of the knockdown branch (SUPPA2 events, PSI and dPSI per
ENCODE knockdown, dPSI sign check); see "Pipeline" below. It also builds the event
tables. Features, training, prediction and regulons are not in it yet; until they are, run those steps as a Slurm job,
not on a login node. Scientific defaults and
their sign-off status are listed in `docs/decisions.md`; datasets and storage layout in
`docs/datasets.md`; the remaining work, through AlterNet integration and the thesis, in
`docs/roadmap.md`.

## Install and sanity check

The environment is managed with [pixi](https://pixi.prefix.dev/latest/) and pinned by
`pixi.lock` (linux-64). From the repository root:

```bash
pixi install --locked
pixi run test                                   # unit and smoke tests
pixi run lint                                   # ruff (errors only) and shellcheck
pixi run python -m edgeprior demo --out demo_out
```

`edgeprior` is used from the checkout (pixi puts the repository on `PYTHONPATH`), so call it
as `python -m edgeprior` inside `pixi run` or `pixi shell`. SUPPA2 comes from bioconda in the
same environment. Salmon is not part of it; it runs inside the Nextflow pipeline from the
image nf-core pins for Salmon 2.11.0.

The demo builds a synthetic dataset with a planted, position-dependent RNA map, then runs every
stage. It writes the comparison of estimated with true regulon activity to
`demo_out/activity_vs_truth.tsv` (Spearman correlation per RBP, grouped into trained,
held-out and no-knockdown RBPs) and the cross-validation results to `demo_out/eval/`. Exact
values vary with library versions. On synthetic data these numbers only show that the code is
wired correctly; they say nothing about performance on real data.

## Cluster settings

Before running anything on a Slurm cluster other than the one this project was developed
on, check that the settings match your site:

- **Wall time:** nothing here sets a time limit (`--time`). If your cluster requires one,
  add it to your job scripts and Nextflow profile.
- **Partition:** job scripts and the Nextflow `slurm` profile use `defq`. Change it to a
  partition that exists on your cluster.
- **CPU and memory requests:** each job and process requests its own `--cpus-per-task` and
  `--mem`. Check them against your node sizes and any per-user limits.
- **Mail user:** job scripts send end-of-job mail to the project owner's address
  (`--mail-user`). Replace it with yours or remove it.
- **Concurrency and retries:** the `slurm` profile keeps at most 50 pipeline jobs in the
  queue at once (`executor.queueSize`) and retries a failed task once before stopping the
  run (`errorStrategy 'retry'`, `maxRetries 1`). Adjust both to your site's limits.

## One-off setup steps

Steps that run once per project are pixi tasks driven by `conf/params.cluster.yaml`, which
holds every cluster path (project directory on BeeGFS, publish and data directories on NFS)
and the reference settings. Run them from the project directory on BeeGFS; the launcher
(`scripts/onetime.py`) refuses to run anywhere else, from NFS, with a required parameter
unset, or, for the two downloads, outside a Slurm job. Each step writes its log to
`logs/<step>_<YYYYmmdd-HHMMSS>.log`; `--dry-run` prints the command without running it.

In order:

| # | Command | Where | What it produces |
| --- | --- | --- | --- |
| 1 | `mkdir -p logs` | login node | Slurm writes job logs here and does not create it |
| 2 | `pixi run encode-metadata` | login node | ENCODE manifests, `annotation_report.txt`, `download_sizes.tsv` in `<data_dir>/encode/` |
| 3 | edit `gencode_release` in `conf/params.cluster.yaml` | — | the dominant release in `annotation_report.txt` (for V29, write `29`); commit it |
| 4 | `sbatch slurm/download-reference.sbatch` | Slurm | genome, GTF, transcripts, phyloP in `<data_dir>/reference/` |
| 5 | `sbatch slurm/download-encode-quant.sbatch` | Slurm | quantifications in `<data_dir>/encode/quantifications/` |
| 6 | `pixi run motifs` | login node | RNAcompete and RBNS PWMs in `<data_dir>/motifs/` |
| 7 | `pixi run rbp-lists` | login node | GO-based regulator lists in `<data_dir>/rbp_lists/` |
| 8 | download Supplementary Data 1 by hand and set `vannostrand_sd1` | — | see `data_procurement/README.md` |
| 9 | `pixi run vn-regulators` | login node | `splicing_rbps_final.txt` in `<data_dir>/rbp_lists/` |
| 10 | `pixi run study-samplesheet` | login node | `samplesheet_<study_batch>.csv` in `<rnaseq_dir>/` (the pipeline's input) |

Steps 4 and 5 can run at the same time. Check `<data_dir>/encode/download_sizes.tsv` before
step 5 against the approved sizes in `docs/datasets.md`. Extra arguments after a task name go
to the underlying script (for example `pixi run motifs --min-enrichment 2`).

Steps that repeat per knockdown or per sample (SUPPA2, event tables, features, training,
regulons) will run in the Nextflow pipeline. Until it exists, the scripts in
`data_procurement/` can be run directly as described there, inside a Slurm job.

## Pipeline

`main.nf` (Nextflow 25.10.2) has two branches, switched by `run_study` and
`run_knockdown` in `conf/params.cluster.yaml`.

The **study** branch runs the samples in `<rnaseq_dir>/samplesheet_<study_batch>.csv`:

| Process | Per | Does | Container |
| - | - | - | - |
| `FETCH_FASTQ` | sample | downloads both FASTQs from ENA over HTTPS (resumes after dropped connections) and checks size and MD5 | `rbp-grn-python` |
| `SALMON_INDEX` | run | decoy-aware index of the GENCODE transcripts with the genome as decoys (nf-core module) | nf-core's Salmon 2.11.0 image |
| `SALMON_QUANT` | sample | `--libType A --numGibbsSamples 20 --seqBias --gcBias` (nf-core module) | nf-core's Salmon 2.11.0 image |
| `CHECK_LIBTYPE` | run | tabulates detected library type and mapping rate; fails if samples disagree, contradict the samplesheet, or map below `min_percent_mapped` | `rbp-grn-python` |

The **knockdown** branch (route A) runs every ENCODE knockdown in
`<data_dir>/encode/kd_experiments.tsv` that has a control, on the GENCODE release
ENCODE quantified with:

| Process | Per | Does | Container |
| - | - | - | - |
| `SUPPA_GENERATEEVENTS` | run | SE, SS, MX, RI and FL events from the GTF (nf-core module) | `rbp-grn-python` |
| `ROUTE_A_PREPARE` | run | merges the events, checks transcript IDs against the ENCODE quantifications, writes one TPM table per knockdown and per control set, and the knockdown efficiency (`03_route_a_suppa.py --prepare-only`) | `rbp-grn-python` |
| `SUPPA_PSIPEREVENT` | condition | PSI per event (nf-core module) | `rbp-grn-python` |
| `SUPPA_DIFFSPLICE` | knockdown | empirical dPSI, control as condition 1 and knockdown as condition 2, `--tpm-threshold 1` (nf-core module) | `rbp-grn-python` |
| `COLLECT_EXPERIMENTS` | run | `experiments.tsv`; fails if any knockdown has no or an empty result | `rbp-grn-python` |
| `DPSI_SIGN_CHECK` | run | confirms dPSI = knockdown − control for every knockdown (`03b_check_dpsi_sign.py --n 0`) | `rbp-grn-python` |
| `BUILD_EVENT_TABLES` | run | for events tested in a knockdown: alternative segment and 250-nt flanks in transcript orientation, coordinates, isoform map, mean phyloP per region (`04_build_event_tables.py`); starts after the sign check passes | `rbp-grn-python` |
| `ECLIP_FEATURES` | run | eCLIP peak overlap per (event, RBP, region), the direct-binding feature (`06_eclip_features.py`); downloads ~250 peak BEDs (~21 MB) from the ENCODE portal. Skipped with `run_knockdown` off or `use_eclip: false` | `rbp-grn-python` |

Its outputs go to `<publish_dir>/results/knockdown/route_a/`: `events.ioe`, `plan.tsv`,
`experiments.tsv` with `dpsi/<ENCSR>.dpsi` next to it (ready for `python -m edgeprior
labels --experiments experiments.tsv`), and the logs of the Python steps; to
`<publish_dir>/results/knockdown/eclip/eclip.tsv.gz` (use with `featurize --external
eclip=eclip.tsv.gz`); and to `<publish_dir>/results/knockdown/event_tables/`: `events.tsv`, `regions.tsv`,
`region_coords.tsv`, `isoform_events.tsv` and `regions.fa`. Splice-site strength
(MaxEntScan) is not computed: `maxentpy` is not in the environment, so those two columns
are absent. Switch it on
(`run_knockdown: true`) after one-off steps 2 and 5.

Run the pipeline from the project directory on BeeGFS, after `pixi run study-samplesheet`
and the reference download (one-off steps 4 and 10):

```bash
mkdir -p logs
sbatch run_slurm.sh                 # add -stub-run to check the wiring first
```

`run_slurm.sh` reads `conf/params.cluster.yaml` and uses the work directory
`work_<study_batch>` on BeeGFS. Outputs are copied to NFS under
`<publish_dir>/results/<study_batch>/`: `salmon/<sample>/` (Salmon's output, including
`quant.sf` and the Gibbs samples in `aux_info/bootstrap/`), `salmon/libtype_summary.tsv`, and
`pipeline_info/` (`run_report.yml` with the reference and settings,
`software_versions.yml`, Nextflow's report, timeline and trace). Downloaded FASTQs stay in
the work directory and are not published; delete `work_<study_batch>` once the results are
checked.

Images are listed in `docs/containers.md`. The pipeline stops before any task starts if an
image it needs is not recorded in `docs/containers.tsv`.

Checking the wiring without the cluster (local executor, no containers; the pixi
environment must be first on `PATH`, because the nf-core modules ask Python for tool
versions even in stub runs):

```bash
pixi run python tests/pipeline_fixture.py tests/out/pipe                     # study branch
pixi run python tests/pipeline_fixture.py tests/out/kd --branch knockdown    # knockdown branch
export PATH="$PWD/.pixi/envs/default/bin:$PATH"
nextflow run main.nf -profile test -stub-run -params-file tests/out/pipe/params.yaml \
    --containers_tsv tests/data/containers.tsv
nextflow run main.nf -profile test -stub-run -params-file tests/out/kd/params.yaml \
    --containers_tsv tests/data/containers.tsv
```

Without `-stub-run` the same commands run the tools for real on the synthetic data (the
study branch also needs `salmon` 2.11.0 on `PATH`). The `test` profile is for that and
for stub runs only; never use it for cluster runs.

## Getting real data

See `data_procurement/README.md`: scripts that pull ENCODE knockdowns, eCLIP and RBNS,
GENCODE, RNAcompete PWMs and GO-based regulator lists, and build every input table below.

## Workflow

```bash
python -m edgeprior labels    --experiments experiments.tsv --out labels.tsv
python -m edgeprior featurize --events events.tsv --regions regions.tsv \
    --meme rbns.meme rnacompete.meme --rbps splicing_rbps.txt \
    --external deepripe=deepripe_long.tsv eclip=eclip_overlap.tsv --n-jobs 8 --out features/
python -m edgeprior evaluate  --features features/ --labels labels.tsv \
    --scheme rbp rbp_gene chrom cell_line --baseline ext__deepripe__... --out eval/
python -m edgeprior train     --features features/ --labels labels.tsv --out model/
python -m edgeprior predict   --model model/ --features features/ --labels labels.tsv \
    --binding-col ext__eclip__overlap --out priors.tsv
python -m edgeprior regulons  --priors priors.tsv --isoform-map isoform_events.tsv \
    --grn-edges grnboost_rbp_usage.tsv --usage usage.tsv --iso-expr iso_tpm.tsv --out regulons/
```

All thresholds live in `edgeprior/config.py` and can be overridden with `--config config.json`
(same nested structure as `Config.to_json`).

## Inputs

| File | Columns | Notes |
| --- | --- | --- |
| `events.tsv` | event_id, gene_id, chrom, strand, event_type, [numeric…] | Component 2 events (SUPPA2 ids). Extra numeric columns (MaxEntScan, phyloP) become `ev__` features. AF events are excluded by default. |
| `regions.tsv` | event_id, channel, sequence | One row per position channel, e.g. up_intron / alt_exon / down_intron. **Transcript orientation**; intronic flanks from the genome FASTA. |
| motifs | MEME file(s), or CISBP-RNA dir + RBP_Information table | RBP name from `--motif-map`, the MEME alt name, or the motif id prefix. Multiple motifs per RBP are max-pooled. |
| `experiments.tsv` | experiment_id, rbp, cell_line, method, kd_efficiency, format, path, [kd_is_sample1 / kd_is_cond2] | `format` = rmats_se, suppa or generic (event_id, dpsi, fdr, testable). |
| external (optional) | event_id, [rbp], [channel], value columns | DeepRiPe/RBPNet scores, eCLIP overlap, autoencoder or RNA-LM embeddings. |
| `isoform_events.tsv` | event_id, isoform_id, gene_id, sign | sign = +1 if the isoform carries the inclusion form. |
| usage / iso TPM | samples × isoforms | For regulon activity only (bulk samples or metacells). |

## What each stage does

**Labels.** dPSI is stored as knockdown minus control. Positive: |dPSI| ≥ 0.1 and FDR < 0.1 (D3).
Negative: testable in both conditions and |dPSI| < 0.05. Everything else, including untestable
events and the 0.05–0.1 grey zone, is unlabeled and never used as a negative. Experiments below
`min_kd_efficiency` are dropped. Replicate experiments collapse per (RBP, event, cell line) with
"any positive wins", because knockdown labels are dominated by false negatives.

**Features.** For each (RBP, event) and each region channel: best relative PWM score, soft
occupancy (log-sum-exp of window scores), occupancy z-score against dinucleotide-shuffled copies
of the *same* region (removes composition and length effects), hit count and hit density. Plus
RBP-agnostic region properties, motif-profile RBP descriptors (the hook for transfer to RBPs
without knockdowns) and any external feature tables.

**Model.** Gradient-boosted trees (LightGBM if installed, otherwise scikit-learn
HistGradientBoosting; both handle missing features natively), class-balanced, then isotonic or
Platt calibration on a slice of **unseen genes**. A second model trained on positives only
predicts P(RBP promotes inclusion), which supplies regulon signs where no knockdown exists.
`EdgePriorModel.explain()` returns TreeSHAP values so you can see which channel/feature drives
each prior.

**Evaluation.** Split schemes `rbp`, `gene`, `chrom`, `rbp_gene` (both held out at once, the
strictest) and `cell_line` (K562 ↔ HepG2). Reports AUPRC, AUROC, precision at recall 0.1/0.25/0.5,
Brier and ECE per fold and pooled, with PWM-only, random and any `--baseline` column scored on
identical rows. Use `--drop ext__ rbp__` etc. for ablations.

**Held-out RBPs.** `train` removes `heldout_rbps` (or a random 20%) entirely and records them.
`predict` flags them and writes `priors.heldout.json`, the only non-circular network-level check.

**Regulons and activity.** Edge sign = RBP direction × isoform sign, so +1 means usage rises with
RBP activity. Direction comes from the observed knockdown for training RBPs and from the direction
model otherwise (never from labels for held-out RBPs). Activity is the weighted mean z(logit usage)
of positive members minus negative members, tested against random isoform sets matched on
expression decile and isoforms-per-gene. `annotate_with_coexpression` produces the
Supported / Data-only / Prior-only categories and a rank-based combined score from GRNBoost2
importances.

## Figures

```bash
python -m edgeprior plot-eval --eval-dir full=results/eval no_eclip=results/eval_no_eclip \
    --model results/model --features data/features --labels data/labels.tsv \
    --heldout-json results/priors.heldout.json --format png pdf --out figures/eval
python -m edgeprior plot-regulons --regulon-dir results/regulons \
    --metadata samples.tsv --group-col condition --rbp-expr data/study/rbp_expr.tsv \
    --usage data/study/usage.tsv [--embedding umap.tsv] [--detail-rbps PTBP1 RBFOX2] \
    --format png pdf --out figures/regulons
```

(`scripts/plot_evaluation.py` and `scripts/plot_regulons.py` are equivalent wrappers.)
Each command writes the figures, the statistics tables behind them, and an `index.html`
gallery with a caption per figure. Every input except the first directory is optional;
figures whose inputs are missing are skipped.

**Evaluation** (`plot-eval`):
- **Per-fold metrics:** AUPRC, AUROC and precision at 25% recall for each fold, model against baselines.
- **Curves:** pooled out-of-fold precision-recall (step-interpolated, so ties are shown honestly) and ROC.
- **Calibration:** reliability diagram with quantile bins and 95% confidence intervals, ECE, and score histograms.
- **Per RBP:** AUPRC and lift over base rate, also written as `*_per_rbp_auprc.tsv`.
- **Split schemes and ablations:** pass several `name=dir` runs to compare them side by side.
- **Feature importance:** per feature and summed per region channel.
- **Held-out RBPs:** performance on RBPs never trained on.
- **RNA-map check:** mean own-motif occupancy z per region for knockdown events where the RBP promotes inclusion, promotes skipping, or has no effect, plus a per-RBP heatmap. Needs `--features` and `--labels`.

**Regulons** (`plot-regulons`):
- **Structure:** regulon size and sign balance, isoform-prior distributions by RBP group, and Supported / Data-only / Prior-only edge counts (when `edges_annotated.tsv` exists).
- **Activity heatmap:** samples ordered by group, or clustered when there are no groups.
- **Per-sample significance:** share of samples with BH-corrected q below 0.05.
- **Co-activity:** regulon-by-regulon correlation.
- **Group comparison** (`--group-col`): Mann-Whitney with Cohen's d for two groups, Kruskal-Wallis otherwise. Includes a volcano plot and box plots of the top RBPs; table in `group_differences.tsv`.
- **Activity vs own mRNA:** correlation per RBP (`--rbp-expr`).
- **Embedding:** activity painted on a supplied embedding, or on PCA of usage if none is given.
- **Member detail:** usage heatmaps of member isoforms with samples ordered by activity, for checking that a score isn't driven by a few isoforms. Needs `--usage`.

With pseudobulk data, define groups as donor × condition so the group tests don't treat cells as independent replicates.

## Outputs

`priors.tsv`: rbp, event_id, gene_id, event_type, prior, p_promotes_inclusion, direct_binding,
has_training_data, heldout_rbp, observed_label, observed_dpsi.
`regulons/isoform_priors.tsv`, `regulons.tsv`, `edges_annotated.tsv`, `activity_{activity,z,p,summary}.tsv`.
`eval/cv_<scheme>_{folds,summary,oof,calibration}.tsv`. `model/training_summary.json` with
held-out RBPs, per-RBP label counts and top features.

## Things to know before using it on real data

- **Priors for training RBPs are in-sample** on their own training events, so they are optimistic.
  Use the out-of-fold predictions from `evaluate` whenever you report performance for those RBPs.
- **Calibration reflects the ENCODE base rate** in K562/HepG2. In another tissue the true rate
  differs, so treat the probabilities as well-ranked and approximately scaled, not exact
  (planning caveat 9).
- **rMATS support is SE only** (converted to SUPPA2-style ids so it joins the event table). For other
  rMATS event types, convert to the generic format. For SUPPA2, confirm the dPSI sign on one known
  event and set `kd_is_cond2`.
- **Direct-binding flag** is PWM occupancy z ≥ 2 in any channel, or any `--binding-col` > 0. If
  eCLIP is used as a feature, don't also derive evaluation labels from eCLIP.
- **Memory**: the sequence table is events × RBPs × channels × 5 floats. Restrict to
  sequence-specific splicing RBPs with `--rbps`, as Component 1 recommends.
- Not implemented yet: the (RBP embedding, region embedding) transfer model (model 2 in the plan,
  "build only if the baseline works") and prior-informed GRNBoost2 feature sampling. Learned region
  embeddings plug in today as external feature tables.
