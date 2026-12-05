#!/usr/bin/env bash
# End-to-end data procurement for edgeprior (route A). Run from the repository root:
#   bash data_procurement/run_all.sh
# Each step is resumable; re-running skips finished downloads and outputs.
set -euo pipefail
D=$(dirname "$0")
THREADS=${THREADS:-8}
export PYTHONPATH="$D:${PYTHONPATH:-}"

bash "$D/00_install_suppa.sh" tools/SUPPA
python "$D/02_encode_metadata.py" --out data/encode
cat data/encode/annotation_report.txt
ANN=${ANN:-V29}                    # set to the dominant genome_annotation in the report
V=${ANN#V}
bash "$D/01_download_reference.sh" "$V"          # add --phylop for conservation features
GTF=data/reference/gencode.v${V}.annotation.gtf

python "$D/03_route_a_suppa.py" --gtf "$GTF" --annotation "$ANN" \
    --suppa "python tools/SUPPA/suppa.py" --threads "$THREADS"
python "$D/03b_check_dpsi_sign.py" --n 5
python "$D/04_build_event_tables.py" --ioe data/suppa/events.ioe \
    --genome data/reference/GRCh38.primary_assembly.genome.fa \
    --from-dpsi data/suppa/dpsi --flank 250
python "$D/05_motifs.py"
python "$D/06_eclip_features.py"
python "$D/07_splicing_rbps.py"
RBPS=data/rbp_lists/splicing_rbps_with_motif.txt
if [ -n "${VN_XLSX:-}" ]; then      # VN_XLSX=path/to/Supplementary_Data_1.xlsx
  python "$D/07b_vannostrand_regulators.py" --xlsx "$VN_XLSX" --gtf "$GTF"
  RBPS=data/rbp_lists/splicing_rbps_final.txt
fi

# ---- edgeprior
python -m edgeprior labels --experiments data/labels_input/experiments.tsv --out data/labels.tsv
python -m edgeprior featurize --events data/edgeprior_inputs/events.tsv \
    --regions data/edgeprior_inputs/regions.tsv \
    --meme data/motifs/rnacompete_human.meme data/motifs/rbns.meme \
    --rbps "$RBPS" \
    --external eclip=data/edgeprior_inputs/eclip.tsv.gz --n-jobs "$THREADS" --out data/features
python -m edgeprior evaluate --features data/features --labels data/labels.tsv \
    --scheme rbp rbp_gene chrom cell_line --out results/eval
python -m edgeprior train --features data/features --labels data/labels.tsv --out results/model
python -m edgeprior predict --model results/model --features data/features --labels data/labels.tsv \
    --binding-col ext__eclip__peaks_any --out results/priors.tsv
python -m edgeprior evaluate --features data/features --labels data/labels.tsv \
    --scheme rbp_gene --drop ext__eclip --out results/eval_no_eclip
python -m edgeprior plot-eval --eval-dir full=results/eval no_eclip=results/eval_no_eclip \
    --model results/model --features data/features --labels data/labels.tsv \
    --heldout-json results/priors.heldout.json --format png pdf --out figures/eval
# Study data (after salmon, see 08_study_usage.py):
#   python data_procurement/08_study_usage.py --gtf "$GTF" --quant-dirs quant/* --out data/study
#   python -m edgeprior regulons --priors results/priors.tsv \
#       --isoform-map data/edgeprior_inputs/isoform_events.tsv \
#       --usage data/study/usage.tsv --iso-expr data/study/iso_tpm.tsv --out results/regulons
#   python -m edgeprior plot-regulons --regulon-dir results/regulons --metadata samples.tsv \
#       --group-col condition --rbp-expr data/study/rbp_expr.tsv --usage data/study/usage.tsv \
#       --out figures/regulons
