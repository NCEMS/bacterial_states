#!/bin/bash
# What does the atlas add to one study's DESeq2 analysis? Temperature, growth phase and oxygen: every
# study with a within-study contrast is held out in turn and predicted from the others by a single study's DESeq2
# result, by their meta-analysis, and by the atlas (scripts/compare.py); one figure.
# Two steps, because DESeq2 (R) is in the inGEST environment and the model in the ATLAS one:
#   conda activate ecoli_ingest; bash run.sh deseq       # DESeq2 on every study alone -> deseq/
#   conda activate ecoli_atlas;  bash run.sh             # the comparison and the figure -> tables/, figures/
# Needs the axes of ../atlas_axes (bash ../atlas_axes/run.sh): they are the atlas's scores for two of the conditions.
#   MODELS=<bundle> for another bundle;  bash run.sh figure   draws the figure again from tables/
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
AXES=../atlas_axes/axes
A="--data $DATA --models $MODELS --axes $AXES"
[ -f $AXES/temperature/axis_temperature_scores.tsv ] || { echo "run.sh: no $AXES/temperature: run ../atlas_axes/run.sh first" >&2; exit 1; }
case "${1:-}" in
  deseq)
    command -v Rscript >/dev/null || { echo "run.sh deseq: Rscript not on PATH (conda activate ecoli_ingest)" >&2; exit 1; }
    python3 scripts/make_deseq_inputs.py $A
    Rscript scripts/run_deseq.R deseq/temperature deseq/phase deseq/oxygen ;;
  figure) python3 scripts/fig_value_added.py ;;
  "")
    [ -f deseq/temperature/pairs.tsv ] || { echo "run.sh: no deseq/: run 'bash run.sh deseq' in the ecoli_ingest environment first" >&2; exit 1; }
    python3 scripts/compare.py $A --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv
    python3 scripts/fig_value_added.py ;;
  *) sed -n '2,10p' "$0"; exit 1 ;;
esac
