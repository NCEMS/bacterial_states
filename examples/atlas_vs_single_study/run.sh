#!/bin/bash
# What does the atlas add to one study's DESeq2 analysis? Temperature, growth phase and oxygen: every
# study with a within-study contrast is held out in turn and predicted from the others by a single study's DESeq2
# result, by their meta-analysis, and by the atlas (scripts/compare.py); one figure.
# Two steps, because DESeq2 (R) is in the inGEST environment and the model in the ATLAS one (inGEST itself is not run):
#   conda activate ecoli_ingest; bash run.sh deseq       # DESeq2 on every study alone -> atlas/deseq_<condition>/
#   conda activate ecoli_atlas;  bash run.sh             # the comparison and the figure -> atlas/tables_*, atlas/figures_*
# Needs the axes of ../atlas_temperature_axis and ../atlas_oxygen_axis (bash run.sh axes in each, with their default
# output folder): they are the atlas's scores for two of the conditions.
#   MODELS=<bundle> for another bundle; ATLAS_OUT=<folder> for another output folder (default: atlas/)
#   bash run.sh figure   draws the figure again from the tables
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}
A="--data $DATA --models $MODELS --axes .."
for a in temperature oxygen; do
  [ -f ../atlas_${a}_axis/atlas/axis_${a}_scores.tsv ] || { echo "run.sh: no ../atlas_${a}_axis/atlas/axis_${a}_scores.tsv: run 'bash ../atlas_${a}_axis/run.sh axes' first" >&2; exit 1; }
done
case "${1:-}" in
  deseq)
    command -v Rscript >/dev/null || { echo "run.sh deseq: Rscript not on PATH (conda activate ecoli_ingest)" >&2; exit 1; }
    python3 scripts/make_deseq_inputs.py $A --out "$OUT"
    Rscript scripts/run_deseq.R "$OUT/deseq_temperature" "$OUT/deseq_phase" "$OUT/deseq_oxygen" ;;
  figure) python3 scripts/fig_value_added.py --tables "$OUT" --out "$OUT" ;;
  "")
    [ -f "$OUT/deseq_temperature/pairs.tsv" ] || { echo "run.sh: no $OUT/deseq_temperature: run 'bash run.sh deseq' in the ecoli_ingest environment first" >&2; exit 1; }
    python3 scripts/compare.py $A --deseq "$OUT" --out "$OUT" --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv
    python3 scripts/fig_value_added.py --tables "$OUT" --out "$OUT" ;;
  *) sed -n '2,12p' "$0"; exit 1 ;;
esac
