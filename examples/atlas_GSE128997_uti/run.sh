#!/bin/bash
# Urinary tract infection against urine culture, paired by patient (GSE128997, a TEST study): the calls of every seed,
# the samples on the atlas's growth-phase and medium dimensions, and the paired test of `ecoli_atlas casestudy uti`.
#   conda activate ecoli_atlas; bash run.sh
#   MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}                 # every file of this example, each named after its step
T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
   --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
   --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
EA=$ROOT/bin/ecoli_atlas
# the study's samples (embedding and calls of the bundle and of every seed) as an `embed` output (extract_*), then its
# calls and its place on the growth-phase and medium dimensions fitted without the study (axis_*), one line per patient
# isolate from the urine culture to the sample from the patient (`infection` 0 and 1 of samples.csv, labelled with its
# `condition`)
$EA extract GSE128997 --models "$MODELS" --seeds --out "$OUT" --prefix extract_
$EA axes --models "$MODELS" --metadata $DATA/metadata_v2.tsv \
  --query "$OUT/extract_embedding.tsv" --query-study GSE128997 --exclude-study GSE128997 \
  --axis phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary \
  --holdout lag --holdout late_stationary --holdout long_term_stationary \
  --axis medium:medium_class:complex,defined_rich,minimal_plus_hydrolysate,defined_minimal \
  --where treated=false --where standard_rnaseq=true --series samples.csv:patient:infection --series-labels condition --seeds \
  --out "$OUT" --prefix axis_
# the paired test: each patient scored on a direction of the embedding fitted without it (casestudy_*)
$EA casestudy uti $T --models "$MODELS" --out "$OUT" --prefix casestudy_ --threads 16
