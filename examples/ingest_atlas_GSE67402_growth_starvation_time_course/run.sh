#!/bin/bash
# GSE67402 growth and starvation time course: reads -> counts (inGEST), then counts -> embedding, calls and axes (atlas).
#   conda activate ecoli_ingest; bash run.sh ingest      # downloads the reads and runs the workflow in ingest/
#   conda activate ecoli_atlas;  bash run.sh atlas       # needs the inGEST results of the first step
#                                bash run.sh view        # only the page atlas/view_atlas.html again
#   INGEST_OUT=<folder> ATLAS_OUT=<folder> MODELS=<bundle> bash run.sh ...   # other folders, another model bundle
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
ING=${INGEST_OUT:-ingest}               # the inGEST run: its results, the downloaded reads, its logs
OUT=${ATLAS_OUT:-atlas}                 # every file of the atlas steps, each named after its step
view_page() {
  # one HTML page: the atlas in 3-D with these samples in it (open atlas/view_atlas.html in a web browser).
  # Study text, time courses and regulons are added when their tables are there.
  local V=(--models "$MODELS" --metadata $DATA/metadata_v2.tsv --counts $DATA/atlas_v2_counts.tsv --qc $DATA/sample_qc.tsv)
  [ -f $DATA/metadata_v2_studies.tsv ] && V+=(--studies $DATA/metadata_v2_studies.tsv)
  [ -f $DATA/metadata_v2_sample_text.tsv ] && V+=(--sample-text $DATA/metadata_v2_sample_text.tsv)
  [ -f $DATA/time_courses.tsv ] && V+=(--time-series $DATA/time_courses.tsv)
  [ -f $DATA/modules/modules.tsv ] && V+=(--modules $DATA/modules/modules.tsv --overlay-counts "$ING/results/all_samples_counts.tsv")   # ecoli_atlas download modules
  $ROOT/bin/ecoli_atlas view "${V[@]}" --embeddings "$OUT"=GSE67402_inGEST --overlay-metadata samples.csv --overlay-series replicate:time_h --out "$OUT/view_atlas.html"
}
case "${1:-}" in
  ingest)
    mkdir -p "$ING"
    $ROOT/bin/ecoli_ingest check --directory "$ING" --config config.yaml
    $ROOT/bin/ecoli_ingest run --directory "$ING" --config config.yaml --cores "${CORES:-44}" ;;
  atlas)
    $ROOT/bin/ecoli_atlas embed --ingest-results "$ING" --models "$MODELS" --fill-missing-gc study --seeds --out "$OUT" --prefix embed_
    # the study's samples on dimensions fitted on the atlas without the study (--exclude-study); --seeds: the range over the 8 seeds
    $ROOT/bin/ecoli_atlas axes --models "$MODELS" --metadata $DATA/metadata_v2.tsv \
      --query "$OUT" --query-study GSE67402 --exclude-study GSE67402 \
      --axis phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary \
      --holdout lag --holdout late_stationary --holdout long_term_stationary \
      --axis medium:medium_class:complex,defined_rich,minimal_plus_hydrolysate,defined_minimal \
      --where treated=false --where standard_rnaseq=true --series samples.csv:replicate:time_h --seeds --out "$OUT" --prefix axis_
    view_page ;;
  view) view_page ;;
  *) echo "usage: bash run.sh ingest|atlas|view" >&2; exit 2 ;;
esac
