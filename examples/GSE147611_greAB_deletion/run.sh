#!/bin/bash
# GSE147611, wild type against greA greB deletion (3 + 3 samples): reads -> counts (inGEST), then counts -> embedding,
# calls and atlas neighbours (atlas). The smallest read-based example: about 2 million read pairs per library.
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
  $ROOT/bin/ecoli_atlas view "${V[@]}" --embeddings "$OUT"=GSE147611_inGEST --overlay-metadata samples.csv --out "$OUT/view_atlas.html"
}
case "${1:-}" in
  ingest)
    mkdir -p "$ING"
    $ROOT/bin/ecoli_ingest check --directory "$ING" --config config.yaml
    $ROOT/bin/ecoli_ingest run --directory "$ING" --config config.yaml --cores "${CORES:-8}" ;;
  atlas)
    $ROOT/bin/ecoli_atlas embed --ingest-results "$ING" --models "$MODELS" --out "$OUT" --prefix embed_
    $ROOT/bin/ecoli_atlas compare --embeddings "$OUT" --models "$MODELS" --atlas-metadata $DATA/metadata_v2.tsv \
      --metadata samples.csv --group-by condition --exclude-study GSE147611 --out "$OUT" --prefix compare_
    view_page ;;
  view) view_page ;;
  *) echo "usage: bash run.sh ingest|atlas|view" >&2; exit 2 ;;
esac
