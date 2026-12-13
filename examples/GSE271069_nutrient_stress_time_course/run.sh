#!/bin/bash
# GSE271069 nutrient stress in two media: reads -> counts (inGEST), then counts -> embedding, calls of every seed,
# comparison with the atlas, and the samples on the atlas's growth-phase and medium dimensions along each culture
# (the study is a forced TEST study).
#   conda activate ecoli_ingest; bash run.sh ingest      # 16 libraries, 25 GB of reads
#   conda activate ecoli_atlas;  bash run.sh atlas       # needs the inGEST results of the first step
#                                bash run.sh view        # only the page atlas/atlas_view.html again
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
view_page() {
  # one HTML page: the atlas in 3-D with these samples in it (open atlas/atlas_view.html in a web browser).
  # Study text, time courses and regulons are added when their tables are there.
  local V=(--models "$MODELS" --metadata $DATA/metadata_v2.tsv --counts $DATA/atlas_v2_counts.tsv --qc $DATA/sample_qc.tsv)
  [ -f $DATA/metadata_v2_studies.tsv ] && V+=(--studies $DATA/metadata_v2_studies.tsv)
  [ -f $DATA/metadata_v2_sample_text.tsv ] && V+=(--sample-text $DATA/metadata_v2_sample_text.tsv)
  [ -f $DATA/time_courses.tsv ] && V+=(--time-series $DATA/time_courses.tsv)
  [ -f $DATA/modules/modules.tsv ] && V+=(--modules $DATA/modules/modules.tsv --overlay-counts results/all_samples_counts.tsv)   # ecoli_atlas download modules
  $ROOT/bin/ecoli_atlas view "${V[@]}" --embeddings atlas/embedded=GSE271069_inGEST --overlay-metadata samples.csv --out atlas/atlas_view.html
}
case "${1:-}" in
  ingest)
    $ROOT/bin/ecoli_ingest check
    $ROOT/bin/ecoli_ingest run --cores "${CORES:-96}" --max-downloads 6 ;;
  atlas)
    $ROOT/bin/ecoli_atlas embed --ingest-results . --models "$MODELS" --seeds --out atlas/embedded
    $ROOT/bin/ecoli_atlas compare --embeddings atlas/embedded --models "$MODELS" --out atlas/compared \
      --atlas-metadata $DATA/metadata_v2.tsv --exclude-study GSE271069 \
      --metadata samples.csv --group-by condition --order-by order
    # the samples on dimensions fitted on the atlas without the study, one panel per medium and one line per replicate
    # along the time points (`order` of samples.csv, labelled with `timepoint`: GLU L, S1, S2; CAS P1, P2, P3, S1, S2)
    $ROOT/bin/ecoli_atlas axes --models "$MODELS" --metadata $DATA/metadata_v2.tsv \
      --query atlas/embedded --query-study GSE271069 --exclude-study GSE271069 \
      --axis phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary \
      --holdout lag --holdout late_stationary --holdout long_term_stationary \
      --axis medium:medium_class:complex,defined_rich,minimal_plus_hydrolysate,defined_minimal \
      --where treated=false --where standard_rnaseq=true --series samples.csv:replicate:order:medium --series-labels timepoint --seeds --out atlas/axes
    view_page ;;
  view) view_page ;;
  *) echo "usage: bash run.sh ingest|atlas|view" >&2; exit 2 ;;
esac
