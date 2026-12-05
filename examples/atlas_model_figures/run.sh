#!/bin/bash
# Figures of the training data and of the atlas model (ecoli_atlas figures): data composition, TEST evaluation, head
# scores, gene correlates, study leakage, thresholds, and maps of the whole atlas (UMAP and PC1 against PC2); and the
# interactive 3-D page of the atlas alone, without samples of your own (figures/atlas_view.html). The batch structure of
# the raw expression is the example ../atlas_lab_strain_LB_variation.
#   conda activate ecoli_atlas; bash run.sh            (MODELS=<bundle> bash run.sh for another bundle)
#                               bash run.sh view       # only the page figures/atlas_view.html again
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
view_page() {
  # study text, time courses and regulons are added when their tables are there
  local V=(--models "$MODELS" --metadata $DATA/metadata_v2.tsv --counts $DATA/atlas_v2_counts.tsv --qc $DATA/sample_qc.tsv)
  [ -f $DATA/metadata_v2_studies.tsv ] && V+=(--studies $DATA/metadata_v2_studies.tsv)
  [ -f $DATA/metadata_v2_sample_text.tsv ] && V+=(--sample-text $DATA/metadata_v2_sample_text.tsv)
  [ -f $DATA/time_courses.tsv ] && V+=(--time-series $DATA/time_courses.tsv)
  [ -f $DATA/modules/modules.tsv ] && V+=(--modules $DATA/modules/modules.tsv)     # ecoli_atlas download modules
  mkdir -p figures
  $ROOT/bin/ecoli_atlas view "${V[@]}" --out figures/atlas_view.html
}
if [ "${1:-}" = view ]; then view_page; exit 0; fi
T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
   --qc $DATA/sample_qc.tsv
   --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
$ROOT/bin/ecoli_atlas figures $T --models "$MODELS" --out figures --strict --threads 16 \
  --only split_balance,corpus_composition,head_test_eval,head_scores,head_gene_correlates,study_leakage,threshold_curves,atlas_umap,atlas_pca
view_page
