#!/bin/bash
# Figures of the training data and of the atlas model (ecoli_atlas figures): data composition, TEST evaluation, head
# scores, gene correlates, study leakage, thresholds, and maps of the whole atlas (a UMAP and three views of a 3-D UMAP); the genes
# that move each call (ecoli_atlas drivers, all seeds of the bundle), with their GO terms and curated modules; and the
# interactive 3-D page of the atlas alone, without samples of your own (atlas/view_atlas.html). The batch structure of
# the raw expression is the example ../atlas_lab_strain_exponential_LB_variation.
#   conda activate ecoli_atlas; bash run.sh
#   MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
#                               bash run.sh view       # only the page atlas/view_atlas.html again
#                               bash run.sh drivers    # only the drivers of the three calls again
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}                 # every file of this example: figures_*, drivers_<call>_*, view_atlas.html
view_page() {
  # study text, time courses and regulons are added when their tables are there
  local V=(--models "$MODELS" --metadata $DATA/metadata_v2.tsv --counts $DATA/atlas_v2_counts.tsv --qc $DATA/sample_qc.tsv)
  [ -f $DATA/metadata_v2_studies.tsv ] && V+=(--studies $DATA/metadata_v2_studies.tsv)
  [ -f $DATA/metadata_v2_sample_text.tsv ] && V+=(--sample-text $DATA/metadata_v2_sample_text.tsv)
  [ -f $DATA/time_courses.tsv ] && V+=(--time-series $DATA/time_courses.tsv)
  [ -f $DATA/modules/modules.tsv ] && V+=(--modules $DATA/modules/modules.tsv)     # ecoli_atlas download modules
  mkdir -p "$OUT"
  $ROOT/bin/ecoli_atlas view "${V[@]}" --out "$OUT/view_atlas.html"
}
head_drivers() {
  # the genes that move each call, averaged over the seeds; curated modules (regulons, iModulons, KEGG) when their table
  # is there (ecoli_atlas download modules)
  local MOD=$DATA/modules/modules.tsv MODULES=""
  if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else echo "no $MOD (ecoli_atlas download modules): drivers without modules" >&2; fi
  for head in phase medium lab_strain; do
    $ROOT/bin/ecoli_atlas drivers $T --time-series $DATA/time_courses.tsv --models "$MODELS" --head $head --gsea $MODULES \
      --out "$OUT" --prefix drivers_${head}_ --formats pdf,png
  done
}
if [ "${1:-}" = view ]; then view_page; exit 0; fi
T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
   --qc $DATA/sample_qc.tsv
   --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
if [ "${1:-}" = drivers ]; then head_drivers; exit 0; fi
# the reComBat reference bar of the study-leakage figure, where reComBat is installed
RECOMBAT=""; python3 -c "import reComBat" 2>/dev/null && RECOMBAT="--recombat"
$ROOT/bin/ecoli_atlas figures $T --models "$MODELS" --out "$OUT" --prefix figures_ --strict --threads 16 $RECOMBAT \
  --only split_balance,corpus_composition,head_test_eval,head_scores,head_gene_correlates,study_leakage,threshold_curves,atlas_umap,atlas_umap3d
head_drivers
view_page
