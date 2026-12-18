#!/bin/bash
# Heat shock against the unheated culture as a dimension of the embedding, fitted on four studies that have a strain
# after a short exposure to 42-48 C and the same strain unheated (`ecoli_atlas axes`: one direction through all the
# samples, every study the same weight, each study scored by a fit without it), and checked against the same axis
# fitted within studies (`--within-study --equal-studies`, files axis_within_*). Then, for the axis:
#   drivers    the genes the model uses to place a sample on it (attribution): over the whole axis and study by study
#   responses  how the expression of every gene changes with the heat shock within the studies (the data alone)
# Overview pictures show every pair's samples on the axis and the score against the length of the exposure.
#   conda activate ecoli_atlas
#   bash run.sh                      # every step (drivers and responses load the atlas counts: 5 GB of memory)
#   bash run.sh axes | overview | drivers | responses | compare
#   MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}                 # every file of this example, each named after its step
EA=$ROOT/bin/ecoli_atlas
mkdir -p "$OUT"

axes() {
  # the atlas metadata with the columns `heat` (heat / control) and `heat_pair`: the matched pairs of scripts/heat_levels.py
  python3 scripts/heat_levels.py $DATA/metadata_v2.tsv "$OUT/axis_metadata_heat.tsv" $DATA/sample_qc.tsv
  # four studies, four folds: every study is scored by an axis fitted on the other three
  A="--models $MODELS --metadata $OUT/axis_metadata_heat.tsv --axis heat:heat:control,heat --folds 4 --seeds --out $OUT"
  $EA axes $A --prefix axis_                                           # the axis of this example
  $EA axes $A --within-study --equal-studies --prefix axis_within_     # the check: does a within-study fit find the same?
}

overview() {
  # pictures and tables (overview_*): every pair's samples on the axis and the score against the minutes of exposure
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/overview.py "$OUT" "$OUT" "$OUT/axis_metadata_heat.tsv"
}

T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
   --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
   --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
# curated modules (regulons, iModulons, KEGG) when their table is there: `ecoli_atlas download modules` makes it
MOD=$DATA/modules/modules.tsv
if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else MODULES=""; echo "no $MOD (ecoli_atlas download modules): no module tables" >&2; fi
# the lowest and the highest fitted category of an axis, as low:high
contrast() { python3 -c "import json,sys; s=json.load(open(sys.argv[1])); f=[c for c in s['categories'] if c not in s.get('holdout', [])]; print(f[0] + ':' + f[-1])" "$1"; }

drivers() {
  # the genes the model uses to place a sample on the axis, two ways:
  #   drivers_whole_*      the whole axis: its lowest against its highest fitted category, over all their samples
  #   drivers_by_study_*   within the studies that hold two or more categories: each study from its own mean profile,
  #                        every study on one scale, with every study's values
  S=$OUT/axis_heat_summary.json
  $EA drivers $T --models "$MODELS" --axis $S --contrast "$(contrast $S)" $MODULES --out "$OUT" --prefix drivers_whole_ --formats pdf,png
  $EA drivers $T --models "$MODELS" --axis $S --within-study --by-study $MODULES --out "$OUT" --prefix drivers_by_study_ --formats pdf,png
}

responses() {
  # how the expression of every gene changes along the axis within the studies (responses_*): the data alone, with the
  # attribution of the drivers by study beside it and the modules scored with the direction of their members
  $EA responses $T --models "$MODELS" --axis $OUT/axis_heat_summary.json --drivers "$OUT" --drivers-prefix drivers_by_study_ \
      $MODULES --out "$OUT" --prefix responses_ --formats pdf,png
}

compare() {
  # the axis study by study, and how alike the fit over all samples and the within-study fit are (compare_*)
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/compare_fits.py "$OUT" "$OUT" "$MODELS"
}

case "${1:-all}" in
  all) axes; overview; drivers; responses; compare ;;
  axes|overview|drivers|responses|compare) "$1" ;;
  *) echo "usage: bash run.sh [axes|overview|drivers|responses|compare]" >&2; exit 2 ;;
esac
