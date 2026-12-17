#!/bin/bash
# Heat shock against the unheated culture as a dimension of the embedding, fitted on four studies that have a strain
# after a short exposure to 42-48 C and the same strain unheated (the plain `ecoli_atlas axes`: one direction through
# all the samples), and checked against the same axis fitted within studies (`--within-study --equal-studies`). Then:
#   drivers    the genes the model uses to place a sample on it (`drivers --within-study --by-study`: attribution)
#   responses  how the expression of every gene changes with the heat shock within the studies (`responses`: the data alone)
# Overview pictures show every pair's samples on the axis and the score against the length of the exposure (overview/).
#   conda activate ecoli_atlas
#   bash run.sh            # every step, about 6 minutes (drivers and responses load the atlas counts: 5 GB of memory)
#   bash run.sh axes | overview | drivers | responses | compare
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
EA=$ROOT/bin/ecoli_atlas

axes() {
  # the atlas metadata with the columns `heat` (heat / control) and `heat_pair`: the matched pairs of scripts/heat_levels.py
  python3 scripts/heat_levels.py $DATA/metadata_v2.tsv metadata_heat.tsv $DATA/sample_qc.tsv
  # four studies, four folds: every study is scored by an axis fitted on the other three
  A="--models $MODELS --metadata metadata_heat.tsv --axis heat:heat:control,heat --folds 4 --seeds"
  $EA axes $A --out axes/between                                    # the axis of this example
  $EA axes $A --within-study --equal-studies --out axes/within      # the check: does a within-study fit find the same?
}

overview() {
  # pictures (overview/): every pair's control and heated samples on the axis, and score against the minutes of exposure
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/overview.py axes overview metadata_heat.tsv
}

TABLES() {
  T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
     --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
     --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
  # curated modules (regulons, iModulons, KEGG) when their table is there: `ecoli_atlas download modules` makes it
  MOD=$DATA/modules/modules.tsv
  if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else MODULES=""; echo "no $MOD (ecoli_atlas download modules): no module tables" >&2; fi
}

drivers() {
  # the genes the model uses to place a sample on the axis (drivers/): attribution within the studies (each study from
  # its own mean profile, control 0 against heat 1), every study on one scale, with every study's values
  TABLES
  $EA drivers $T --models "$MODELS" --axis axes/between/axis_heat_summary.json --within-study --by-study $MODULES \
      --out drivers --formats pdf,png
}

responses() {
  # how the expression of every gene changes from control to heat within the studies (responses/): the data alone, with
  # the drivers' attribution beside it and the modules scored with the direction of their members
  TABLES
  $EA responses $T --models "$MODELS" --axis axes/between/axis_heat_summary.json --drivers drivers $MODULES \
      --out responses --formats pdf,png
}

compare() {
  # the axis study by study, and how alike the between-study and the within-study fit are (compare/)
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/compare_fits.py axes compare "$MODELS"
}

case "${1:-all}" in
  all) axes; overview; drivers; responses; compare ;;
  axes|overview|drivers|responses|compare) "$1" ;;
  *) echo "usage: bash run.sh [axes|overview|drivers|responses|compare]" >&2; exit 2 ;;
esac
