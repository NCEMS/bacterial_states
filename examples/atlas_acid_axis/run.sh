#!/bin/bash
# Acid against neutral as a dimension of the embedding, fitted in two ways on the same samples of eight studies that
# have acid-treated and untreated samples: between studies (the plain `ecoli_atlas axes`: one direction through all the
# samples) and within studies (`--within-study --equal-studies`: every study centred on itself and counting the same).
# Then the genes that move each axis within the studies, with what the studies share and what one has alone
# (`drivers --within-study --by-study`), and the two axes and their drivers side by side.
#   conda activate ecoli_atlas
#   bash run.sh            # every step, about 6 minutes (the drivers steps load the atlas counts: 5 GB of memory)
#   bash run.sh axes | drivers | compare
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
EA=$ROOT/bin/ecoli_atlas

axes() {
  # the atlas metadata with the column `acid` (acid / neutral, only in studies that have both)
  python3 scripts/acid_levels.py $DATA/metadata_v2.tsv metadata_acid.tsv $DATA/sample_qc.tsv
  # eight studies, eight folds: every study is scored by an axis fitted on the other seven
  A="--models $MODELS --metadata metadata_acid.tsv --axis acid:acid:neutral,acid --folds 8 --seeds"
  $EA axes $A --out axes/between
  $EA axes $A --within-study --equal-studies --out axes/within
}

drivers() {
  # the genes that move each axis within the studies (each study from its own mean profile, neutral 0 against acid 1),
  # every study on one scale, with every study's values and `shared`
  T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
     --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
     --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
  # curated modules (regulons, iModulons, KEGG) when their table is there: `ecoli_atlas download modules` makes it
  MOD=$DATA/modules/modules.tsv
  if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else MODULES=""; echo "no $MOD (ecoli_atlas download modules): drivers without modules" >&2; fi
  for fit in between within; do
    $EA drivers $T --models "$MODELS" --axis axes/$fit/axis_acid_summary.json --within-study --by-study --gsea $MODULES \
        --out drivers/$fit --formats pdf,png
  done
}

compare() {
  # the two axes study by study, and their drivers side by side (compare/)
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/compare_fits.py axes drivers compare "$MODELS"
}

case "${1:-all}" in
  all) axes; drivers; compare ;;
  axes|drivers|compare) "$1" ;;
  *) echo "usage: bash run.sh [axes|drivers|compare]" >&2; exit 2 ;;
esac
