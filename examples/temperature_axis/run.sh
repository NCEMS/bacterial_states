#!/bin/bash
# Growth temperature as a dimension of the embedding (the model has no call for it): 20-30 C < 37 C < 42 C, with 15 C
# and 44 C and above held out and only scored (`ecoli_atlas axes`: every sample scored by a fit without its study),
# then the genes the model uses to place a sample on it (`drivers`) and how every gene changes along it (`responses`).
#   conda activate ecoli_atlas
#   bash run.sh                      # every step (drivers and responses load the atlas counts: 5 GB of memory)
#   bash run.sh axes | drivers | responses
#   MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}                 # every file of this example, each named after its step
EA=$ROOT/bin/ecoli_atlas
mkdir -p "$OUT"

axes() {
  # 20-30 C: grown there or shifted and adapted, one level by temperature; no colonies or biofilms at any level.
  # 15 C (two studies, one of them most of it) and 44 C and above (one study) are an extrapolation test at both ends.
  # The levels are made by scripts/temperature_levels.py (column temp_level)
  python3 scripts/temperature_levels.py $DATA/metadata_v2.tsv "$OUT/axis_metadata_temperature.tsv"
  $EA axes --models "$MODELS" --metadata "$OUT/axis_metadata_temperature.tsv" --axis temperature:temp_level:t15,t20_30,t37,t42,t44 \
       --holdout t15 --holdout t44 --out "$OUT" --prefix axis_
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
  #   drivers_whole_*      the whole axis: its lowest against its highest fitted category, over all their samples. The
  #                        two levels are mostly different studies, so this also ranks what differs between those studies
  #   drivers_by_study_*   within the studies that hold two or more categories: each study from its own mean profile,
  #                        every study on one scale, with every study's values
  S=$OUT/axis_temperature_summary.json
  $EA drivers $T --models "$MODELS" --axis $S --contrast "$(contrast $S)" --gsea $MODULES --out "$OUT" --prefix drivers_whole_ --formats pdf,png
  $EA drivers $T --models "$MODELS" --axis $S --within-study --by-study --gsea $MODULES --out "$OUT" --prefix drivers_by_study_ --formats pdf,png
}

responses() {
  # per level (20-30 C, 37 C, 42 C: the rank of the level within each study), as the drivers by study are.
  # how the expression of every gene changes along the axis within the studies (responses_*): the data alone, with the
  # attribution of the drivers by study beside it and the modules scored with the direction of their members
  $EA responses $T --models "$MODELS" --axis $OUT/axis_temperature_summary.json --drivers "$OUT" --drivers-prefix drivers_by_study_ \
      $MODULES --out "$OUT" --prefix responses_ --formats pdf,png
}

case "${1:-all}" in
  all) axes; drivers; responses ;;
  axes|drivers|responses) "$1" ;;
  *) echo "usage: bash run.sh [axes|drivers|responses]" >&2; exit 2 ;;
esac
