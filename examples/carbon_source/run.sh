#!/bin/bash
# The quality of the carbon source as a dimension of the embedding (the model has no call for the carbon source): from
# cultures on a poor carbon source (0) to glucose cultures (1). Fitted on exponential cultures of wild-type or reference
# strains in defined minimal medium, untreated, standard RNA-seq, the poor level being acetate and pyruvate
# (scripts/carbon_common.py); every other carbon source, the other organic acids and the sugars included, is only
# scored (`ecoli_atlas axes`: every sample scored by a fit without its study). Then where every
# stated carbon source lies on the axis (`overview`), how alike the single compounds are, which is what the choice of the
# fitted ones rests on (`colinearity`), the genes the model uses (`drivers`) and how every gene changes (`responses`).
#   conda activate ecoli_atlas
#   bash run.sh                      # every step (drivers and responses load the atlas counts: 5 GB of memory)
#   bash run.sh axes | overview | colinearity | drivers | responses
#   MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}                 # every file of this example, each named after its step
EA=$ROOT/bin/ecoli_atlas
mkdir -p "$OUT"

axes() {
  # the compound of every culture is read from its record (column carbon_compound); carbon_quality is the fitted level.
  # Exponential samples only, so that the stated carbon source is the one the cells use (in stationary phase it is
  # gone); wild-type and reference strains only: a mutant among a study's glucose cultures (crp, cyaA) changes the
  # difference from glucose more than the carbon source does
  python3 scripts/carbon_levels.py $DATA/metadata_v2.tsv $DATA/metadata_v2_evidence.tsv "$OUT/axis_metadata_carbon.tsv"
  $EA axes --models "$MODELS" --metadata "$OUT/axis_metadata_carbon.tsv" --axis quality:carbon_quality:poor,glucose \
     --where treated=false --where standard_rnaseq=true --where genotype_class=wild_type,reference \
     --where medium_class=defined_minimal --where growth_phase=early_exponential,mid_exponential --seeds --out "$OUT" --prefix axis_
}

overview() {
  # every stated carbon source on the axis, fitted or only scored (overview_*)
  python3 scripts/overview.py "$OUT"
}

colinearity() {
  # how alike the carbon sources are: every single compound against the glucose cultures of its own study, in the
  # embedding (all seeds) and in the expression (colinearity_*: tables and heat maps)
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/carbon_colinearity.py --data $DATA --models "$MODELS" --atlas "$OUT"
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
  for name in quality; do
    S=$OUT/axis_${name}_summary.json
    $EA drivers $T --models "$MODELS" --axis $S --contrast "$(contrast $S)" --gsea $MODULES --out "$OUT" --prefix drivers_whole_ --formats pdf,png
    $EA drivers $T --models "$MODELS" --axis $S --within-study --by-study --gsea $MODULES --out "$OUT" --prefix drivers_by_study_ --formats pdf,png
  done
}

responses() {
  # how the expression of every gene changes along the axis within the studies (responses_*): the data alone, with the
  # attribution of the drivers by study beside it and the modules scored with the direction of their members
  for name in quality; do
    $EA responses $T --models "$MODELS" --axis $OUT/axis_${name}_summary.json --drivers "$OUT" --drivers-prefix drivers_by_study_ \
        $MODULES --out "$OUT" --prefix responses_ --formats pdf,png
  done
}

case "${1:-all}" in
  all) axes; overview; colinearity; drivers; responses ;;
  axes|overview|colinearity|drivers|responses) "$1" ;;
  *) echo "usage: bash run.sh [axes|overview|colinearity|drivers|responses]" >&2; exit 2 ;;
esac
