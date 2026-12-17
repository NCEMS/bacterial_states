#!/bin/bash
# Ordered categories as dimensions of the embedding (ecoli_atlas axes), for conditions the model has no call for: oxygen,
# carbon source (sugar against non-sugar), glycerol against the other carbon sources, and temperature, then the genes
# that move each axis (drivers --axis, all seeds) and their GO terms, and how the expression of every gene changes along
# each axis within the studies (responses --axis: the data alone). The first three axes use untreated samples of
# standard RNA-seq; temperature has its levels from scripts/temperature_levels.py and its drivers within studies. Every
# sample is scored by a model that has seen no sample of its study. Categories with too few studies to be fitted are
# held out and only scored.
#   conda activate ecoli_atlas; bash run.sh              # every step
#   bash run.sh axes | drivers | responses               # one step (drivers and responses load the atlas counts: 5 GB)
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
EA=$ROOT/bin/ecoli_atlas
ax() { $EA axes --models "$MODELS" --metadata $DATA/metadata_v2.tsv --where treated=false --where standard_rnaseq=true "$@"; }

fit_axes() {
# oxygen: aerobic against low oxygen, one level for anaerobic fermentation, anaerobic respiration and microaerobic
# growth (user, 2026-12-13: scored as held-out levels, the two small ones lay at the fermentation end, not between)
ax --axis oxygen:oxygen:aerobic,low_oxygen=microaerobic+anaerobic_respiration+anaerobic_fermentation --out axes/oxygen
# carbon source in defined minimal media: sugars against glycerol and organic acids (each sample keeps its own value);
# exponential samples only, so that the stated carbon source is the one the cells use (in stationary phase it is gone)
ax --axis carbon:carbon_source:sugar=glucose+other_sugar,non_sugar=glycerol+organic_acid \
     --where medium_class=defined_minimal --where growth_phase=early_exponential,mid_exponential --out axes/carbon
# glycerol against the other stated carbon sources, defined minimal media
ax --axis glycerol:carbon_source:non_glycerol=glucose+other_sugar+organic_acid,glycerol=glycerol \
     --where medium_class=defined_minimal --out axes/glycerol

# temperature: 20-30 C < 37 C < 42 C (20-30 C: grown there or shifted and adapted, one level by temperature; no
# colonies or biofilms at any level);
# 15 C (two studies, one of them most of it) and 44 C and above (one study) are held out and only scored, an
# extrapolation test at both ends. The levels are made by scripts/temperature_levels.py
python3 scripts/temperature_levels.py $DATA/metadata_v2.tsv metadata_temperature.tsv
$EA axes --models "$MODELS" --metadata metadata_temperature.tsv --axis temperature:temp_level:t15,t20_30,t37,t42,t44 \
     --holdout t15 --holdout t44 --out axes/temperature
}

T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
   --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
   --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
contrast() { python3 -c "import json,sys; s=json.load(open(sys.argv[1])); f=[c for c in s['categories'] if c not in s.get('holdout', [])]; print(f[0] + ':' + f[-1])" "$1"; }
# curated modules (regulons, iModulons, KEGG) when their table is there: `ecoli_atlas download modules` makes it
MOD=$DATA/modules/modules.tsv
if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else MODULES=""; echo "no $MOD (ecoli_atlas download modules): no module tables" >&2; fi

drivers() {
# the genes that move each axis between its first and last fitted category, averaged over the seeds of the bundle
for name in oxygen carbon glycerol; do
  summary=axes/$name/axis_${name}_summary.json
  $EA drivers $T --models "$MODELS" --axis $summary --contrast "$(contrast $summary)" --gsea $MODULES --out drivers/$name --formats pdf,png
done
# temperature: within studies (each study's samples against its own mean, per degree), since its levels are mostly
# different studies and a contrast of them would rank what differs between those studies
$EA drivers $T --models "$MODELS" --axis axes/temperature/axis_temperature_summary.json --within-study --within-x growth_temperature \
    --gsea $MODULES --out drivers/temperature --formats pdf,png
}

responses() {
# how the expression of every gene changes along each axis within the studies that hold two or more of its categories
# (responses/<axis>/): the data alone, no model run and no attribution; the modules with the direction of their members
for name in oxygen carbon glycerol; do
  $EA responses $T --models "$MODELS" --axis axes/$name/axis_${name}_summary.json $MODULES --out responses/$name --formats pdf,png \
    || echo "$name: no responses (no study with two categories of the axis?)" >&2
done
# temperature: per degree within the studies, as its drivers
$EA responses $T --models "$MODELS" --axis axes/temperature/axis_temperature_summary.json --within-x growth_temperature \
    $MODULES --out responses/temperature --formats pdf,png
}

case "${1:-all}" in
  all) fit_axes; drivers; responses ;;
  axes) fit_axes ;;
  drivers|responses) "$1" ;;
  *) echo "usage: bash run.sh [axes|drivers|responses]" >&2; exit 2 ;;
esac
