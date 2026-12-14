#!/bin/bash
# csrA mutants against their wild type in three studies of the atlas (GSE107833, GSE102381, GSE103415; all three are
# training studies of the model): a csrA dimension of the embedding fitted within studies, each study scored by the fit of the other two; the
# genes that move it within the studies; the atlas neighbours of each genotype; and one HTML page with an interactive
# 3-D map of the atlas that shows the three studies by genotype. samples.csv names the samples and the two groups
# compared in each study (column `csrA`).
#   conda activate ecoli_atlas
#   bash run.sh            # every step, about 10 minutes (the drivers step loads the atlas counts: 5 GB of memory)
#   bash run.sh axis | drivers | shared | neighbors | view
#   conda activate ecoli_ingest; bash run.sh deseq     # DESeq2 on every study alone -> deseq/, read by `shared`
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
EA=$ROOT/bin/ecoli_atlas
STUDIES="GSE107833 GSE102381 GSE103415"

axis() {
  # the atlas metadata with the column `csrA` (wild_type / csrA_mutant for the compared samples of samples.csv)
  python3 scripts/csrA_levels.py $DATA/metadata_v2.tsv samples.csv metadata_csrA.tsv
  # fitted within studies (each study centred on itself, so that what differs between the three studies does not enter
  # the direction); three studies, three folds: every study is scored by the axis fitted on the other two. A score is
  # relative to the study's own wild type (0), in units of the csrA effect in the studies the axis was fitted on (1).
  # The other genotypes of GSE107833 and the rifampicin samples of GSE102381 are scored the same way, never fitted.
  # --equal-studies: every study counts the same in the fit, whatever the size of its csrA effect
  $EA axes --models "$MODELS" --metadata metadata_csrA.tsv --axis csrA:csrA:wild_type,csrA_mutant --within-study --equal-studies --folds 3 --seeds --out axes
  # the score of every genotype of the three studies (axes/axis_csrA_groups.tsv, fig_axis_csrA_groups)
  python3 scripts/axis_groups.py axes samples.csv
  # is the direction specific to csrA? every other mutant of the atlas with reference samples of its own study, on
  # the same axis (axes/axis_csrA_other_contrasts.tsv)
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/other_contrasts.py "$MODELS" $DATA/metadata_v2.tsv axes samples.csv
}

drivers() {
  # the genes that move the axis within the studies: each study starts from its own mean profile and the attributions
  # are regressed on wild type (0) against mutant (1), so that what differs between the three studies does not enter
  # --by-study: every study's values are divided by its own step on the axis, so that the three count the same, and
  # the tables get every study's values and `shared` (the smallest of them when all have the same sign)
  T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
     --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
     --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
  # curated modules (regulons, iModulons, KEGG) when their table is there: `ecoli_atlas download modules` makes it
  MOD=$DATA/modules/modules.tsv
  if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else MODULES=""; echo "no $MOD (ecoli_atlas download modules): drivers without modules" >&2; fi
  $EA drivers $T --models "$MODELS" --axis axes/axis_csrA_summary.json --within-study --by-study --gsea $MODULES --out drivers --formats pdf,png
}

deseq() {
  # DESeq2 of mutant against wild type in every study alone (deseq/), for the column that says in how many studies a
  # gene changes; needs R with DESeq2: the ecoli_ingest environment
  command -v Rscript >/dev/null || { echo "run.sh deseq: Rscript not on PATH (conda activate ecoli_ingest)" >&2; exit 1; }
  python3 scripts/deseq_inputs.py $DATA/atlas_v2_counts.tsv samples.csv deseq
  Rscript scripts/run_deseq.R deseq
}

shared() {
  # what the studies share and what one has alone: drivers/units_shared.tsv, units_one_study.tsv and, with deseq/,
  # genes_deseq.tsv and drivers_by_deseq.tsv
  python3 scripts/shared_drivers.py drivers deseq
}

neighbors() {
  # the nearest atlas samples of other studies, per study (neighbors/) ...
  $EA neighbors $STUDIES --models "$MODELS" --metadata $DATA/metadata_v2.tsv --out neighbors
  # ... and pooled per genotype: each study as an `embed` output, compared with the atlas without that study (the other
  # two csrA studies stay in, so a mutant can find the mutants of another study)
  for g in $STUDIES; do
    $EA extract $g --models "$MODELS" --seeds --out atlas/$g
    $EA compare --embeddings atlas/$g --models "$MODELS" --atlas-metadata $DATA/metadata_v2.tsv --exclude-study $g \
      --metadata samples.csv --group-by genotype --out atlas/$g/compared
  done
}

view() {
  # one HTML page (open atlas_view.html in a web browser): the Example menu holds the three studies together and one
  # by one, coloured by the perturbed genes
  $EA view --models "$MODELS" --metadata $DATA/metadata_v2.tsv --studies $DATA/metadata_v2_studies.tsv \
    --sample-text $DATA/metadata_v2_sample_text.tsv --counts $DATA/atlas_v2_counts.tsv --qc $DATA/sample_qc.tsv \
    --time-series $DATA/time_courses.tsv --presets scripts/presets.json --title "csrA mutants in the E. coli atlas" \
    --out atlas_view.html
}

case "${1:-all}" in
  all) axis; drivers; shared; neighbors; view ;;
  axis|drivers|deseq|shared|neighbors|view) "$1" ;;
  *) echo "usage: bash run.sh [axis|drivers|deseq|shared|neighbors|view]" >&2; exit 2 ;;
esac
