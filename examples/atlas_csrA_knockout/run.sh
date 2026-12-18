#!/bin/bash
# csrA mutants against their wild type in three studies of the atlas (GSE107833, GSE102381, GSE103415; all three are
# training studies of the model): a csrA dimension of the embedding (`ecoli_atlas axes`: one direction through the
# compared samples, every study the same weight, each study scored by the fit of the other two); the genes the model
# uses to place a sample on it, over the whole axis and study by study; how every gene changes with the mutation within
# the studies; the atlas neighbours of each genotype; and one HTML page with an interactive 3-D map of the atlas that
# shows the three studies by genotype. samples.csv names the samples and the two groups compared in each study
# (column `csrA`).
#   conda activate ecoli_atlas
#   bash run.sh            # every step, about 15 minutes (drivers and responses load the atlas counts: 5 GB of memory)
#   bash run.sh axis | drivers | responses | shared | neighbors | view
#   conda activate ecoli_ingest; bash run.sh deseq     # DESeq2 on every study alone (R from that environment), read by `shared`
#   MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
set -euo pipefail
cd "$(dirname "$0")"
ROOT=../.. ; DATA=$ROOT/atlas_data
MODELS=${MODELS:-$ROOT/outputs/models}
OUT=${ATLAS_OUT:-atlas}                 # every file of this example, each named after its step
EA=$ROOT/bin/ecoli_atlas
STUDIES="GSE107833 GSE102381 GSE103415"
mkdir -p "$OUT"

axis() {
  # the atlas metadata with the column `csrA` (wild_type / csrA_mutant for the compared samples of samples.csv)
  python3 scripts/csrA_levels.py $DATA/metadata_v2.tsv samples.csv "$OUT/axis_metadata_csrA.tsv"
  # three studies, three folds: every study is scored by the axis fitted on the other two. The scores are on one scale
  # for all samples (0 and 1: the medians of the wild-type and the mutant samples fitted on); the studies lie at
  # different places on it, so a genotype is read against its own study's wild type (scripts/axis_groups.py).
  # The other genotypes of GSE107833 and the rifampicin samples of GSE102381 are scored the same way, never fitted.
  $EA axes --models "$MODELS" --metadata "$OUT/axis_metadata_csrA.tsv" --axis csrA:csrA:wild_type,csrA_mutant --folds 3 --seeds \
      --out "$OUT" --prefix axis_
  # the score of every genotype of the three studies (axis_csrA_groups.tsv, axis_csrA_by_study.tsv, axis_fig_axis_csrA_groups)
  python3 scripts/axis_groups.py "$OUT" samples.csv
  # is the direction specific to csrA? every other mutant of the atlas with reference samples of its own study, on
  # the same axis (axis_csrA_other_contrasts.tsv)
  PYTHONPATH=$ROOT/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH} python3 scripts/other_contrasts.py "$MODELS" $DATA/metadata_v2.tsv "$OUT" samples.csv
}

T="--counts $DATA/atlas_v2_counts.tsv --antisense $DATA/atlas_v2_antisense_counts.tsv --metadata $DATA/metadata_v2.tsv
   --qc $DATA/sample_qc.tsv --time-series $DATA/time_courses.tsv
   --features $ROOT/resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
# curated modules (regulons, iModulons, KEGG) when their table is there: `ecoli_atlas download modules` makes it
MOD=$DATA/modules/modules.tsv
if [ -f "$MOD" ]; then MODULES="--modules $MOD"; else MODULES=""; echo "no $MOD (ecoli_atlas download modules): no module tables" >&2; fi

drivers() {
  # the genes the model uses to place a sample on the axis, two ways:
  #   drivers_whole_*      the whole axis: wild type against mutant over all the compared samples
  #   drivers_by_study_*   within the studies: each study from its own mean profile, wild type (0) against mutant (1),
  #                        every study's values divided by its own step on the axis so that the three count the same,
  #                        with every study's values and `shared` (the smallest of them when all have the same sign)
  S=$OUT/axis_csrA_summary.json
  $EA drivers $T --models "$MODELS" --axis $S --contrast wild_type:csrA_mutant --gsea $MODULES --out "$OUT" --prefix drivers_whole_ --formats pdf,png
  $EA drivers $T --models "$MODELS" --axis $S --within-study --by-study --gsea $MODULES --out "$OUT" --prefix drivers_by_study_ --formats pdf,png
}

responses() {
  # how the expression of every gene changes from wild type to mutant within the studies (responses_*): the data alone,
  # with the attribution of the drivers by study beside it and the modules scored with the direction of their members
  $EA responses $T --models "$MODELS" --axis $OUT/axis_csrA_summary.json --drivers "$OUT" --drivers-prefix drivers_by_study_ \
      $MODULES --out "$OUT" --prefix responses_ --formats pdf,png
}

deseq() {
  # DESeq2 of mutant against wild type in every study alone (deseq_<study>.*), for the column that says in how many
  # studies a gene changes; needs R with DESeq2: the ecoli_ingest environment (inGEST itself is not run)
  command -v Rscript >/dev/null || { echo "run.sh deseq: Rscript not on PATH (conda activate ecoli_ingest)" >&2; exit 1; }
  python3 scripts/deseq_inputs.py $DATA/atlas_v2_counts.tsv samples.csv "$OUT"
  Rscript scripts/run_deseq.R "$OUT"
}

shared() {
  # what the studies share and what one has alone: shared_units.tsv, shared_units_one_study.tsv and, with the DESeq2
  # results, shared_genes_deseq.tsv and shared_drivers_by_deseq.tsv
  python3 scripts/shared_drivers.py "$OUT" "$OUT"
}

neighbors() {
  # the nearest atlas samples of other studies, per study (neighbors_*) ...
  $EA neighbors $STUDIES --models "$MODELS" --metadata $DATA/metadata_v2.tsv --out "$OUT" --prefix neighbors_
  # ... and pooled per genotype: each study as an `embed` output (extract_<study>_*), compared with the atlas without that
  # study (compare_<study>_*; the other two csrA studies stay in, so a mutant can find the mutants of another study)
  for g in $STUDIES; do
    $EA extract $g --models "$MODELS" --seeds --out "$OUT" --prefix extract_${g}_
    $EA compare --embeddings "$OUT/extract_${g}_embedding.tsv" --models "$MODELS" --atlas-metadata $DATA/metadata_v2.tsv --exclude-study $g \
      --metadata samples.csv --group-by genotype --out "$OUT" --prefix compare_${g}_
  done
}

view() {
  # one HTML page (open view_atlas.html in a web browser): the Example menu holds the three studies together and one
  # by one, coloured by the perturbed genes
  $EA view --models "$MODELS" --metadata $DATA/metadata_v2.tsv --studies $DATA/metadata_v2_studies.tsv \
    --sample-text $DATA/metadata_v2_sample_text.tsv --counts $DATA/atlas_v2_counts.tsv --qc $DATA/sample_qc.tsv \
    --time-series $DATA/time_courses.tsv --presets scripts/presets.json --title "csrA mutants in the E. coli atlas" \
    --out "$OUT/view_atlas.html"
}

case "${1:-all}" in
  all) axis; drivers; responses; shared; neighbors; view ;;
  axis|drivers|responses|deseq|shared|neighbors|view) "$1" ;;
  *) echo "usage: bash run.sh [axis|drivers|responses|deseq|shared|neighbors|view]" >&2; exit 2 ;;
esac
