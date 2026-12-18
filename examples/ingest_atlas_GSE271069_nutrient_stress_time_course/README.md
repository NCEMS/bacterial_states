# Example: nutrient stress time course in two media (GEO GSE271069)

> **Status (2026-12-17).** The folders and file names here follow the new layout: everything inGEST writes is in
> `ingest/` (its `results/`, the reads in `sra/`, logs), everything the atlas commands write is in `atlas/`, every file
> named after its step (`INGEST_OUT=`, `ATLAS_OUT=` and `MODELS=` pick other folders or another bundle). The inGEST
> results do not depend on the model; the atlas numbers are from runs on the model bundle before 2026-12-17 and are
> replaced when the example is rerun on the current one.

A second worked example from reads, shorter than
[GSE67402](../ingest_atlas_GSE67402_growth_starvation_time_course/README.md), which explains each command and
output file. Here the design has two factors (medium and time point), the strain is the one most of
the atlas was built from, and the libraries are clean.

**Data.** *E. coli* K-12 MG1655 grown through exponential and stationary phase in minimal medium
with glucose (`GLU`: time points L, S1, S2) or casamino acids (`CAS`: P1, P2, P3, S1, S2) as the
carbon source, two replicates each: 16 paired-end, reverse-stranded RNA-seq libraries (25 GB of
FASTQ). The GEO series also holds ChIP-seq and IPOD libraries, which are not listed in
`config.yaml`. From "Multiscale regulation of nutrient stress responses in *Escherichia coli* from
chromatin structure to small regulatory RNAs". The study is a forced TEST study of the atlas model:
the model is not fitted on it. `samples.csv` gives medium, time point, replicate, `condition`
(medium_timepoint) and `order` (GLU 1-3, CAS 4-8) per sample.

**Files here.** `config.yaml` and `samples.csv` are tracked. Everything the commands below write
(`ingest/sra/`, `ingest/results/`, `ingest/checkpoints/`, `atlas/`, logs) stays in this folder and is ignored by git.

The numbers below are from the inGEST run of 2026-11-23 (from the reads) and the atlas step of 2026-12-13 with the
current model (`outputs/models`).

`run.sh ingest` (in the `ecoli_ingest` environment) and then `run.sh atlas` (in `ecoli_atlas`) run the commands below.

## 1. inGEST

```bash
cd examples/ingest_atlas_GSE271069_nutrient_stress_time_course
conda activate ecoli_ingest
ecoli_ingest check                 # 16 accessions -> 16 runs, 32 files, 24.83 GB
ecoli_ingest run --cores 96 --max-downloads 6
```

The run took 3 h 36 min on 32 cores of a shared node, downloads and Centrifuge included (Centrifuge is on in this
`config.yaml` and was the longest step). Every library passed QC (`ingest/checkpoints/qc_failures.json` is empty), passed the
species check (Centrifuge), is reverse-stranded (`ingest/results/strandedness.tsv`) and was counted: 12-30 million read pairs
on features per library.

**DESeq2** (`ingest/results/deseq2/`, padj < 0.05 and at least two-fold):

| Contrast | Genes | Higher in the second |
|---|---|---|
| GLU_L vs GLU_S1 | 465 | 229 |
| GLU_L vs GLU_S2 | 2,493 | 1,169 |
| CAS_P1 vs CAS_P2 | 802 | 488 |
| CAS_P1 vs CAS_P3 | 975 | 525 |
| CAS_P1 vs CAS_S1 | 2,199 | 1,074 |
| CAS_P1 vs CAS_S2 | 2,295 | 1,128 |
| GLU_L vs CAS_P1 | 880 | 403 |
| GLU_S2 vs CAS_S2 | 1,307 | 767 |

## 2. Ecoli_ATLAS

```bash
conda activate ecoli_atlas
M=../../outputs/models
ecoli_atlas embed   --ingest-results ingest --models $M --seeds --out atlas --prefix embed_
ecoli_atlas compare --embeddings atlas --models $M --out atlas --prefix compare_ \
    --atlas-metadata ../../atlas_data/metadata_v2.tsv --exclude-study GSE271069 \
    --metadata samples.csv --group-by condition --order-by order
ecoli_atlas axes --models $M --metadata ../../atlas_data/metadata_v2.tsv \
    --query atlas --query-study GSE271069 --exclude-study GSE271069 \
    --axis phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary \
    --holdout lag --holdout late_stationary --holdout long_term_stationary \
    --axis medium:medium_class:complex,defined_rich,minimal_plus_hydrolysate,defined_minimal \
    --where treated=false --where standard_rnaseq=true --series samples.csv:replicate:order:medium --series-labels timepoint --seeds --out atlas --prefix axis_
```

`embed` printed no warnings: 4.4-26.7 million reads on CDS features, genomic DNA at most 1.1%, every GC fit present.
With `--seeds` it also writes the calls of each of the model's eight seeds (`predictions_seeds.tsv`). `--exclude-study
GSE271069` leaves the study's own atlas samples (a TEST study, projected, not fitted) out of the neighbours and out of
the fit of the two dimensions. `axes` places the samples on the atlas's growth-phase and medium dimensions (mid
exponential about 0.15 and stationary 1.1; complex 0 and defined minimal 1), one line per replicate along the time
points (`order` of `samples.csv`, labelled with its `timepoint` column by `--series-labels`), with the figures
of the [GSE67402 example](../ingest_atlas_GSE67402_growth_starvation_time_course/README.md): `fig_heads_seed_votes`,
`fig_heads_series`, `fig_axis_phase_series`, `fig_axis_medium_series` and the two maps `fig_heads_phase_by_medium`
and `fig_axes_phase_by_medium`.

**Calls and dimensions** (run 2026-12-13; both replicates; seeds = how many of the eight make the call) against the
curated labels of the study, which were inferred from the GEO text and the time-point names, not stated:

| Condition | Curated phase | Seeds calling stationary | Phase dimension | Curated medium | Seeds calling minimal | Medium dimension |
|---|---|---|---|---|---|---|
| GLU_L | mid exponential | 0, 0 | 0.08, 0.08 | defined minimal | 8, 8 | 1.63, 1.52 |
| GLU_S1 | stationary | 0, 0 | 0.11, 0.12 | defined minimal | 8, 8 | 1.13, 1.08 |
| GLU_S2 | late stationary | 8, 8 | 0.84, 0.90 | defined minimal | 8, 8 | 0.78, 0.76 |
| CAS_P1 | (none) | 0, 0 | 0.03, 0.03 | minimal + casamino acids | 0, 0 | 0.35, 0.33 |
| CAS_P2 | mid exponential | 0, 0 | 0.06, 0.02 | minimal + casamino acids | 0, 0 | 0.22, 0.18 |
| CAS_P3 | transition | 0, 0 | 0.05, 0.09 | minimal + casamino acids | 1, 2 | 0.37, 0.44 |
| CAS_S1 | stationary | 4, 3 | 0.34, 0.32 | minimal + casamino acids | 8, 8 | 0.67, 0.75 |
| CAS_S2 | late stationary | 8, 8 | 0.84, 0.88 | minimal + casamino acids | 2, 7 | 0.15, 0.32 |

All 16 are called lab strain by all eight seeds. What the example shows:

- **A medium the call has no class for.** The medium call is trained on rich (complex broth) against minimal (salts
  and a carbon source). The glucose cultures are minimal for every seed throughout. The casamino-acid cultures are
  rich while they grow (amino acids supplied: no seed calls P1 or P2 minimal), minimal for all eight seeds at S1, and
  at S2 the seeds split (2 and 7 of 8 for the two replicates; the bundle calls both rich). The call follows what the
  cells are living on more than the recipe, and where it has no class the seeds disagree: read the votes, not one call.
  On the medium dimension the casamino-acid cultures lie between the complex and the defined-minimal samples of the
  atlas (0.2-0.4 while growing), which the two-class call cannot say.
- **The glucose cultures move on the medium dimension too**, from 1.6 at L to 0.8 at S2: the dimension is not
  independent of the growth state, so compare media at the same phase.
- **The phase call switches one time point later than the curated labels, in both media.** S1 is "stationary" by its
  name; no seed calls GLU_S1 stationary (dimension 0.11, the level of exponential samples), and CAS_S1 splits the
  seeds (4 and 3 of 8; 0.33, between exponential and transition). At S2 all eight seeds call both media stationary
  (0.84-0.90, the level of the atlas's late-stationary samples, 0.89). The curated labels come from the names of the
  time points, so this is as likely cells that had not yet changed state at S1 as a slow call; the example cannot
  tell which.

**Neighbours** (`atlas/compare_*`, with the study's own atlas samples left out): the glucose samples' neighbours are
minimal-medium samples throughout, exponential for L and S1 and stationary for S2 (60% of S2's neighbours from
GSE206047); the casamino-acid samples' neighbours are exponential for P1, P2 and P3 and stationary for S1 and, less
clearly, S2 (61% of the labelled ones), in minimal media for P1 and in rich media for the others (most from GSE161795
for P2, GSE111874 for P3, GSE224463 for S1, GSE206047 and GSE225096 for S2). `group_neighbors.tsv` lists them by study, strain, genotype and treatment.

**The samples in the atlas, as a page.** `run.sh atlas` ends by writing `atlas/view_atlas.html` (`run.sh view` writes it
alone): one HTML file with a 3-D map of the atlas and the 16 samples of this run in it, coloured by any column of
`samples.csv` (medium, time point, condition) in the "Your samples" tab. See section 3 of
[ingest_atlas_GSE147611_greAB_deletion](../ingest_atlas_GSE147611_greAB_deletion/README.md) for what the page offers.
