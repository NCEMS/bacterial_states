# Example: growth to long-term starvation (GEO GSE67402)

> **Status (2026-12-17).** The folders and file names here follow the new layout: everything inGEST writes is in
> `ingest/` (its `results/`, the reads in `sra/`, logs), everything the atlas commands write is in `atlas/`, every file
> named after its step (`INGEST_OUT=`, `ATLAS_OUT=` and `MODELS=` pick other folders or another bundle). The inGEST
> results do not depend on the model; the atlas numbers are from runs on the model bundle before 2026-12-17 and are
> replaced when the example is rerun on the current one.

From GEO accessions to counts and to a growth-phase call for every sample, with every command and
what came out of it.

**Data.** *E. coli* B REL606 in glucose-limited minimal medium (DM25), sampled at 3, 4, 5, 6, 8,
24, 48, 168 and 336 hours, three biological replicates of rRNA-depleted RNA (Houser et al. 2015,
PLoS Comput Biol 11:e1004400). The study also sequenced replicate 3 a second time without rRNA
depletion; those nine libraries are not part of this example (see *Choices* below). GSE67402 is
held out of the atlas model's training (a forced TEST study), so everything the model says about
these samples is out of sample.

**Files here.** `config.yaml` (the inGEST run configuration) and `samples.csv` (time and replicate
per sample) are tracked. Everything the commands below write (`ingest/sra/`, `ingest/results/`, `ingest/checkpoints/`,
`ingest/benchmarks/`, `atlas/`, logs) stays in this folder and is ignored by git.

The numbers below are from the inGEST run of 2026-11-22 and the atlas step of 2026-12-06 with the current model
(`outputs/models`); the figures of section 3 were drawn again on 2026-12-13 (the same scores). `run.sh ingest` and `run.sh atlas` run the commands of sections 1-4.

## 1. inGEST: reads to counts

```bash
cd examples/ingest_atlas_GSE67402_growth_starvation_time_course
conda activate ecoli_ingest
ecoli_ingest check                 # tools, resources, accessions -> runs and files to download
ecoli_ingest run --cores 44
```

Samples are listed by GSM accession in `config.yaml`; the workflow resolves them to SRA runs,
fetches the reads into `ingest/sra/` (sra-tools, with the ENA files as the backup), merges the runs of a
sample, and goes through fastp, `vg giraffe`, the strandedness call, featureCounts, the QC record,
DESeq2 and MultiQC. The 36 libraries of the study took 1 h 55 min on 44 cores, downloads included.

| Look at | What it tells you |
|---|---|
| `ingest/results/multiqc_report.html` | all QC in one report |
| `ingest/checkpoints/qc_failures.json` | samples stopped by a QC gate (`t005h_rep1`, see below) |
| `ingest/results/strandedness.tsv` | every library is forward-stranded (0.97-0.99 of reads on the sense strand) |
| `ingest/results/all_samples_raw_counts.txt` | feature x sample counts (26 samples) |
| `ingest/results/<sample>/qc/<sample>.qc.json` | the QC record of a sample (read lengths, fragment sizes, GC bias, DNA estimate, ...) |
| `ingest/results/deseq2/pca_plot.png`, `t003h_vs_t*_deseq_results.tsv` | PCA and one table per contrast |

**DESeq2**, every later time point against 3 h (padj < 0.05 and at least two-fold): 0, 5 and 33
genes at 4, 5 and 6 h, then 1,129 at 8 h, 1,972 at 24 h, 1,906 at 48 h, 2,365 at 168 h and 2,035
at 336 h. The culture changes little during growth and switches between 6 and 8 hours.

## Choices made for this study

- **Read filter.** These libraries hold many very short inserts: after adapter trimming the median
  read is about 35 of 101 bp and the median sample keeps 75 % of its reads (the default gate,
  `fastp_min_kept_percentage: 75`, would stop half of them). The gate is set to **30**, which stops
  one sample, `t005h_rep1` (25 % kept). That library is unlike anything in the atlas: median insert
  27 bp and trimmed read 18 bp (shorter than in any atlas sample), 17 % of its reads align, and its
  GC bias has the opposite sign to its replicates'. Its expression matches the other exponential
  samples, but the atlas model calls it stationary, so it is a technical failure, not biology.
- **No total-RNA libraries.** The nine replicate-3 libraries made without rRNA depletion are left
  out of `config.yaml`: about 95 % of their reads are rRNA, which leaves them with about 100,000
  reads on genes, far below the 200,000 the atlas requires of its own samples, and the model calls
  even their exponential samples stationary.
- **Centrifuge is off** (`centrifuge: false`) to keep the run short; the species gate then does not
  apply. Set it to `true` to screen the reads.

## 2. Ecoli_ATLAS: counts to a growth-phase call

```bash
conda activate ecoli_atlas
M=../../outputs/models                       # the atlas model bundle
ecoli_atlas embed --ingest-results ingest --models $M --fill-missing-gc study --seeds --out atlas --prefix embed_
```

`embed` reads the counts, antisense counts and QC records of the run directory and writes, per
sample, the embedding (`atlas/embed_embedding.tsv`: phase, medium and lab-strain scores and the 24-d
residual), the three calls (`atlas/embed_predictions.tsv`) and the sample table (`atlas/embed_samples.tsv`).
With `--seeds` it also embeds the samples with each of the bundle's eight seed models (`atlas/embed_seeds/seed_<n>/`)
and writes `atlas/embed_predictions_seeds.tsv`: for every call the median, minimum and maximum probability over the seeds
and the number of seeds that make it (`p_stationary_n_called`, ...). It printed two warnings, both worth reading:

- **`--fill-missing-gc study`.** Four libraries (`t024h_rep1`, `t024h_rep3`, `t048h_rep1`,
  `t048h_rep3`, 21,000-67,000 reads on CDS) are too shallow for the GC-bias fit of the QC record,
  and the model needs it. With the option they get the median GC slope and curvature of the other
  samples of the study (`gc_filled` in `samples.tsv`); without it `embed` refuses them.
- **Low depth.** Seven samples have fewer than 200,000 reads on CDS features (`low_depth` in
  `samples.tsv`): `t008h_rep3`, the four above, `t048h_rep2` and `t168h_rep1`. They are outside the
  depths the model was trained on; their phase and lab-strain calls agree with their replicates here
  (the medium calls at 24 h do not), but read them with care.

**Growth phase.** Probability of stationary phase (`p_stationary` in `predictions.tsv`); `*` low
depth, `+` GC bias filled:

| Hours | rep1 | rep2 | rep3 |
|---|---|---|---|
| 3 | 0.61 | 0.00 | 0.00 |
| 4 | 0.00 | 0.00 | 0.00 |
| 5 | (stopped by QC) | 0.00 | 0.00 |
| 6 | 0.00 | 0.00 | 0.00 |
| 8 | 0.99 | 0.98 | 1.00 * |
| 24 | 1.00 *+ | 1.00 | 1.00 *+ |
| 48 | 1.00 *+ | 1.00 * | 1.00 *+ |
| 168 | 1.00 * | 1.00 | 1.00 |
| 336 | 0.99 | 1.00 | 1.00 |

Every sample from 8 h on is called stationary, and 10 of the 11 samples from 3 to 6 h exponential; the model places
the switch between 6 and 8 hours, as DESeq2 does, although the GEO text labels the 8 h samples mid-exponential. The
exception is `t003h_rep1` (0.61, called stationary). It is seed-dependent: the
bundle's model is the seed chosen on out-of-fold scores (seed 1), and over the eight seeds (`predictions_seeds.tsv`)
`t003h_rep1` is called stationary by 1, every other 3-6 h sample by none; from 8 h on every
sample is called stationary by all eight seeds. The phase score (`z1` in `embedding.tsv`) tells
the same: -0.04 to 0.52 for the growing samples, -1.16 for `t003h_rep1`, and -2.44 to -1.62 from 8 h on.

**Medium and strain.** All 26 samples are called lab strain (REL606 is a lab strain). The medium
call is minimal through 8 h and moves to rich with starvation: the 24 h samples sit on the boundary
(`p_minimal` 0.47-0.52) and all samples from 48 h on are called rich (0.00-0.29 at 48 h, below 0.003 after). This follows the time spent starving, not the entry into
stationary phase (the 8 h samples are still clearly minimal), and it is not caused by depth or by
the filled GC bias: the deep one-week libraries stay rich when thinned to 50,000 reads or given the
study-median GC. The atlas has no minimal-medium samples starved for days; in long starvation the
biosynthetic genes that mark minimal medium shut down, and the cells may also live on what dead
cells release.

## 3. Both dimensions along the time course

`ecoli_atlas axes` places samples on ordered dimensions of the embedding. With `--query` it scores
the new samples on dimensions fitted on the atlas; `--exclude-study GSE67402` leaves the study's own
atlas samples out of the fits, so the dimensions have seen nothing of it:

```bash
ecoli_atlas axes --models $M --metadata ../../atlas_data/metadata_v2.tsv \
    --query atlas --query-study GSE67402 --exclude-study GSE67402 \
    --axis phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary \
    --holdout lag --holdout late_stationary --holdout long_term_stationary \
    --axis medium:medium_class:complex,defined_rich,minimal_plus_hydrolysate,defined_minimal \
    --where treated=false --where standard_rnaseq=true --series samples.csv:replicate:time_h --seeds --out atlas --prefix axis_
```

Each dimension is scaled so that its first fitted category of the atlas has median 0 and its last
median 1: growth phase from mid exponential (0) to stationary (1), medium from complex (0) to
defined minimal (1). With `--seeds` every axis is also fitted on the embedding of each of the eight seeds, the same
way and on the same scale; the score tables get `ordinal_seed_median` / `_min` / `_max`, `axis_<name>_seed_scores.tsv`
has every seed's score, and the series figures draw each seed's score as a small dot beside the sample. The table
gives the range over the replicates of the bundle's model (seed 1) and of the median over the seeds:

| Hours | Growth phase, seed 1 | Growth phase, seed median | Medium, seed 1 | Medium, seed median |
|---|---|---|---|---|
| 3-6 | 0.12-0.61 | 0.10-0.26 | 0.67-0.96 | 0.69-1.05 |
| 8 | 0.68-0.78 | 0.64-0.70 | 0.62-0.85 | 0.58-0.89 |
| 24 | 0.86-0.87 | 0.84-0.85 | 0.31-0.41 | 0.35-0.48 |
| 48 | 0.81-0.89 | 0.83-0.90 | 0.26-0.40 | 0.22-0.36 |
| 168 | 0.81-0.90 | 0.84-0.89 | 0.27-0.32 | 0.25-0.30 |
| 336 | 0.74-0.87 | 0.81-0.91 | 0.29-0.39 | 0.30-0.39 |

| Look at | What it shows |
|---|---|
| `atlas/axis_fig_axes_phase_by_medium.png` | the atlas on both dimensions, coloured by growth phase (left) and by medium class (right); the 26 samples on top, joined in time order per replicate and shaded by time, white at 3 h to black at two weeks (the bar beside each panel) |
| `atlas/axis_fig_axis_phase_distributions.png`, `fig_axis_medium_distributions.png` | the score of every atlas sample by category (grey: training samples; black: samples the model was not fitted on; red bar: the median) |
| `atlas/axis_fig_axis_phase_series.png`, `fig_axis_medium_series.png` | each dimension against time (the time points as categories, the replicates side by side, one colour each), each seed's score as a small dot |
| `atlas/axis_*_scores.tsv` | the scores of every sample (`role` = query for the new ones), with the median, min and max over the seeds |
| `atlas/axis_*_seed_scores.tsv` | every seed's score of every sample |
| `atlas/axis_fig_heads_series.png` | the three calls (probabilities from `atlas/embed_predictions.tsv`, 0-1) against time, the replicates side by side at each time point, each seed's call as a small dot |
| `atlas/axis_fig_heads_seed_votes.png` | how many of the eight seeds make each call: one bar per sample, red = share of seeds calling stationary / minimal / lab, blue = the rest |
| `atlas/axis_fig_heads_phase_by_medium.png` | P(stationary) against P(minimal): the atlas (GSE67402 left out) coloured by its labels, the 26 samples on top, shaded by time as in the first map |

The samples start among the atlas's exponential samples in minimal media, move up the growth-phase dimension between
6 and 8 h and further over the first day, and move down the medium dimension between 8 and 24 h, where they stay: the
long-starved cells look much less minimal than growing ones (with seed 1, 0.29-0.39 at two weeks, close to the atlas's
defined rich media at 0.23; defined minimal 0.94, complex 0.01).

**How far they go depends on the seed.** On the growth-phase dimension seven of the eight seeds put the samples of
48 h and later below the atlas's stationary median of 1 (medians over these samples 0.83-0.93, seed 1 0.84), seed 4
puts them at 1.04, and the seed median is 0.81-0.91. So the plateau below 1 is a property of the samples, not of
one seed. On the medium dimension the seeds put the growing samples at 0.66-1.21 (medians per time
point; seed 1 0.77-0.92), and the drop with starvation is clear in every seed but seed 5
(two weeks: 0.16-0.54 for the others, 0.68 for seed 5). The range over the seeds of one sample is 0.12-0.56 on the
growth-phase dimension and 0.28-0.74 on the medium dimension.

**The calls on their 0-1 scale.** `axes` also draws the calls of section 2 (`fig_heads_series`,
`fig_heads_phase_by_medium`) when `--query` is an `embed` folder with its `predictions.tsv`. They are the
probabilities the heads give, not dimensions fitted on ordered categories:

| Hours | P(stationary) | P(minimal) |
|---|---|---|
| 3-6 | 0.00 (`t003h_rep1` 0.61) | 1.00 |
| 8 | 0.98-1.00 | 1.00 |
| 24 | 1.00 | 0.47-0.52 |
| 48 | 1.00 | 0.00-0.29 |
| 168 | 1.00 | 0.00 |
| 336 | 0.99-1.00 | 0.00 |

Both calls saturate at most time points, and so do most seeds (the small dots of `fig_heads_series`): the spread is in the number of seeds
on each side of 0.5 more than in the probabilities. Every sample from 8 h on has P(stationary) 0.98 or more, so the probabilities do not show the further
movement over the first day that the phase dimension shows (seed median 0.64-0.70 at 8 h to 0.84-0.85 at 24 h). The medium
call stays at 1.00 through 8 h, is on the boundary at 24 h and rich from 48 h (the one-week and two-week
samples by 7 of 8 seeds), as the medium dimension moves down between 8 and 24 h. The atlas
looks the same on this map: almost all of its samples sit in the four corners. Use the calls for the class and the
dimensions for how far a sample has gone.

## 4. The time course in the atlas, as a page

`run.sh atlas` ends by writing `atlas/view_atlas.html` (`run.sh view` writes it alone): one HTML file with a 3-D map of
the atlas and the samples of this run in it. `--overlay-metadata samples.csv --overlay-series replicate:time_h` joins
the samples of each replicate by a line in the order of their time points, so the three cultures can be followed
through the map; in the "Your samples" tab, "colour by time h" colours them by time point. The sample panel shows how
many of the 8 seeds make each call (`embed --seeds` wrote them), e.g. 1/8 for the stationary call of `t003h_rep1`. See
section 3 of [ingest_atlas_GSE147611_greAB_deletion](../ingest_atlas_GSE147611_greAB_deletion/README.md) for what the page offers.

## Not covered here

Training the model, the paper figures and the case studies work on the atlas training data, not on
new samples: see the [Ecoli_ATLAS README](../../ecoli_atlas/README.md).
