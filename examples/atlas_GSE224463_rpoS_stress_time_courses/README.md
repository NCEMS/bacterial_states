# Example: RpoS and three stress time courses, a study the model never saw (GSE224463)

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one.

**Question.** Does the growth-phase call follow the entry into stationary phase in a study withheld from the model,
does it need the stationary-phase sigma factor RpoS to do so, and do two other stresses that induce RpoS (cold, high
osmolarity) move the samples towards stationary phase?

**Data.** GEO GSE224463 ("The timing of transcription of RpoS-dependent genes varies across multiple stresses"):
*E. coli* K-12 BW27786, wild type and Δ*rpoS*, in LB, sampled along three time courses. The study found that RpoS
peaks about 50 minutes after a shift to high osmolarity but takes about 240 minutes after a shift to low temperature.

| Time course | Times (min) | Replicate series per genotype | Samples (wild type + Δ*rpoS*) |
|---|---|---|---|
| entry into stationary phase (`stationary_entry`) | 0-300 | 3 short (`SP_*`, 0-150 min) and 3 long (`LSP_*`, 0-300 min) | 29 + 33 |
| shift to 15 °C (`cold_15C`) | 0-300 | 7 (`short_*`, `long_*`) | 41 + 41 |
| shift to high osmolarity (`high_osmolarity`) | 0-180 | 3 (`A`, `C`, `D`) | 17 + 18 |

179 libraries are in the atlas data. The study is **withheld**: it is in no split, so the model was not fitted on it,
and no seed was chosen with it. `samples.csv` (tracked) gives each sample's genotype, time course, replicate series
and time, read from the GEO sample titles (the genotype in the GEO characteristics field contradicts the titles for
about half of the samples; the titles agree with the curated metadata).

```bash
conda activate ecoli_atlas
bash run.sh        # neighbors, extract, compare, axes; about 3 minutes
```

The numbers below are from the run of 2026-12-06 with the current model (`outputs/models`); the run of 2026-12-13
gave the same ones.

## 1. Where the study sits in the atlas (`atlas/neighbors_*`)

```bash
ecoli_atlas neighbors GSE224463 --models ../../outputs/models --metadata ../../atlas_data/metadata_v2.tsv --out neighbors --umap
```

The 179 samples' nearest atlas samples come from 108 studies (most from GSE134667, GSE202549, GSE267531); the
neighbours vote exponential phase (94% of the votes) and rich medium (99%), matching the study's metadata
(`neighbors.tsv`, `summary.tsv`, `study_summary.tsv`, `umap.png`).

## 2. The study's samples as new samples (`atlas/extract_*`)

```bash
ecoli_atlas extract GSE224463 --models ../../outputs/models --seeds --out atlas
```

The bundle already holds the embedding and the calls of every atlas sample. `extract` writes those of a study in the
layout of `embed` (`atlas/extract_embedding.tsv`, `extract_predictions.tsv`, and with `--seeds` every seed's in `atlas/extract_seeds/` and
the summary `predictions_seeds.tsv`), so the tools for new samples work on it. They then need `--exclude-study
GSE224463`, or the study's own atlas rows are its nearest neighbours.

## 3. Calls and growth phase along the time courses (`atlas/axis_*`)

```bash
ecoli_atlas axes --models ../../outputs/models --metadata ../../atlas_data/metadata_v2.tsv \
    --query atlas --query-study GSE224463 --exclude-study GSE224463 \
    --axis phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary \
    --holdout lag --holdout late_stationary --holdout long_term_stationary \
    --where treated=false --where standard_rnaseq=true \
    --series samples.csv:replicate:time_min:panel --seeds --out atlas --prefix axis_
```

The growth-phase dimension is fitted on the atlas without the study (mid exponential 0, stationary 1), on the bundle
and on each of its eight seeds. The fourth field of `--series` (`panel`) draws one panel per time course and genotype.

| Look at | What it shows |
|---|---|
| `fig_axis_phase_series.png` | the growth-phase dimension against time, one panel per time course and genotype, one colour per replicate series, every seed's score as a small dot |
| `fig_heads_seed_votes.png` | how many of the 8 seeds call each sample stationary / minimal / lab (one bar per sample, labelled by replicate series) |
| `fig_heads_series.png` | the three call probabilities against time, each seed as a small dot |
| `fig_heads_phase_by_medium.png` | P(stationary) against P(minimal): the atlas coloured by its labels, the study's samples on top, one line per replicate series of a time course and genotype, shaded by time (white at 0 min to black at 300 min) |
| `fig_axis_phase_distributions.png` | the score of every atlas sample by growth phase (grey: training samples; black: samples the model was not fitted on; red bar: the median) |
| `axis_phase_scores.tsv`, `axis_phase_seed_scores.tsv` | the scores of every sample, on the bundle and on every seed |

**Entry into stationary phase.** Number of the 8 seeds that call a sample stationary, one number per replicate
series, and the median over samples of the growth-phase dimension (seed median):

| Minutes | Wild type: seeds calling stationary | Δ*rpoS* | Wild type: phase dimension | Δ*rpoS* |
|---|---|---|---|---|
| 0-90 | 0 | 0 | -0.05-0.05 | -0.01-0.02 |
| 120 | 1, 0 (LSP), 0, 0, 0 (SP) | 2, 7, 1 (LSP), 0, 0, 0 (SP) | 0.21 | 0.27 |
| 150 | 0, 0, 2 | 0, 4, 5 | 0.30 | 0.45 |
| 180 | 1 | 3, 2, 1 | 0.33 | 0.45 |
| 240 | 7, 8 | 6 | 0.62 | 0.54 |
| 300 | 8 | 8, 8 | 0.80 | 0.76 |

Both genotypes cross from exponential to stationary between 150 and 300 minutes: six to eight seeds call the samples
stationary at 240 minutes, and all eight agree at 300 minutes. The growth-phase dimension rises steadily from 90
minutes and reaches about 0.8, the level of the atlas's transition samples (median 0.84; stationary 1.16). Δ*rpoS*
does not lag: it is ahead of the wild type at 120-180 minutes in the long series and at 150 minutes in the short
series (seeds start to call it stationary at 120 minutes in the long series and at 150 in the short series; the wild
type gets at most two of the eight seeds before 240 minutes). So the call reads the change of the cells' state on
entering stationary phase, not the activity of RpoS. With the bundle's model alone (seed 1) two wild-type samples are
called stationary, at 240 and 300 minutes, and nine Δ*rpoS* samples, the earliest at 120 minutes.

**Cold and high osmolarity.** No sample of either stress is called stationary by any seed (117 samples), and none is
called minimal or non-lab. On the growth-phase dimension the cold-shifted cells move a little (-0.04 to -0.03 at 0 min,
0.06-0.10 at 30-60 min, back to 0.03 at 300 min) in both genotypes. Under high osmolarity the wild type moves
briefly towards stationary at 30 minutes (0.28, 0.26, 0.32 in its three series, against 0.02-0.04 at 0 min) and
falls back to 0.09-0.13 at 60 minutes; Δ*rpoS* moves less (0.11-0.17). The timing matches the study's finding that
RpoS peaks about 50 minutes after the osmotic shift, and the smaller move without RpoS suggests that part of the wild
type's transient is RpoS-dependent. It rests on three series per genotype.

## 4. Which atlas samples are close to each time course (`atlas/compare_*`)

```bash
ecoli_atlas compare --embeddings atlas --models ../../outputs/models --atlas-metadata ../../atlas_data/metadata_v2.tsv \
    --exclude-study GSE224463 --metadata samples.csv --group-by panel --out atlas --prefix compare_
```

Each sample's 15 nearest atlas samples (`neighbors.tsv`), pooled per time course and genotype in
`group_neighbors.tsv` (study, strain, genotype, treatment, growth phase, medium; count, share, mean distance). Read
along the time course (`neighbors.tsv` joined with `samples.csv`), the neighbours follow the treatment:

- **Before each shift (0-90 min of the stationary and cold time courses, 0 min of high osmolarity)**: untreated K-12
  growing exponentially in LB, mostly GSE134667 (nucleoid / HU study, its untreated arms), GSE202549 (Δ*cyaA* with
  cAMP) and GSE267531 (its samples at 37 °C).
- **Cold, from 120 minutes on**: the two cold-treated samples of GSE267531 (the transcriptional response to low
  temperature) are among the neighbours of nearly every sample, in both genotypes. The other four atlas studies with
  cold-treated samples are not; the remaining neighbours are K-12 in exponential phase, untreated or under another
  treatment (GSE202549, GSE135706, GSE191318, GSE134667, its acid arm).
- **Entry into stationary phase, 120-180 minutes**: the wild type's neighbours are led by GSE123048 (MG1655 sampled
  along a growth curve, phase not labelled); Δ*rpoS*'s are GSE201666 (MG1655 stressed with antidepressants and
  antibiotics) and GSE345300 (MG1655 isolates evolved towards antibiotic persistence), both without a stated phase.
- **Entry into stationary phase, 240-300 minutes**: the wild type's neighbours include samples labelled stationary in
  three studies (GSE271069, GSE111874, GSE206047); Δ*rpoS*'s are led by GSE141883 (stationary cultures of ZK819 and its
  RNA polymerase mutants), GSE165009, GSE291265 and GSE201666. Both are called
  stationary, but the mutant reaches a different place among the atlas's samples than the wild type, which fits a
  stationary phase without its sigma factor.
- **High osmolarity**: the atlas holds only two small studies with a hyperosmotic treatment (10 samples), and none of
  them is among the neighbours. At 30-60 minutes the wild type is closest to untreated cells expressing mutant
  antibiotic-resistance proteins (GSE137362, GSE199248) and acid-stressed samples (GSE134667, its acid arm), Δ*rpoS* to
  acid-stressed samples (GSE134667) and samples treated with the LPS transport inhibitor thanatin (GSE271942) or
  membrane-active antimicrobials (GSE160082). These are other stresses, not the same treatment: the atlas cannot say
  more about an osmotic shock than that it looks like a stress response.

The windows hold 3-20 samples per genotype, and many neighbour studies have no stated phase; read these as
leads.

## Not covered here

New samples from reads: `../ingest_atlas_GSE147611_greAB_deletion` (smallest), `../ingest_atlas_GSE67402_growth_starvation_time_course` (a time
course explained step by step).
