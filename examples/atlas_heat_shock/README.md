# Example: heat shock as a dimension of the embedding, its drivers and the genes' responses

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one. The whole-axis drivers
> (`drivers_whole_*`) are new and not yet described below; the drivers described are the by-study set.

**Question.** Four studies of the atlas have a strain after a short exposure to 42 to 48 °C and the same strain
unheated. Does the embedding hold a direction for heat shock that carries over from study to study, which genes does
the model use to place a sample on it (the drivers), and how does the expression of every gene change with the heat
shock (the responses)? This is the short exposure; growth at high temperature is the temperature axis of
[atlas_temperature_axis](../atlas_temperature_axis/README.md), whose studies above 37 °C are too few to give a response of their own.

**Data.** `scripts/heat_levels.py` lists four matched pairs: the heat-shocked samples of one strain and that strain's
own unheated samples in the same study, deposit and medium (15 heated and 9 control samples, all of training studies
of the model). The pairs are chosen by hand from the GEO records.

| Study | Pair | Heat | Control | Samples (heat, control) |
|---|---|---|---|---|
| GSE144942 | K-12 | 42 °C for 10 min | 37 °C | 2, 2 |
| GSE211824 | K-12, early log | 45 °C, time not given | 37 °C | 3, 3 |
| GSE64021 | MG1655 in MOPS | resuspended in MOPS at 48 °C for 15 min, 30 min, 1 h, 2 h | MOPS cultures of 1 h and 2 h | 4, 2 |
| GSE48151 | MG1655 | heat shock for 15, 30, 60 min, temperature not given | the two `MOPS-P 0h` samples | 6, 2 |

- **The control of GSE48151 is inferred from the data** (user decision 2026-12-16), since its record names none. The
  heat-shocked samples are minimal-medium cultures by the model's call (p(minimal) 1.0; the study's one LB culture
  0.0) and lie nearer to the `MOPS-P 0h` samples in the embedding (5.8 to 6.0 atlas SDs against 9.1).
- **Not used:** cultures grown or adapted at high temperature (GSE132442, GSE140478, GSE213676, GSE227624, the wild
  type of GSE195509 and the 4 h sample of GSE64021); the stationary-phase cultures of GSE211824, heated and unheated
  (user decision 2026-12-16); mutant strains (the *degP* deletion strains of GSE195509, its only short exposure, and
  the toxin-antitoxin deletion strain of GSE141320); heat-shocked samples without an unheated sample of their own
  (the wild type of GSE141320, GSE149024, GSE330026).
- Every pair has its two sides in one deposit. The exposures differ a great deal: 42 to 48 °C, 10 min to 2 h, and in
  GSE64021 cells moved into fresh medium.

```bash
conda activate ecoli_atlas
bash run.sh                  # axes, overview, drivers, responses, compare; about 6 minutes
bash run.sh axes | overview | drivers | responses | compare      # one step (drivers and responses load the atlas counts: 5 GB)
```

The numbers below are from the run of 2026-12-16 with the current model (`outputs/models`).

## 1. The axis (`atlas/axis_*`, `atlas/overview_*`, `atlas/compare_*`)

One direction through all 24 samples (`ecoli_atlas axes --axis heat:heat:control,heat --folds 4 --seeds`), every study
scored by an axis fitted on the other three. Median of the heated samples minus the median of the control samples:

| Study | Heat, control samples | Step | Pairs of samples in order | Seeds with heat higher |
|---|---|---|---|---|
| GSE64021 | 4, 2 | 1.86 | 88% | 8 of 8 |
| GSE48151 | 6, 2 | 1.64 | 100% | 8 of 8 |
| GSE211824 | 3, 3 | 0.15 | 100% | 7 of 8 |
| GSE144942 | 2, 2 | 0.09 | 75% | 6 of 8 |

- **The direction carries over, weakly.** Every study steps towards heat, but the two K-12 studies step by 0.1 to
  0.2, not in every seed, where the two MG1655 time courses step by 1.6 and 1.9.
- **It follows the length of the exposure** (`fig_heat_score_by_time`): over the 12 heated samples with a stated
  time the rank correlation of score and minutes is 0.79. The 15 min samples of both time courses score about as
  their controls (-0.11 against -0.45; -0.20 against -0.09), those of 30 min and more 1.2 to 2.1. The axis is not
  the first minutes of a heat shock.
- **It is not specific.** The untreated 37 °C samples of the atlas have a median score of 0.44 and 90% of them lie
  between -1.3 and 1.7, as wide as the heated samples. Over the 5,411 untreated samples 52% of the variance of the
  score lies between studies, and it follows the phase call (r 0.55 with p(stationary)).
- **Heated samples that were not fitted:** GSE140478 at 44 °C (1.9), GSE141320 at 45 °C (1.3 and 1.0), GSE227624 at
  42 °C (1.1) and the wild type of GSE195509 grown at 42 °C (0.8) score high; GSE132442, GSE149024, GSE330026 and
  the *degP* strains of GSE195509 after 1 h at 42 °C lie at -0.2 to 0.1, and GSE213676 at -1.2. The stationary-phase
  cultures of GSE211824 at 45 °C score 0.7.
- **Fitted within studies** (`atlas/axis_within_*`, the check) the direction is similar: cosine 0.87, scores correlated at
  0.93 over all atlas samples and at 0.98 among the fitted samples once each study is centred.

## 2. The responses: how the genes change (`atlas/responses_*`)

`ecoli_atlas responses --axis` gives the log2 change from control to heat inside each study and the mean of the four
studies, from the data alone. 957 genes go up and 879 go down with a range over the study draws that excludes 0.

- **The heat-shock response leads, in all four studies:** *ibpB* (+5.7 log2) and *ibpA* (+4.0, each in three of the
  four), *clpB* (+3.0), *groSL* (+3.0 and +2.9), *htpG* (+2.8), *dnaKJ* (+2.3), *grpE* (+2.1), *hslVU* and *lon*
  (+1.4 to +1.9): five of the six genes with the largest responses are heat-shock genes. The RpoH iModulon is more
  active (z 10.0, range 4.3 to 14.4) and so is the RpoH regulon (z 5.5). *rpoH* itself and the RpoE regulon do not
  respond.
- **Also up:** *marRAB* (+2.5; MarR derepressed, z -4.6; Salicylic Acid iModulon z 5.1), *bhsAB*, *stpA*, *hchA*.
- **Down:** sulfate assimilation and cysteine synthesis (*cysHIJ* -1.9, *cysK* -1.8, *cysMAWUP*; Cysteine-1
  iModulon z -7.0, CysB less active, z -4.4; the KEGG sulfur cycle z -5.3), the dipeptide transporter *dppABCDF*,
  the flagellar genes (FliA iModulon z -4.1) and oxidative phosphorylation (z -6.2).
- 5 regulons, 16 iModulons and 23 KEGG sets pass a false discovery rate of 0.05 (modules with the direction of their
  members: positive is a more active regulator or iModulon).

## 3. The drivers: the genes the model uses (`atlas/drivers_by_study_*`, `atlas/drivers_whole_*`)

- *marRAB* is the first unit (3.7% of the step of the score), as for the acid axis, with the NADH dehydrogenase
  operon *nuo* (3.7%, going down); the MarR regulon has z 14.0 and the Salicylic Acid iModulon 9.0.
- **Here the canonical response is also a driver:** the RpoH iModulon is the strongest iModulon (z 13.2), the RpoH
  regulon passes (z 6.1), and the *dnaK* and *groSL* units are sixth and seventh.
  `fig_response_vs_attribution_modules_axis_heat` shows RpoH high on both axes.
- The driver list is less firm than that of the acid axis: the seeds agree at a rank correlation of 0.46 (acid
  0.71), 37 units are among the top 100 in at least six of eight seeds, and three regulons and two iModulons pass a
  false discovery rate of 0.05. The size of a gene's response and of its attribution have a rank correlation of 0.37.

## Reading

The responses are the textbook heat shock and agree across four very different experiments. The axis built from them
is weak: it orders the two time courses but hardly the two K-12 studies, not the first minutes of an exposure, and
untreated cultures spread as widely along it as heated ones while it follows the growth-phase call, so a high score
on it is no evidence of heat shock in a sample from elsewhere. Four studies with exposures this unlike each other are
few for a direction in the embedding; they are enough for the responses.
