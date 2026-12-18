# Example: acid against neutral as a dimension of the embedding, its drivers and the genes' responses

## Current results (run of 2026-12-17, current model, four studies)

Since 2026-12-17 the example is growth at low pH in **four studies and five matched pairs**: GSE219022, a 30 min shift to
acid, is no longer a pair (it is a short acid shift, not growth at low pH; `scripts/acid_levels.py`). One fit, no
within-study check. Everything is in `atlas/`, each file named after its step (`MODELS=`, `ATLAS_OUT=` for another bundle
or folder). **The sections below this one describe the run of 2026-12-16 on the earlier model with five studies** and are
kept until they are rewritten; the numbers here are the current ones.

| Study | Acid, neutral samples | Acid minus neutral on the axis | Pairs in order | Seeds with acid higher |
|---|---|---|---|---|
| GSE134667 | 3, 3 | 0.65 | 1.00 | 8 of 8 |
| GSE221155 | 4, 5 | 0.58 | 1.00 | 8 of 8 |
| GSE233657 | 2, 2 | 1.09 | 1.00 | 8 of 8 |
| GSE291667 | 3, 3 | 1.57 | 1.00 | 8 of 8 |

- The shift study, which the axis no longer sees, is still placed by it: its acid samples score 0.67 against 0.21 for
  its own neutral samples (every pair in order, all 8 seeds), about half the step of the growth studies. Without it the
  direction hardly changes (cosine 0.92 with the five-study fit, scores r 0.97 over the atlas).
- Score against the stated pH: rank correlation -0.81 over 20 samples, -0.88 within studies (mean of 3).
- **Drivers**, over the whole axis and by study alike: *asr*-*ydgU* first (+9.5 log2 in the data), then *fruAKB* (-2.1),
  *yhfYZ* (-1.5), *yhhJ*-*yhiY* (-1.1), *yecDE* (+1.1), *yoaG*-*yeaR* (+2.5), *malT* (-2.4), *marRAB* (+1.0) towards acid;
  *yjiA*-*btsT* (-1.9), *sseB*-*iscRS* (+0.9), *pgaDCBA* (-1.1) towards neutral. With the earlier model the acid-shock unit
  *asr*-*ydgU* was not among the leading units (gene rank 821).
- **Responses** (4 studies, 25 samples): *asr* +10.1, *ydgU* +8.9, *yhiD* +3.4, *efeU* +3.2, *gadC* and *gadB* +2.9 up;
  *btsT* -3.5, *ompF* -3.4, *malK* -3.2, *zinT* -3.1 down. Modules: RpoS more active (z +10.7), Acid Shock RNA iModulon
  +9.3, Fur iModulons +9.2 and +8.4, GadXW +7.6; Fnr -7.2, Crp-1 -6.9.

**Question.** Five studies of the atlas have a strain grown or shifted to acid and the same strain at neutral pH. Does
the embedding hold a direction for acid that carries over from study to study, which genes does the model use to
place a sample on it (the drivers), and how does the expression of every gene change along it (the responses)?

Three words are kept apart here:

- **axis**: where a sample lies (`ecoli_atlas axes`);
- **drivers**: which genes the model uses to place it there (`ecoli_atlas drivers`: attribution);
- **responses**: how the expression of every gene changes along it (`ecoli_atlas responses`: the data alone).

A gene can respond without driving, and its response can count against the score.

**Data.** `scripts/acid_levels.py` lists six matched pairs: the acid samples of one strain and that strain's own
samples in the same study at neutral pH (17 acid and 16 neutral samples, all of training studies of the model). The
pairs are chosen by hand from the GEO records; the script gives each sample its level (`acid`), its pair
(`acid_pair`) and the pH of its culture where the record states it (`acid_pH`).

| Study | Pairs (strain) | Acid | Neutral | Samples per pair (acid, neutral) |
|---|---|---|---|---|
| GSE134667 | MG1655 | LB at pH 5 from the dilution | LB at pH 7 | 3, 3 |
| GSE219022 | MG1655 | LB, 30 min after a shift to pH 5.8 (3 samples) or pH 4.4 (2) | LB at pH 7.6 | 5, 3 |
| GSE221155 | W3110; DGF-298 (genome-reduced) | pH 5, medium not given | the glucose cultures of the same strain, pH not given | 2, 3; 2, 2 |
| GSE233657 | MG1655 with an empty vector | M9 glucose at pH 5.8 (sample fields; 5.4 in the study's design text) | MOPS glucose at pH 7.4 | 2, 2 |
| GSE291667 | MG1655 | buffered LB at pH 4.8 from inoculation | pH 6.8 | 3, 3 |

Not used:

- mutant strains, whether or not they have matched samples: the four HU mutants of GSE134667 (*hupA* and *hupB*
  deletions, *hupA* E34K) and the *olsFC* plasmid strain of GSE233657, which makes
  ornithine lipids and was built to resist acid. The genome-reduced DGF-298 and the empty-vector strain are kept;
- untreated samples that are no counterpart of an acid sample: other media (GSE221155: other carbon sources, LB,
  nucleosides, MG1655, *aldA* knock-ins) and a second set of the wild type (GSE134667 `SCV96_1-3`);
- one glucose culture of GSE221155, `W3110_glc__1` (GSM6846464): it has the glycerol regulon as high as the study's
  glycerol cultures (*glpK* 300-fold above its replicate) and lies with them in the embedding in every seed, so by
  its expression it is no glucose culture. The neutral samples of W3110 are its replicate and the two
  `W3110_WT_glc` cultures;
- GSE225782 and GSE226409: citric acid for 6 h, then taken away and the cells resuspended overnight before
  sampling, so the cells were not in acid when sampled;
- GSE111094 (MG1655 in M9 glucose at pH 5.5): the two sides of a pair have to come from one deposit of a study, and
  here they do not. The wild type at pH 5.5 was deposited with one set of deletion strains (GSM3108934 on, runs
  SRR7057985 on), the only wild type at neutral pH, `WT rep1-2`, with another (GSM3022135 on, runs SRR6781997 on).
  With the pair in, those two neutral samples lay at -1.7 on the between-study axis, 1.9 below the twenty M9
  glucose cultures of the study's deletion strains, which lie together whichever deposit they are from (medians
  0.27 and 0.15), and the study's step was 3.1 against 0.4 to 1.1 in the other studies. The deletion strains
  cannot stand in for the wild type (no mutant strains), so the study is out;
- three studies with acid samples alone (GSE66481, GSE169499, GSE260455).

Every pair that is left has its two sides in one deposit (neighbouring GEO sample and run accessions, one
instrument, layout and read length).

In GSE233657 the base medium differs with the pH, and in GSE221155 the medium of the pH 5 cultures is not given, so
their contrasts hold more than the pH.

```bash
conda activate ecoli_atlas
bash run.sh                  # axes, overview, drivers, responses, compare; about 6 minutes
bash run.sh axes             # the axis and its within-study check, about 2 minutes
bash run.sh overview         # the two overview pictures
bash run.sh drivers          # loads the atlas counts and attributes over the 8 seeds, 2 minutes on 16 CPUs, 5 GB
bash run.sh responses        # loads the atlas counts, no model run, 1 minute
bash run.sh compare
```

The numbers below are from the run of 2026-12-16 with the current model (`outputs/models`).

## 1. The axis (`atlas/axis_*`, `atlas/overview_*`)

```bash
ecoli_atlas axes --models ../../outputs/models --metadata atlas/axis_metadata_acid.tsv --axis acid:acid:neutral,acid \
    --folds 5 --seeds --out atlas --prefix axis_
```

The axis is the plain fit: one direction through all 33 samples, scaled so that the neutral samples have median 0
and the acid samples median 1. With five folds, every study is scored by an axis fitted on the other four. Median of
the acid samples minus the median of the neutral samples (medians throughout, since the score is scaled on them):

| Study | Acid, neutral samples | Exposure | Step | Pairs of samples in order | Seeds with acid higher |
|---|---|---|---|---|---|
| GSE134667 | 3, 3 | adapted | 1.28 | 100% | 8 of 8 |
| GSE219022 | 5, 3 | acute | 0.43 | 100% | 8 of 8 |
| GSE221155 | 4, 5 | not given | 1.29 | 100% | 8 of 8 |
| GSE233657 | 2, 2 | adapted | 0.74 | 100% | 8 of 8 |
| GSE291667 | 3, 3 | adapted | 1.36 | 100% | 8 of 8 |

The acid samples lie above the neutral ones in all five studies and in every seed, and every acid sample of a study
lies above every neutral sample of it. Every one of the six pairs steps towards acid (0.43 to 2.02; the two strains
of GSE221155: W3110 2.02, DGF-298 0.65). The smallest steps are those of the 30 min shift of GSE219022 and of
DGF-298, the largest that of W3110.

- **Columns in atlas units.** Before the fit `axes` divides every embedding column by its SD over all atlas samples
  (`--scale atlas`, the default). Every fitted sample here is an exponential culture of a laboratory strain, so the
  lab-strain dimension is all but constant among them (SD 0.015, against 1.0 over the atlas) and the phase dimension
  nearly so (0.22). In atlas units neither can take weight, and neither does. Divided by the SD of the fitted
  samples instead (`--scale fitted`), the lab-strain dimension is blown up more than sixty-fold: the score of all
  atlas samples then follows the lab-strain call at r 0.98, and 1,200 samples of other strains lie 9 to 10 units
  below the rest, while the scores of the fitted samples are the same.
- **Not a pure acid dimension.** Over the 5,411 untreated samples of the atlas, half of the variance of the score
  lies between studies (0.51), although none of these samples was treated with acid. It follows no call of the model
  much (r 0.23 with p(stationary), 0.10 with p(minimal), 0.00 with p(lab)); the phase, medium and lab-strain
  dimensions themselves have next to no weight. The fitted samples are all exponential cultures, so what the score
  says about stationary cultures is extrapolation.

**One fit.** Until 2026-12-17 the example also fitted the axis within studies (`axes --within-study --equal-studies`) as a
check. It found the same direction (cosine of the two directions 0.92, scores correlated at 0.985 over all atlas
samples, the same pair order in every study; 0.94 and 0.98 on the current model), since every study of this example
holds the contrast in itself. The check and its `compare` step were taken out; the plain fit is the axis: its scores
are on one scale for all studies, and it scores every atlas sample and any new one.

**Overview pictures** (`scripts/overview.py`, `atlas/overview_*`; `overview_acid_by_study.tsv` has every study's step,
pairs in order and seeds):

- `overview_fig_acid_axis_by_study`: one row per matched pair with the pH of its neutral and acid cultures (`?` where the GEO
  record gives none), every neutral and acid sample at its score from the fit without its study, the two medians
  joined by an arrow. The scores are on one scale for all studies, so the picture also shows where a pair lies as a
  whole: the neutral samples of GSE291667 are at -0.6, those of GSE219022 at 0.5 and of DGF-298 at 0.4.
- `overview_fig_acid_score_by_pH` (`overview_acid_score_by_pH.tsv`): every sample at its score and the pH of its culture, coloured by
  study; the cultures without a stated pH are drawn at pH 7 as triangles and are in no correlation. Over the 28
  samples with a stated pH the rank correlation of score and pH is -0.69, and within the four studies that state
  both pH values -0.87 as the mean. The axis tells acid from neutral; it does not order the acid cultures by their
  pH. The two pH 4.4 samples of GSE219022 score like its pH 5.8 samples (0.84 and 1.04 against 0.83 to 0.93), and
  the highest scores are those of the pH 5 cultures of GSE221155 and GSE134667, not of the lowest pH.

There is no picture of the pairs in a map of the whole atlas. A UMAP drawn from one seed's embedding placed single
replicates of a pair in different regions although their counts are nearly the same (the two glucose cultures of
DGF-298, Spearman 0.99) and their distance in the embedding is small and differs from seed to seed, which reads as a
finding where there is none. The scores are the measure.

## 2. The drivers: the genes the model uses (`atlas/drivers_by_study_*`, `atlas/drivers_whole_*`)

```bash
ecoli_atlas drivers $T --models ../../outputs/models --axis atlas/axis_acid_summary.json --within-study --by-study \
    --modules ../../atlas_data/modules/modules.tsv --out atlas --prefix drivers_by_study_
ecoli_atlas drivers $T --models ../../outputs/models --axis atlas/axis_acid_summary.json --contrast neutral:acid \
    --modules ../../atlas_data/modules/modules.tsv --out atlas --prefix drivers_whole_      # new on 2026-12-17: the whole axis
```

The drivers are made within studies (each study from its own mean profile, neutral 0 against acid 1) with every
study on one scale; `$T` is the set of atlas tables as in `run.sh`. A value is a part of the step of the score: the
values of all genes add up to 1. In the figures the line on a bar is the 2.5% to 97.5% range of the value when the
seeds and the studies are drawn again together, with a cap at both ends; no row is left out.

- **The weak-acid response leads.** RegulonDB's MarR regulon (*marRAB*; z 11.4) and the Salicylic Acid iModulon
  (z 8.2) are the strongest modules towards acid, with the SoxS, Rob, AcrR and MarA regulons (z 5.6 to 6.9).
  *marRAB* is the second unit (+1.3 log2, up in four of the five studies).
- **The maltose regulon falling.** *malT* is the first gene (-2.5 log2, down in all five studies), with *malGFEH*;
  the Mlc regulon (z 8.8), the Maltose iModulon (6.0), the MalT regulon (5.4) and the Crp regulon (3.8) move the
  score by going down.
- **Colanic acid capsule.** The capsule operon is the first unit and the Capsule iModulon passes (z 4.7), but 75% of
  the unit's attribution comes from one study, the 30 min shift of GSE219022, and the range of the iModulon's z
  holds 0 (-1.1 to 13.8).
- **Other leading units that change in all five studies:** *yoaG-yeaR* (+2.6 log2), *yhhJ-yhiY* (-0.9),
  *ycgZ-ymgA-ariR-ymgC* (+1.2) and *ygaY* (+1.6). The Fnr-3 iModulon (z 4.8, two thirds from one study) and the
  DhaR iModulon (6.0), whose genes go down, pass.
- **Against the acid side:** the CadC regulon (*cadBA*; z -8.5). *cadB* and *cadA* rise in acid (+2.9 and +3.1
  log2; *cadB* in all five studies, *cadA* in three) and are the second and the seventh gene, but their rise lowers
  the score.

24 modules pass a false discovery rate of 0.05 (`modules_axis_acid_within_study.tsv`; a RegulonDB regulator's
activated and repressed targets are one regulon here, since an attribution has no direction of regulation).

How firm the driver list is: the seeds agree at a rank correlation of 0.71, the top 50 units carry 16% of the
attribution, and 449 of the 3,184 units have the same sign of attribution in all five studies. The gene, unit and
module tables give for every row the range over the seed and study draws (`joint_lo`, `joint_hi`) and the part of
its size that comes from its largest study (`top_study_share`): with five studies the ranges are wide, the MarR
regulon's z from 2.4 to 20 and that of the Mlc regulon from 6.1 to 11.7.

## 3. The responses: how the genes change (`atlas/responses_*`)

```bash
ecoli_atlas responses $T --models ../../outputs/models --axis atlas/axis_acid_summary.json --drivers atlas \
    --drivers-prefix drivers_by_study_ --modules ../../atlas_data/modules/modules.tsv --out atlas --prefix responses_
```

The response of a gene is its log2 change from neutral to acid inside each study, and the mean of the five studies,
each once: the data alone, with no model run and no attribution. The range is that of the studies drawn again
(`response_lo`, `response_hi`). 843 of the 4,670 genes go up and 748 go down with a range that excludes 0; with five
studies that is close to saying that the studies agree in sign, so the size of the response is the thing to read.

- **The largest responses** (`fig_responses_axis_acid`, `responses_axis_acid.tsv`): up, the acid shock RNA *asr*
  (+8.9 log2, 6.1 to 10.9) and *ydgU* (+7.9), then *nrdHIEF*, *efeUOB*, *cadBA*, *fhuF*, *yhiD* and *bdm* (about
  +3); down, *ompF* and *malK* (-3.0), the periplasmic nitrate reductase genes *napFDAG*, the fumarate reductase
  genes *frdABC*, *tdcA* and *malT* (-2.5). *cadBA* rises in the three LB studies (*cadB* +7.4, +6.2 and +0.8 log2)
  and not in the two studies in minimal glucose medium (+0.1 and 0.0), as its known need for external lysine would
  have it.
- **The textbook acid response is in the responses, not in the drivers.** *gadA*, *gadB*, *gadC*, *hdeA* and *hdeB*
  rise four- to five-fold (+2.1 to +2.4 log2, every range above 0; ranks 42 to 70 of 4,670 by response) and carry
  next to no attribution (table below).
- **Modules, with the direction of their members** (`response_modules_axis_acid.tsv`,
  `fig_response_modules_axis_acid_<source>`). For a response the direction of regulation matters, so a regulator's
  repressed targets and an iModulon's negative-weight genes count with the opposite sign: a positive value is a
  more active regulator or iModulon. 24 regulons and 24 iModulons pass a false discovery rate of 0.05 against
  random sets, no KEGG set.
  - More active in acid: the Fur-1 and Fur-2 iModulons (iron uptake; z 9.5 and 9.1), the Acid Shock RNA iModulon
    (8.6), NarL (6.9), the GadXW iModulon (6.7), the EvgA iModulon and regulon (6.5 and 4.4), IscR (5.5), RstA (5.1),
    GadX (4.9), GadE (4.3), Mlc (3.9, a repressor whose targets go down) and CadC (3.9).
  - Less active: Fnr (-7.6, with the three Fnr iModulons at -7.2 to -7.4), Fur (-7.1: a repressor whose targets go
    up, the same iron-uptake genes), the Crp-1 iModulon (-8.1) and the Crp regulon (-5.5), MalT (-6.3) and the
    Maltose iModulon (-6.6).
  - The RpoS iModulon is high (z 7.5) but its range holds 0 (-0.2 to 15.2).

**Response against attribution** (`fig_response_vs_attribution_axis_acid` for genes,
`fig_response_vs_attribution_modules_axis_acid` for modules; with `--drivers` the response tables carry the
`attribution` and a `reading`, towards or against). The size of a gene's response and the size of its attribution
have a rank correlation of 0.53, and the 200 genes with the largest responses carry 13% of the attribution. Of the
genes that respond, 500 go up and count towards acid and 343 go up and count against; 454 go down and count towards
acid and 294 against.

| Genes or module | Response in acid | Attribution |
|---|---|---|
| *marRAB*; MarR regulon | +1.0 to +1.6 log2; derepressed (z -2.7) | 2nd unit; z 11.4, towards acid |
| *malT*, *malGFEH*; MalT regulon, Mlc regulon | -2.5, -2.0 log2; z -6.3 and 3.9 | 1st gene; z 5.4 and 8.8, towards acid |
| Salicylic Acid iModulon | z 4.4 | z 8.2, towards acid |
| *cadBA*; CadC regulon | +2.9, +3.1 log2; z 3.9 | 2nd and 7th gene; z -8.5, against |
| *gadA*, *gadB*, *gadC* (glutamate-dependent acid resistance) | +2.2, +2.4, +2.3 log2 | gene ranks 3,626; 3,047; 2,127 |
| *hdeA*, *hdeB* | +2.1, +2.4 log2 | gene ranks 1,431; 2,006 |
| GadXW iModulon; GadX, GadE regulons | z 6.7; 4.9, 4.3 | z 2.0; -1.7, 0.5 |
| *ydeO*, *emrK*, *safA*; EvgA iModulon | +1.7, +1.4, +1.8 log2; z 6.5 | gene ranks 162, 168, 82; z 1.5 |
| *asr* (acid shock RNA); Acid Shock RNA iModulon | +8.9 log2, up in all five studies; z 8.6 | gene rank 821; z -0.8 |
| Fur-1, Fur-2 iModulons (iron uptake) | z 9.5, 9.1 | z -0.4, -1.7 |
| Fnr regulon | z -7.6 | z 2.0 |

So the model places a sample on the acid side mostly by the weak-acid response (*marRAB*) and the fall of the maltose
and sugar-transport genes, which respond moderately, and hardly at all by the genes that respond most: the acid shock
RNA, the glutamate-dependent acid resistance and the EvgA circuit, the iron-uptake genes, and the fall of the
anaerobic respiration genes. The lysine decarboxylase genes respond strongly and count against. A likely reason, not tested
here: an attribution is the part of a gene's change that the model maps onto this one direction of the embedding, and
many of the strong responders also move with growth phase, iron or oxygen elsewhere in the atlas, where the embedding
has other directions for them.

**Against the first version of this example (2026-12-14).** That version took every untreated sample of a study as
neutral and had eight studies, the two citric-acid studies among them. It ordered seven of the eight, one of the
citric-acid studies the wrong way round in every seed, and its between-study and within-study fits agreed less
(cosine 0.69; 11 of the top 25 units shared). The EvgA circuit led its drivers (EvgA iModulon z 9.5 and 5.0); with
matched pairs it does not, and the weak-acid response leads. The version of 2026-12-15 had GSE111094 as a sixth
study; the leading drivers were the same with it.
