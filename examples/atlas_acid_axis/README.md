# Example: acid against neutral as a dimension of the embedding, fitted between and within studies

**Question.** Eight studies of the atlas have acid-treated and untreated samples. Does the embedding hold a direction
for acid that carries over from study to study, does it matter whether the direction is fitted through all the
samples (between studies) or on each study's own contrast (within studies), and which genes move it?

**Data.** `scripts/acid_levels.py` gives a sample the level `acid` when its treatment is acid (`stress_family` pH),
whatever the exposure, and `neutral` when it is an untreated sample of the same study. Only studies with both levels
count: 41 acid and 95 neutral samples in 8 studies, all of them training studies of the model. Three studies with
acid samples alone (GSE66481, GSE169499, GSE260455) take no part.

```bash
conda activate ecoli_atlas
bash run.sh                  # axes, drivers, compare; about 6 minutes
bash run.sh axes             # both fits, about 2 minutes
bash run.sh drivers          # both fits: loads the atlas counts and attributes over the 8 seeds, 2 minutes each on 16 CPUs, 5 GB
bash run.sh compare
```

The numbers below are from the run of 2026-12-14 with the current model (`outputs/models`).

## 1. The two fits (`axes/between`, `axes/within`, `compare/axis_by_study.tsv`)

```bash
ecoli_atlas axes --models ../../outputs/models --metadata metadata_acid.tsv --axis acid:acid:neutral,acid --folds 8 --seeds --out axes/between
ecoli_atlas axes ... --within-study --equal-studies --out axes/within
```

- **Between studies** is the plain axis: one direction through all 136 samples, scaled so that the neutral samples
  have median 0 and the acid samples median 1.
- **Within studies** centres every study on itself before the fit and lets every study count the same; a score is
  then read against the study's own neutral samples (0).

With eight folds, every study is scored by an axis fitted on the other seven. Acid mean minus neutral mean:

| Study | Acid, neutral samples | Exposure | Between | Within | Seeds with acid higher (between, within) |
|---|---|---|---|---|---|
| GSE111094 | 4, 20 | adapted | 1.46 | 1.73 | 8, 8 |
| GSE134667 | 15, 21 | adapted | 1.72 | 2.29 | 8, 8 |
| GSE219022 | 5, 3 | acute | 0.62 | 0.37 | 8, 8 |
| GSE221155 | 4, 38 | not given | 0.37 | 0.31 | 8, 8 |
| GSE225782 | 3, 3 | not given | −0.34 | −0.20 | 0, 0 |
| GSE226409 | 3, 3 | adapted | 0.58 | 0.63 | 7, 6 |
| GSE233657 | 4, 4 | adapted | 0.53 | 0.31 | 8, 8 |
| GSE291667 | 3, 3 | adapted | 0.85 | 1.03 | 8, 8 |

Both fits put the acid samples above the neutral ones in seven of the eight studies, in nearly every seed, and both
put GSE225782 the wrong way round in every seed. Pairs of an acid and a neutral sample of one study are in the right
order in 81% (between) and 78% (within) of the cases, as the mean over the studies.

The two fits find much the same direction (`compare/axis_agreement.tsv`): the cosine of the two directions in the
embedding is 0.69, their scores correlate at 0.90 over all atlas samples and at 0.97 among the fitted samples once
each study is centred. For this contrast, which every study holds in itself, fitting within studies changes little:
the between-study fit is not led by what differs between the studies.

Neither is a pure acid dimension. Over the untreated samples of the atlas, about half of the variance of either score
lies between studies (0.51 and 0.53), and the score follows the growth-phase call (r 0.42 and 0.31 with
p(stationary)), although none of these samples was treated with acid.

## 2. The genes that move the axis within the studies (`drivers/between`, `drivers/within`, `compare/`)

```bash
ecoli_atlas drivers $T --models ../../outputs/models --axis axes/between/axis_acid_summary.json --within-study --by-study \
    --gsea --modules ../../atlas_data/modules/modules.tsv --out drivers/between        # and the same for axes/within
```

For both fits the drivers are made within studies (each study from its own mean profile, neutral 0 against acid 1)
with every study on one scale; `$T` is the set of atlas tables as in `run.sh`.

- **The EvgA acid-response circuit leads both.** The EvgA iModulon is the strongest module of either fit (z 9.5
  between, 5.0 within; FDR 0.004 and 0.018), with RegulonDB's EvgA-activated set (z 7.9 and 4.2). Its genes rise in
  acid in seven or eight of the eight studies: *ydeO* (+2.1 log2; gene rank 2 between, 42 within), *emrK* (+1.3;
  ranks 3 and 11) and *safA* (+2.0; ranks 17 and 219).
- **Eight modules pass a false discovery rate of 0.05 in both fits** (`compare/modules_compared.tsv`): EvgA (both
  sources), Pyruvate-1, ArcA and Cold Shock towards acid; Biotin, ascorbate degradation and the UlaR regulon towards
  neutral. 20 pass between and 15 within; the module z values of the two fits correlate at 0.85.
- **The between fit adds the weak-acid response** (*marRAB* is its first unit; MarR regulon z 8.2, Salicylic Acid
  iModulon 5.7; within they are at z 4.5 and 2.9, above an FDR of 0.05) and the Fnr iModulons (z 4.5 and 4.1); **the within fit adds
  the tricarboxylic acid cycle** (its first GO term; KEGG citrate cycle z 5.3 to 5.6).
- **Units:** the attributions of the two fits correlate at 0.81 over the 3,184 expression units; 11 of the top 25 and
  62 of the top 100 are shared (`compare/drivers_compared.tsv`).

What does not move the axis:

| Genes | Change in acid (log2, mean of the studies) | Gene rank, between | Gene rank, within |
|---|---|---|---|
| *gadA*, *gadB* (glutamate decarboxylases) | +0.9, +1.0 | 1,631; 2,060 | 2,827; 3,424 |
| *hdeA* | +1.0 | 2,701 | 1,761 |
| *gadE* | +0.1 | 3,691 | 1,657 |
| *asr* (acid shock RNA) | +6.9, up in all eight studies | 38 | 4,534 |
| *cadB*, *cadA* | +2.0, +1.9 | 42, 317 (against the acid side) | 981, 582 |

The glutamate-dependent acid-resistance genes rise two-fold in six or seven of the eight studies and carry almost no
attribution in either fit; the GadE, GadX, GadW and RpoS sets are far from significant in both (FDR 0.29 or more).
*asr*, the strongest single response, counts in the between fit and not at all in the within fit.

How firm the driver lists are: the seeds agree moderately (rank correlation 0.53 and 0.52), the top 50 units carry
13 to 14% of the attribution, and only 69 (between) and 60 (within) units have the same sign of attribution in all
eight studies, the steps of the studies being as unlike as their exposures (0.4 to 1.6 on the axis fitted on all
eight, and −0.25 for GSE225782).
