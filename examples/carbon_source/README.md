# Example: the quality of the carbon source as a dimension of the embedding

**Question.** The model has no call for the carbon source. Can the embedding place a culture between a poor carbon
source and glucose, do carbon sources it was never fitted on fall in a sensible order, which genes does the model read
this from (the drivers), and how does the expression of every gene change along it (the responses)?

```bash
conda activate ecoli_atlas
bash run.sh                  # every step, about 5 minutes (drivers and responses load the atlas counts: 5 GB of memory)
bash run.sh axes             # one step: axes | overview | colinearity | drivers | responses
MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
```

Everything is written to `atlas/`, each file named after its step:

| Files | Step | Content |
|---|---|---|
| `axis_metadata_carbon.tsv` | `scripts/carbon_levels.py` | the atlas metadata with `carbon_compound` (the compound a record states, read from the text behind its carbon-source label) and `carbon_quality` (the fitted level) |
| `axis_quality_scores.tsv`, `axis_quality_seed_scores.tsv`, `axis_quality_summary.json`, `axis_fig_axis_quality_distributions` | `ecoli_atlas axes` | the score of every atlas sample (scored by a fit without its study), every seed's score, the fit |
| `overview_fig_quality_by_compound`, `overview_quality_by_compound.tsv` | `scripts/overview.py` | every stated carbon source on the axis |
| `colinearity_*` | `scripts/carbon_colinearity.py` | how alike the single compounds are: tables and two heat maps |
| `drivers_whole_*`, `drivers_by_study_*` | `ecoli_atlas drivers` | the genes the model uses: over the whole axis, and within the studies that hold both ends |
| `responses_*` | `ecoli_atlas responses --drivers` | how every gene's expression changes along the axis within those studies, beside the attribution |

Results of the run of 2026-12-17 on the current model (`outputs/models`).

## The axis

**Fitted on** exponential cultures of wild-type or reference strains in defined minimal medium, untreated, standard
RNA-seq: 15 cultures on acetate or pyruvate (7 studies), score 0, against 183 glucose cultures (55 studies), score 1.
Every study is scored by a fit that left it out. In the 5 studies that hold both ends every pair of cultures is in order.

Three choices, each made on a check that is part of the example:

- **Wild-type and reference strains only.** "Untreated" does not exclude mutants, and two of the studies that grow
  several carbon sources are studies of Crp: among their glucose cultures are a *crp cyaA* double mutant (GSE156143) and
  Δ*crp* strains (GSE64848). With those in, the glycerol contrasts of three studies pointed in unrelated directions
  (cosines 0.30, 0.18 and -0.54 in the embedding); with wild type alone, where it can be computed, they agree (0.54, and
  0.74 in the expression changes), and the glycerol genes are induced alike (*glpK* +7.8 and +8.2 log2).
- **Acetate and pyruvate as the low end.** They are the gluconeogenic sources that several studies grew beside glucose,
  and their differences from glucose agree between studies and with each other (`colinearity`, below). Fitted with
  fumarate and succinate as well, the axis is the same (cosine of the two directions 0.99, scores r 0.99 over the
  atlas).
- **Every other carbon source only scored**, so that where it lies is a result.

Other definitions were tried and not kept: sugars against non-sugars (the "sugar" level was 91% glucose, and the other
sugars lay halfway along the axis, 0.43, although fitted at 0), glucose against any other source, and a separate
glycerol axis (with wild type alone there are 14 glycerol cultures, and however it was fitted the poor sources scored as
high on it as glycerol did).

## Where the carbon sources lie (`overview_fig_quality_by_compound`)

Median score of the cultures on each stated carbon source; only glucose, acetate and pyruvate were fitted.

| Carbon source | Median score | Samples (studies) | |
|---|---|---|---|
| glucose 6-phosphate | 1.03 | 3 (1) | scored |
| glucose | 0.99 | 183 (55) | fitted |
| N-acetylglucosamine | 0.90 | 2 (1) | scored |
| gluconate | 0.83 | 2 (1) | scored |
| sorbitol | 0.72 | 13 (4) | scored |
| fructose | 0.69 | 4 (2) | scored |
| xylose | 0.66 | 1 (1) | scored |
| glycerol | 0.50 | 14 (8) | scored |
| fumarate | 0.28 | 2 (1) | scored |
| glucarate | 0.26 | 2 (1) | scored |
| succinate | 0.21 | 2 (1) | scored |
| pyruvate | 0.18 | 4 (2) | fitted |
| 5-deoxyribose | 0.14 | 3 (1) | scored |
| ribose | 0.12 | 2 (1) | scored |
| acetate | 0.10 | 11 (6) | fitted |
| galactose | 0.01 | 4 (2) | scored |

The carbon sources the axis never saw fall in an order that makes sense: the rapidly used sugars beside glucose, glycerol
in the middle, the other organic acids and the slowly used sugars (galactose, ribose) at the low end. Read the order, not
a single position: most scored compounds are two or three cultures of one study, sorbitol splits (one study at 0.3, three
near 0.85), and glycerol spreads from 0.3 to 0.9 over its eight studies. Acetate and pyruvate themselves score 0.10 and
0.18, not 0, because each study is scored by a fit without it and there are seven such studies.

The axis is fitted on cultures in defined minimal medium and is not a reading of the carbon source of cultures in other
media: glucose cultures in minimal medium with a hydrolysate lie well away from the glucose end.

## How alike the compounds are (`colinearity_fig_compounds`, `colinearity_fig_contrasts`)

Every compound against the glucose cultures of its own study (two or more cultures on each side; 18 contrasts of 12
compounds in 6 studies), compared two ways: the cosine of the differences in the embedding (mean of the 8 seeds) and the
correlation of the log2 expression changes. Only pairs of contrasts from different studies are compared, since two
contrasts of one study share its glucose cultures. The rows of the heat maps are ordered by similarity (average-linkage
clustering of the mean of the two matrices, leaves in the best order).

- Acetate agrees with itself between studies (embedding 0.75, expression 0.73), pyruvate likewise (0.73, 0.60), and the
  two with each other (0.73, 0.55).
- Galactose, ribose, glucarate and 5-deoxyribose point the same way as acetate (0.59 to 0.84), which is why they lie at
  the low end of the axis without having been fitted.
- N-acetylglucosamine and gluconate are close to unrelated to that group (about 0 to 0.3): on these the cells stay
  close to glucose cultures.
- Glycerol is a moderate member of the poor group (0.3 to 0.5 in the embedding, 0.4 to 0.67 in expression).

## The drivers (`drivers_whole_*`, `drivers_by_study_*`)

The direction is that of the attribution (towards which end a unit moves the score); the number is the unit's change in
the data from the acids to glucose (log2). `~` marks a unit whose range over the seed and study draws holds 0.

| Set | Towards glucose | Towards the poor end |
|---|---|---|
| whole axis | `gcl`-`hyi` (-2.9), `rbsDACBKRZ` (-2.0), `xylFGH` (-2.4), `glxR` (-3.3), `allB` (-3.3), ribosomal protein operon (+0.5), `prpBCDE` (-4.2), `glcBGFED` (-3.3) | capsule `cps` (+0.6), `modABC` (-0.6), `cpxPQ` (-2.2), `zwf` (+1.2), `uhpTU` (-2.4), `ugpQCEAB` (-1.1) |
| by study, 5 studies | `gcl`-`hyi` (-3.4), `glxR` (-3.9), ribosomal protein operon (+0.8), `allB` (-3.7), `glcBGFED` (-3.5), `xylFGH` (-2.1), `prpBCDE` (-3.9), `rbsDACBKRZ` (-1.5) | `modABC` (-0.7~), `marRAB` (+0.5), `glnQPH` (-0.8), `dcuD` (-1.0), `ugpQCEAB` (-1.0), `ydiL` (-2.6) |

The two sets agree: the model places a culture towards glucose by the catabolite-repressed operons being low (glycolate
and glyoxylate use, allantoin, the methylcitrate cycle, the ribose and xylose transporters) and by the ribosomal protein
operon being a little higher.

## The responses (`responses_*`)

Within the 5 studies that hold both ends (33 samples), the log2 change from acetate or pyruvate to glucose.

| Higher on glucose | Higher on acetate or pyruvate | Modules (z against random sets, signed by the direction of their members) |
|---|---|---|
| `azuC` (+3.3), `azuR` (+3.1), `tsgA` (+3.0), `glnK` (+2.7), `ptsG`, `ybfA` (+2.6), `gpmM` (+2.4) | `actP`, `tnaA` (-4.9), `prpB`, `yjcH` (-4.8), `tnaC`, `prpD` (-4.5), `glcD` (-4.4), `acs` (-4.2) | Crp less active on glucose (-12.9; Crp-1 iModulon -10.9), Propionate -8.3; Ribosome +5.1, AllR +7.6, LsrR +7.1 |

This is catabolite repression and growth rate: Crp activation and the acetate, propionate and glycolate pathways on the
acids, the glucose transporter and the ribosome on glucose. Over all genes the response and the attribution are not
related (rank correlation -0.04): the model reads the axis from a small part of what responds.

Related: [oxygen_axis](../oxygen_axis/README.md), [temperature_axis](../temperature_axis/README.md); the calls the model has a
dimension for (growth phase, medium, lab strain) are in [model_figures](../model_figures/README.md).
