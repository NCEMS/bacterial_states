# Example: ordered categories as dimensions of the embedding, and the genes that move them

**Question.** Can oxygen, carbon source and temperature, which the model has no call for, be read off the embedding as
ordered dimensions (axes), and which genes move each axis?

```bash
conda activate ecoli_atlas
bash run.sh                  # ecoli_atlas axes (4 axes), then drivers --axis --gsea on each (all 8 seeds)
```

Every sample is scored by an axis fitted without its study; each axis is scaled so that its first fitted category has
median 0 and its last median 1. Held-out categories are only scored (an interpolation or extrapolation test) and have
an asterisk in `fig_axis_<name>_distributions` (the score of every sample by category; grey: training samples, black:
samples the model was not fitted on, red bar: the median).
Writes `axes/<axis>/` (score table, summary, figures) and `drivers/<axis>/` (as for the calls in
[atlas_model_figures](../atlas_model_figures/README.md), plus GO terms).

| Axis | Fitted on | Within-study pairs in order | Held-out categories (median) | Units that move it most |
|---|---|---|---|---|
| oxygen | aerobic, low oxygen (anaerobic fermentation, anaerobic respiration and microaerobic growth as one level) | 0.97 (4 studies) | none | hydrogenases `hya`, `hyc`, `hydN`, `hyp`, nitrate reductase `nar` up; `sdh`, `cyo`, `fdo` down |
| carbon source (defined minimal, exponential) | sugar, non-sugar | 0.84 (9 studies) | — | `mgl`-`galS`, `ytfQ`, `acs`, `sdh`, `glpKF`, `lsr`, `prp` towards non-sugar; capsule (`cps`), `glnGL`, `ptsG` towards sugar |
| glycerol (defined minimal) | other carbon sources, glycerol | 0.73 (4 studies) | — | `glpKF`, `glpABC`, `glpQT`, `glpD` up; hydrogenase 1 (`hya`) and flagella (`flg`, `fli`) down |
| temperature | 20-30 °C, 37 °C, 42 °C | 0.95 (9 studies) | 15 °C -0.70 (below the cool level), 44 °C 1.13 (above the warmest) | within studies, per degree: `yghF`-`yghJ`, `pdeI`-`dgcI`, `ytiC`-`iraD`, `marRAB`, `kdp` up; ribosomal proteins, flagella (`flg`, `fli`), `trp`, `mla` down |

Axis drivers rest on fewer studies than the drivers of the calls (oxygen: 73 samples in 13 studies), so read them with
`study_in_top`; an axis that leans on the residual block also picks up what the residual carries besides it (culture
environment, strain, flagella).

**Oxygen** (run 2026-12-13). One low-oxygen level: scored as held-out levels between aerobic growth and fermentation,
microaerobic growth (9 samples, one study) and anaerobic respiration (9, two studies) lay at the fermentation end
(0.86 and 0.80, fermentation 0.93), not between, so the embedding shows oxygen or the lack of it and no gradation.
Within the level the medians are still close: fermentation 0.98, anaerobic respiration 0.78, microaerobic 0.81
(aerobic -0.03). The microaerobic study, GSE189154, is one the model never trained on (TEST), and its scores are made
by an axis fitted without it: its aerobic samples are at 0.27 and its microaerobic ones at 0.81. Among the aerobic
samples the score follows the phase call somewhat (r -0.26) and the medium call hardly (-0.05).

**Temperature** (run 2026-12-13). The levels come from `scripts/temperature_levels.py`, since they combine several
metadata columns: 37 °C is the untreated samples at 37 °C (3,183 samples, 246 studies); 20-30 °C the cultures at those
temperatures, grown there untreated or shifted there and adapted (233, 19); 15 °C (31, 2), 42 °C (27, 4) and 44 °C
(18, 1) the temperature shifts with exposure `adapted`. Colonies and biofilms are in no level. Median scores: 15 °C
-0.70, 20-30 °C 0.06, 37 °C 0.37, 42 °C 0.79, 44 °C 1.13.

- One dial. A cold and a heat axis fitted apart were largely the same direction with opposite sign, and one axis
  orders 15 to 44 °C, with both ends, which it was not fitted on, beyond the fitted range.
- One cool level by temperature. Levels for cultures shifted to 21-23 °C and for cultures grown at 30 °C, fitted
  apart, were not told apart by the axis (AUROC 0.53), and how a culture came to its temperature is not a distinction
  to build the axis on. Colonies and biofilms are left out everywhere: most cultures grown at 20-28 °C are these, and
  an axis fitted with them follows the growth state (r 0.38 with the phase call among the 37 °C samples).
- The 37 °C samples spread from 0.16 to 0.52 (quartiles) and the cool ones from -0.13 to 0.25 (AUROC 0.75 between
  the two levels, 0.85 between 37 and 42 °C): a group of samples can be placed, a single sample cannot be read as a
  temperature. Two 37 °C studies differ on this axis (SD of the study means 0.18) by more than half of what separates
  the cool level from 37 °C.
- Among the 37 °C samples the score follows the phase call a little (r -0.12) and the medium call somewhat more
  (-0.19: cultures in rich medium score lower). The samples with no temperature in the metadata sit at the 37 °C level
  (0.38).
- The drivers are made within studies (`drivers --within-study --within-x growth_temperature`: each of the 9 studies
  with two or more temperatures against its own mean, per degree). A contrast of the levels, which are mostly
  different studies, ranked what differs between those studies (copper efflux, cysteine and phosphate operons on
  top; the warm and the cool side unrelated, r 0.01). Within studies the units agree (the top 16 have the mean's sign
  in 92 to 100% of the study draws) and the known temperature-regulated genes move: `ompF` -1.5 log2 per 10 °C, `rcsA`
  -1.4, `csgB` -1.0, `bluF` -1.3 lower when warmer; `marA` +1.4, `rpoH` +0.6, `ibpB` +1.1 higher. `dnaK` and `groL`
  do not change over the whole range (-0.1, +0.1): cultures adapted to a temperature show no shock response. Seeds
  still weigh the units differently (rank correlation 0.47).
- Few studies carry the ends: 15 °C is mostly one study (GSE224463, which the model never saw), 44 °C is one
  (GSE140478, strains evolved for heat tolerance). GSE64021's 48 °C samples are left out: cells resuspended in a
  minimal medium at 48 °C, a shock without growth.

Growth phase, medium and lab strain have their own dimension in the embedding, the model's calls; the genes that move
those are in [atlas_model_figures](../atlas_model_figures/README.md).
