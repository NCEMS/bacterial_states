# Example: growth temperature as a dimension of the embedding

**Question.** Can the growth temperature, which the model has no call for, be read off the embedding as an ordered dimension,
and which genes move it?

```bash
conda activate ecoli_atlas
bash run.sh                  # axes, drivers (two sets, all 8 seeds), responses
bash run.sh axes             # one step: axes | drivers | responses (drivers and responses load the atlas counts, 5 GB)
MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
```

Everything is written to `atlas/`, each file named after its step:

| Files | Step | Content |
|---|---|---|
| `axis_temperature_scores.tsv`, `axis_temperature_summary.json`, `axis_temperature_distributions` | `ecoli_atlas axes` | the score of every atlas sample (scored by a fit without its study), the fit, the score by category |
| `drivers_across_atlas_*` | `ecoli_atlas drivers --contrast` | the genes the model uses, over the whole axis: its lowest against its highest fitted category |
| `drivers_within_study_*` | `ecoli_atlas drivers --within-study --by-study` | the same within the studies that hold two or more categories, with every study's values |
| `responses_*` | `ecoli_atlas responses --drivers` | how every gene's expression changes along the axis within those studies (the data alone), beside the attribution by study |

Every sample is scored by an axis fitted without its study; the axis is scaled so that its first fitted category has
median 0 and its last median 1, and before the fit every embedding column is divided by its SD over all atlas samples
(`axes --scale atlas`, the default).

The two driver sets answer different questions. The whole-axis set compares all samples of the two end categories,
which are mostly different studies, so it also ranks what differs between those studies. The by-study set starts each
study from its own mean profile and uses only the studies that hold both ends (9 studies). Axis drivers rest on fewer
studies than the drivers of the calls, and an axis that leans on the residual block also picks up what the residual
carries besides it (culture environment, strain, flagella).

## Results

Results of the run of 2026-12-17 on the current model (`outputs/models`).

| | |
|---|---|
| Fitted on | 20-30 °C: 233 samples (19 studies); 37 °C: 3,183 (246); 42 °C: 27 (4) |
| Held out, only scored | 15 °C: 31 samples (2 studies); 44 °C and above: 18 (1) |
| Medians on the axis | 15 °C -0.44, 20-30 °C 0.11, 37 °C 0.44, 42 °C 0.64, 44 °C 0.94: both held-out ends lie beyond the fitted range |
| Within-study pairs in order | 0.97 (mean of the 9 studies that hold two or more levels) |
| The score against the calls, 37 °C samples | r -0.35 with P(stationary), -0.20 with P(minimal), -0.17 with P(lab strain) |

Among the 37 °C samples the score follows the phase call more than it did with the earlier model (r -0.35, earlier
-0.12): stationary cultures score cooler. A group of samples can be placed on this axis; a single sample cannot be read
as a temperature.

**Drivers** (per level since 2026-12-17: the rank of the level within each study, not degrees). In the driver lists the direction is that of the attribution (towards which end a unit moves the score); the number is
the unit's change in the data along the axis (log2). `~` marks a unit whose range over the seed and study draws holds 0.

| Set | Towards warm | Towards cool |
|---|---|---|
| whole axis (`drivers_across_atlas_*`), 20-30 °C against 42 °C | `pdeI`-`dgcI` (+3.4), `cusCFBA` (+3.0~), `yghF`-`yghJ` (+2.8), `thiHGSFEC` (+1.8~), `eutKLCB` (+1.5), `yahD` (-2.7), `arn` (-1.3) | `cysMAWUP` (+0.8~), `metBLF` (+0.4~), `ygbE`-`cysD` (+1.0~), `cysHIJ` (+1.0~), `argD` (+1.4~), `ilv` (+1.4~) |
| by study, 9 studies (`drivers_within_study_*`), per level | `pdeI`-`dgcI` (+1.7), `yghF`-`yghJ` (+1.6), `eutKLCB` (+1.0), `kdp` (+0.7), `yahD` (-1.8), `ydeQRST` (+1.3), `cspG`-`cspA` (+0.9~) | `ycgZ`-`ymgC` (-1.2~), `znuCB` (+0.5), `sdh` (-0.9), `fim` (+1.2), `astEBDAC` (-0.9) |

The whole-axis set compares the 20-30 °C samples with the 42 °C samples, which are different studies: copper efflux and
the cysteine, methionine and branched-chain operons rank high there with ranges that hold 0, and they are not in the
by-study set. That is what differs between those studies, not temperature. `pdeI`-`dgcI`, `yghF`-`yghJ`, `eut` and
`yahD` lead both sets and change with temperature inside the studies.

**Temperature** (levels decided 2026-12-13). The levels come from `scripts/temperature_levels.py`, since they combine several
metadata columns: 37 °C is the untreated samples at 37 °C (3,183 samples, 246 studies); 20-30 °C the cultures at those
temperatures, grown there untreated or shifted there and adapted (233, 19); 15 °C (31, 2), 42 °C (27, 4) and 44 °C
(18, 1) the temperature shifts with exposure `adapted`. Colonies and biofilms are in no level. Median scores: 15 °C
-0.70, 20-30 °C 0.06, 37 °C 0.38, 42 °C 0.79, 44 °C 1.13.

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
- The drivers by study were made per degree in the run described here (`--within-x growth_temperature`: each of the 9
  studies with two or more temperatures against its own mean). Since 2026-12-17 they and the responses are made per
  level (20-30 °C, 37 °C, 42 °C: the rank of the level within each study), and the whole-axis set is written beside them. A contrast of the levels, which are mostly
  different studies, ranked what differs between those studies (copper efflux, cysteine and phosphate operons on
  top; the warm and the cool side unrelated, r 0.01). Within studies the units agree (the top 16 have the mean's sign
  in 92 to 100% of the study draws) and the known temperature-regulated genes move: `ompF` -1.5 log2 per 10 °C, `rcsA`
  -1.4, `csgB` -1.0, `bluF` -1.3 lower when warmer; `marA` +1.4, `rpoH` +0.6, `ibpB` +1.1 higher. `dnaK` and `groL`
  do not change over the whole range (-0.1, +0.1): cultures adapted to a temperature show no shock response. Seeds
  still weigh the units differently (rank correlation 0.47).
- Few studies carry the ends: 15 °C is mostly one study (GSE224463, which the model never saw), 44 °C is one
  (GSE140478, strains evolved for heat tolerance). GSE64021's 48 °C samples are left out: cells resuspended in a
  minimal medium at 48 °C, a shock without growth.

The levels table is `atlas/axis_temperature_metadata.tsv`. The responses in the table below are per degree (the earlier
run); they are small per degree and the heat-shock genes do not lead them. A short heat shock is the example
[axis_heat_shock](../axis_heat_shock/README.md).

The notes on the levels above were written with the earlier model; the medians and correlations in the table are the
current ones.

## Responses (`responses_*`)

Within the 9 studies that hold two or more levels (263 samples), the log2 change per level, mean of the studies.

| Largest responses, up | Largest responses, down | Modules (z against random sets, signed by the direction of their members) |
|---|---|---|
| `stpA` (+2.3), `pdeI` (+2.1), `yghG`, `borD`, `fimI`, `yddB` (+1.8), `yghF` (+1.7) | `yahD` (-1.8), `ibsC`, `ompF` (-1.7), `yceI` (-1.5), `yceJ`, `trpA`, `yibF` (-1.4) | RpoS iModulon -7.3, flagella less active (flagellar assembly -5.8, FliA -5.1); gcvB +5.9, Fimbriae +5.3, RstA +5.3 |

Cultures adapted to a temperature show no shock response: the heat-shock genes do not lead these responses. A short heat
shock is the example [axis_heat_shock](../axis_heat_shock/README.md). The levels table is
`atlas/axis_temperature_metadata.tsv`.

Related: [axis_oxygen](../axis_oxygen/README.md), [axis_carbon_source_quality](../axis_carbon_source_quality/README.md),
[axis_temperature](../axis_temperature/README.md); the calls the model
has a dimension for (growth phase, medium, lab strain) are in [model_figures](../model_figures/README.md).
