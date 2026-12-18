# Example: growth temperature as a dimension of the embedding

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file
> named after its step). The numbers are from runs on the model bundle before 2026-12-17 and are replaced when the
> example is rerun on the current one.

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
| `axis_temperature_scores.tsv`, `axis_temperature_summary.json`, `axis_fig_axis_temperature_distributions` | `ecoli_atlas axes` | the score of every atlas sample (scored by a fit without its study), the fit, the score by category |
| `drivers_whole_*` | `ecoli_atlas drivers --contrast` | the genes the model uses, over the whole axis: its lowest against its highest fitted category |
| `drivers_by_study_*` | `ecoli_atlas drivers --within-study --by-study` | the same within the studies that hold two or more categories, with every study's values |
| `responses_*` | `ecoli_atlas responses --drivers` | how every gene's expression changes along the axis within those studies (the data alone), beside the attribution by study |

Every sample is scored by an axis fitted without its study; the axis is scaled so that its first fitted category has
median 0 and its last median 1, and before the fit every embedding column is divided by its SD over all atlas samples
(`axes --scale atlas`, the default).

The two driver sets answer different questions. The whole-axis set compares all samples of the two end categories,
which are mostly different studies, so it also ranks what differs between those studies. The by-study set starts each
study from its own mean profile and uses only the studies that hold both ends (9 studies). Axis drivers rest on fewer
studies than the drivers of the calls, and an axis that leans on the residual block also picks up what the residual
carries besides it (culture environment, strain, flagella).

## The axis and its drivers (earlier bundle)

| Axis | Fitted on | Within-study pairs in order | Held-out categories (median) | Units that move it most |
|---|---|---|---|---|
| temperature | 20-30 °C, 37 °C, 42 °C | 0.95 (9 studies) | 15 °C -0.70 (below the cool level), 44 °C 1.13 (above the warmest) | within studies, per degree: `yghF`-`yghJ`, `pdeI`-`dgcI`, `ytiC`-`iraD`, `marRAB`, `kdp` up; ribosomal proteins, flagella (`flg`, `fli`), `trp`, `mla` down |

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

The levels table is `atlas/axis_metadata_temperature.tsv`. The responses in the table below are per degree (the earlier
run); they are small per degree and the heat-shock genes do not lead them. A short heat shock is the example
[atlas_heat_shock](../atlas_heat_shock/README.md).

## Responses (earlier bundle)

Within every study that holds two or more of the axis's categories, the log2 change per step, and the mean of the
studies. No model is run, so these are not the drivers: a gene can respond without moving the axis. The modules are
scored with the direction of their members (activated targets and positive-weight genes +1, repressed targets and
negative-weight genes -1): positive is a more active regulator or iModulon.

| Axis | Studies with the contrast (samples) | Largest responses, up | Largest responses, down | Modules (z against random sets) |
|---|---|---|---|---|
| temperature, per degree | 9 (263) | *stpA* (+0.21 log2 per degree), *pdeI-dgcI*, *borD*, *appY*, *hchA* | *yahD*, *ibsC*, *ompF*, *rcsA*, *sra* (-0.13 to -0.19) | flagella less active (FliA -6.4, flagellar assembly -7.4); TCA cycle down; the RpoS iModulon falls (-8.8) but its range holds 0 |

Related: [atlas_oxygen_axis](../atlas_oxygen_axis/README.md), [atlas_carbon_source_axis](../atlas_carbon_source_axis/README.md),
[atlas_glycerol_axis](../atlas_glycerol_axis/README.md), [atlas_temperature_axis](../atlas_temperature_axis/README.md); the calls the model
has a dimension for (growth phase, medium, lab strain) are in [atlas_model_figures](../atlas_model_figures/README.md).
