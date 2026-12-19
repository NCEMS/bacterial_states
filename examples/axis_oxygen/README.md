# Example: oxygen as a dimension of the embedding

**Question.** Can oxygen, which the model has no call for, be read off the embedding as an ordered dimension, and which genes
move it?

```bash
conda activate ecoli_atlas
bash run.sh                  # axes, drivers (two sets, all 8 seeds), responses
bash run.sh axes             # one step: axes | drivers | responses (drivers and responses load the atlas counts, 5 GB)
MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
```

Everything is written to `atlas/`, each file named after its step:

| Files | Step | Content |
|---|---|---|
| `axis_oxygen_scores.tsv`, `axis_oxygen_summary.json`, `axis_oxygen_distributions` | `ecoli_atlas axes` | the score of every atlas sample (scored by a fit without its study), the fit, the score by category |
| `drivers_across_atlas_*` | `ecoli_atlas drivers --contrast` | the genes the model uses, over the whole axis: its lowest against its highest fitted category |
| `drivers_within_study_*` | `ecoli_atlas drivers --within-study --by-study` | the same within the studies that hold two or more categories, with every study's values |
| `responses_*` | `ecoli_atlas responses --drivers` | how every gene's expression changes along the axis within those studies (the data alone), beside the attribution by study |

Every sample is scored by an axis fitted without its study; the axis is scaled so that its first fitted category has
median 0 and its last median 1, and before the fit every embedding column is divided by its SD over all atlas samples
(`axes --scale atlas`, the default).

The two driver sets answer different questions. The whole-axis set compares all samples of the two end categories,
which are mostly different studies, so it also ranks what differs between those studies. The by-study set starts each
study from its own mean profile and uses only the studies that hold both ends (4 of the oxygen studies). Axis drivers rest on fewer
studies than the drivers of the calls, and an axis that leans on the residual block also picks up what the residual
carries besides it (culture environment, strain, flagella).

## Results

Results of the run of 2026-12-17 on the current model (`outputs/models`).

| | |
|---|---|
| Fitted on | 3,172 aerobic samples (200 studies) and 73 low-oxygen samples (13 studies) |
| Medians on the axis | aerobic -0.02, low oxygen 0.78 |
| Within-study pairs in order | 0.97 (mean of the 4 studies that hold both levels) |
| The score against the calls, aerobic samples | r -0.07 with P(stationary), +0.09 with P(minimal), -0.20 with P(lab strain) |

**Drivers.** In the driver lists the direction is that of the attribution (towards which end a unit moves the score); the number is
the unit's change in the data along the axis (log2). `~` marks a unit whose range over the seed and study draws holds 0.

| Set | Towards low oxygen | Towards aerobic |
|---|---|---|
| whole axis (`drivers_across_atlas_*`) | `hyaA`-`appA` (+2.6), `hycFED` (+3.3), `hycBA` (+4.2), `cyoEDCBA` (-2.9), the `gadE` unit (+2.4), `srlA`-`gutQ` (-1.5), `nan` (-1.3) | flagella `flg` (-0.2) and `fli` (-0.3), `marRAB` (-0.6), `thiHGSFEC` (+0.6), `ent` (0.0), `nrdHIEF` (-0.4) |
| by study, 4 studies (`drivers_within_study_*`) | `hyaA`-`appA` (+2.5), the `gadE` unit (+2.5), `hycFED` (+2.3), `hycBA` (+3.4), `cyoEDCBA` (-2.8), `oppABCDF` (+1.9), `hyb` (+1.3) | capsule `cps` (+0.2~), `rbs` (-1.3), `yjhGHI` (-1.0~), `idnOD` (-1.2~), `modABC` (+0.2~), `cysMAWUP` (-0.4~) |

Both sets are led by the hydrogenases going up and cytochrome bo oxidase going down. They differ on the aerobic side:
over the whole axis the flagella, `marRAB` and iron and thiamine operons count towards aerobic although they hardly
change with oxygen inside a study, which is what differs between the aerobic and the low-oxygen studies; within the four
studies that side is mostly units whose range holds 0.

**Oxygen** (levels decided 2026-12-13). One low-oxygen level: scored as held-out levels between aerobic growth and fermentation,
microaerobic growth (9 samples, one study) and anaerobic respiration (9, two studies) lay at the fermentation end
(0.86 and 0.80, fermentation 0.93), not between, so the embedding shows oxygen or the lack of it and no gradation.
Within the level the medians are still close: fermentation 0.96, anaerobic respiration 0.78, microaerobic 0.81
(aerobic -0.02). The microaerobic study, GSE189154, is one the model never trained on (TEST), and its scores are made
by an axis fitted without it: its aerobic samples are at 0.26 and its microaerobic ones at 0.81. Among the aerobic
samples the score follows the phase call somewhat (r -0.26) and the medium call hardly (-0.07).

The responses are the known physiology: the anaerobic respiration and formate hydrogenlyase genes up and the aerobic
respiration and TCA cycle genes down without oxygen. They rest on four studies, so their ranges are coarse.

The note on the levels above was written with the earlier model (its medians and correlations are of that model); the
table at the top of this section has the current values.

## Responses (`responses_*`)

Within the 4 studies that hold both levels (68 samples), the log2 change from aerobic to low oxygen, mean of the studies.
No model is run, so these are not the drivers: a gene can respond without moving the axis.

| Largest responses, up | Largest responses, down | Modules (z against random sets, signed by the direction of their members) |
|---|---|---|
| `yoaG` (+4.1), `hyaB` (+3.7), `yeaR`, `hycA` (+3.6), `narI`, `hdeD` (+3.5), `narJ` (+3.4), `hycC` (+3.3) | `sodA`, `acs` (-4.1), `cusC` (-4.0), `cusB`, `mglB` (-3.7), `cusF` (-3.6), `aldA`, `malK` (-3.5) | FDH-N/NRA iModulon +9.7, ArcA more active (+8.1), Microaerobic +7.9, AppY +7.7; Crp less active (-10.8), TCA cycle down (-7.8) |

The responses are the known physiology: anaerobic respiration and formate hydrogenlyase genes up, aerobic respiration
and the TCA cycle down. They rest on four studies, so their ranges are coarse. Of the genes whose response range excludes
0, 986 are read by the model in the direction of their change and 407 against it (`responses_oxygen_summary.json`), and
over all genes the response and the attribution are hardly related (rank correlation 0.10): the model reads the axis
from a small part of what responds.

Related: [axis_oxygen](../axis_oxygen/README.md), [axis_carbon_source_quality](../axis_carbon_source_quality/README.md),
[axis_temperature](../axis_temperature/README.md); the calls the model
has a dimension for (growth phase, medium, lab strain) are in [model_figures](../model_figures/README.md).
