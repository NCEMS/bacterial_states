# Example: oxygen as a dimension of the embedding

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file
> named after its step). The numbers are from runs on the model bundle before 2026-12-17 and are replaced when the
> example is rerun on the current one.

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
| `axis_oxygen_scores.tsv`, `axis_oxygen_summary.json`, `axis_fig_axis_oxygen_distributions` | `ecoli_atlas axes` | the score of every atlas sample (scored by a fit without its study), the fit, the score by category |
| `drivers_whole_*` | `ecoli_atlas drivers --contrast` | the genes the model uses, over the whole axis: its lowest against its highest fitted category |
| `drivers_by_study_*` | `ecoli_atlas drivers --within-study --by-study` | the same within the studies that hold two or more categories, with every study's values |
| `responses_*` | `ecoli_atlas responses --drivers` | how every gene's expression changes along the axis within those studies (the data alone), beside the attribution by study |

Every sample is scored by an axis fitted without its study; the axis is scaled so that its first fitted category has
median 0 and its last median 1, and before the fit every embedding column is divided by its SD over all atlas samples
(`axes --scale atlas`, the default).

The two driver sets answer different questions. The whole-axis set compares all samples of the two end categories,
which are mostly different studies, so it also ranks what differs between those studies. The by-study set starts each
study from its own mean profile and uses only the studies that hold both ends (4 of the oxygen studies). Axis drivers rest on fewer
studies than the drivers of the calls, and an axis that leans on the residual block also picks up what the residual
carries besides it (culture environment, strain, flagella).

## The axis and its drivers (earlier bundle)

| Axis | Fitted on | Within-study pairs in order | Held-out categories (median) | Units that move it most |
|---|---|---|---|---|
| oxygen | aerobic, low oxygen (anaerobic fermentation, anaerobic respiration and microaerobic growth as one level) | 0.97 (4 studies) | none | hydrogenases `hya`, `hyc`, `hydN`, `hyp`, nitrate reductase `nar` up; `sdh`, `cyo`, `fdo` down |

**Oxygen** (levels decided 2026-12-13). One low-oxygen level: scored as held-out levels between aerobic growth and fermentation,
microaerobic growth (9 samples, one study) and anaerobic respiration (9, two studies) lay at the fermentation end
(0.86 and 0.80, fermentation 0.93), not between, so the embedding shows oxygen or the lack of it and no gradation.
Within the level the medians are still close: fermentation 0.96, anaerobic respiration 0.78, microaerobic 0.81
(aerobic -0.02). The microaerobic study, GSE189154, is one the model never trained on (TEST), and its scores are made
by an axis fitted without it: its aerobic samples are at 0.26 and its microaerobic ones at 0.81. Among the aerobic
samples the score follows the phase call somewhat (r -0.26) and the medium call hardly (-0.07).

The responses are the known physiology: the anaerobic respiration and formate hydrogenlyase genes up and the aerobic
respiration and TCA cycle genes down without oxygen. They rest on four studies, so their ranges are coarse.

## Responses (earlier bundle)

Within every study that holds two or more of the axis's categories, the log2 change per step, and the mean of the
studies. No model is run, so these are not the drivers: a gene can respond without moving the axis. The modules are
scored with the direction of their members (activated targets and positive-weight genes +1, repressed targets and
negative-weight genes -1): positive is a more active regulator or iModulon.

| Axis | Studies with the contrast (samples) | Largest responses, up | Largest responses, down | Modules (z against random sets) |
|---|---|---|---|---|
| oxygen, aerobic to low oxygen | 4 (68) | *hycBA*, *hycC*, *fdnGHI*, *narKGHJI*, *hdeD*, *ytfE* (+2.9 to +3.5 log2) | *sodA* (-4.1), *aldA*, *cusCFBA*, *acs*, *cyoABCDE*, *sdh* (-2.8 to -3.5) | ArcA more active (+8.1), FDH-N/NRA (+9.7), Microaerobic (+7.9) and FHL (+7.7) iModulons up; Crp less active (-10.8); TCA cycle down (-7.8) |

Related: [atlas_oxygen_axis](../atlas_oxygen_axis/README.md), [atlas_carbon_source_axis](../atlas_carbon_source_axis/README.md),
[atlas_glycerol_axis](../atlas_glycerol_axis/README.md), [atlas_temperature_axis](../atlas_temperature_axis/README.md); the calls the model
has a dimension for (growth phase, medium, lab strain) are in [atlas_model_figures](../atlas_model_figures/README.md).
