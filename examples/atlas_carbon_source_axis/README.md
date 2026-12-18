# Example: carbon source (sugar against non-sugar) as a dimension of the embedding

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file
> named after its step). The numbers are from runs on the model bundle before 2026-12-17 and are replaced when the
> example is rerun on the current one.

**Question.** Can the carbon source of a culture in minimal medium be read off the embedding, and which genes move that axis?

```bash
conda activate ecoli_atlas
bash run.sh                  # axes, drivers (two sets, all 8 seeds), responses
bash run.sh axes             # one step: axes | drivers | responses (drivers and responses load the atlas counts, 5 GB)
MODELS=<bundle> ATLAS_OUT=<folder> bash run.sh     # another model bundle, another output folder (default: atlas/)
```

Everything is written to `atlas/`, each file named after its step:

| Files | Step | Content |
|---|---|---|
| `axis_carbon_scores.tsv`, `axis_carbon_summary.json`, `axis_fig_axis_carbon_distributions` | `ecoli_atlas axes` | the score of every atlas sample (scored by a fit without its study), the fit, the score by category |
| `drivers_whole_*` | `ecoli_atlas drivers --contrast` | the genes the model uses, over the whole axis: its lowest against its highest fitted category |
| `drivers_by_study_*` | `ecoli_atlas drivers --within-study --by-study` | the same within the studies that hold two or more categories, with every study's values |
| `responses_*` | `ecoli_atlas responses --drivers` | how every gene's expression changes along the axis within those studies (the data alone), beside the attribution by study |

Every sample is scored by an axis fitted without its study; the axis is scaled so that its first fitted category has
median 0 and its last median 1, and before the fit every embedding column is divided by its SD over all atlas samples
(`axes --scale atlas`, the default). The carbon-source axis is fitted on cultures in minimal medium only: with the columns divided by the SD of those
samples instead, the medium dimension, which hardly varies among them, is blown up and the scores of samples in other
media follow the medium call. (r -0.95 with the SD of the fitted samples; 0.03 with the default).

The two driver sets answer different questions. The whole-axis set compares all samples of the two end categories,
which are mostly different studies, so it also ranks what differs between those studies. The by-study set starts each
study from its own mean profile and uses only the studies that hold both ends (9 studies). Axis drivers rest on fewer
studies than the drivers of the calls, and an axis that leans on the residual block also picks up what the residual
carries besides it (culture environment, strain, flagella).

## The axis and its drivers (earlier bundle)

| Axis | Fitted on | Within-study pairs in order | Held-out categories (median) | Units that move it most |
|---|---|---|---|---|
| carbon source (defined minimal, exponential) | sugar, non-sugar | 0.85 (9 studies) | — | `mgl`-`galS`, `ytfQ`, `acs`, `sdh`, `glpKF`, `lsr`, `prp` towards non-sugar; capsule (`cps`), `glnGL`, `ptsG` towards sugar |

The responses are the known physiology: Crp activation and the acetate, propionate and glycolate pathways on
non-sugars.

## Responses (earlier bundle)

Within every study that holds two or more of the axis's categories, the log2 change per step, and the mean of the
studies. No model is run, so these are not the drivers: a gene can respond without moving the axis. The modules are
scored with the direction of their members (activated targets and positive-weight genes +1, repressed targets and
negative-weight genes -1): positive is a more active regulator or iModulon.

| Axis | Studies with the contrast (samples) | Largest responses, up | Largest responses, down | Modules (z against random sets) |
|---|---|---|---|---|
| carbon, sugar to non-sugar | 9 (142) | *acs*, *tnaCAB*, *prpBCDE*, *aldA*, *glpKF*, *glcBGFED* (+2.0 to +3.0) | *ptsG* (-1.7), *gpmM*, *psiE* | Crp more active (+11.8; Crp-1 iModulon +10.3); Acetate, Propionate and Glycolate iModulons up; glyoxylate and methylcitrate cycles up |

Related: [atlas_oxygen_axis](../atlas_oxygen_axis/README.md), [atlas_carbon_source_axis](../atlas_carbon_source_axis/README.md),
[atlas_glycerol_axis](../atlas_glycerol_axis/README.md), [atlas_temperature_axis](../atlas_temperature_axis/README.md); the calls the model
has a dimension for (growth phase, medium, lab strain) are in [atlas_model_figures](../atlas_model_figures/README.md).
