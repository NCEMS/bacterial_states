# Example: ordered categories as dimensions of the embedding, and the genes that move them

**Question.** Can oxygen and carbon source, which the model has no call for, be read off the embedding as ordered
dimensions (axes), and which genes move each axis?

```bash
conda activate ecoli_atlas
bash run.sh                  # ecoli_atlas axes (3 axes), then drivers --axis --gsea on each (all 8 seeds)
```

Every sample is scored by an axis fitted without its study; each axis is scaled so that its first fitted category has
median 0 and its last median 1. Held-out categories are only scored (an interpolation or extrapolation test).
Writes `axes/<axis>/` (score table, summary, figures) and `drivers/<axis>/` (as for the calls in
[atlas_model_figures](../atlas_model_figures/README.md), plus GO terms).

| Axis | Fitted on | Within-study pairs in order | Held-out categories (median) | Units that move it most |
|---|---|---|---|---|
| oxygen | aerobic, anaerobic fermentation | 0.96 (4 studies) | microaerobic 0.86, anaerobic respiration 0.80 (between the ends) | hydrogenases `hya`, `hyc`, `hydN` up; `sdh`, `cyo`, `fdo` down |
| carbon source (defined minimal, exponential) | sugar, non-sugar | 0.84 (9 studies) | — | `mgl`-`galS`, `ytfQ`, `acs`, `sdh`, `glpKF`, `lsr`, `prp` towards non-sugar; capsule (`cps`), `glnGL`, `ptsG` towards sugar |
| glycerol (defined minimal) | other carbon sources, glycerol | 0.73 (4 studies) | — | `glpKF`, `glpABC`, `glpQT`, `glpD` up; hydrogenase 1 (`hya`) and flagella (`flg`, `fli`) down |

Axis drivers rest on fewer studies than the drivers of the calls (oxygen: 55 samples in 10 studies), so read them with
`study_in_top`; an axis that leans on the residual block also picks up what the residual carries besides it (culture
environment, strain, flagella).

Growth phase, medium and lab strain have their own dimension in the embedding, the model's calls; the genes that move
those are in [atlas_model_figures](../atlas_model_figures/README.md).
