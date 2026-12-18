# Example: urinary tract infection against urine culture (GSE128997)

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one.

**Question.** For the same patient isolate, how does the atlas read the sample taken from the patient against the
isolate grown in urine? GSE128997 is a study the model was not trained on (a forced TEST study): 13 patients, each
with one sample from the infection and one urine culture of the isolate (`samples.csv`).

```bash
conda activate ecoli_atlas
bash run.sh
```

`run.sh` makes the study's calls with every seed (`ecoli_atlas extract`, `atlas/extract_*`), places the samples on the atlas's
growth-phase and medium dimensions fitted without the study (`ecoli_atlas axes`, `atlas/axis_*`), and runs the paired
test of `ecoli_atlas casestudy uti` (`atlas/casestudy_*`). The figures are those of the
[GSE67402 example](../ingest_atlas_GSE67402_growth_starvation_time_course/README.md), with one line per patient from the urine
culture (white) to the sample from the patient (black) where that example has one per replicate
through time.

**Result (run 2026-12-13): the atlas reads the infection as growth in a richer medium, in every patient.**

| | Urine culture | Sample from the patient |
|---|---|---|
| Medium call | 11 minimal, 2 rich | 13 rich |
| Phase call | 12 exponential, 1 stationary | 13 exponential |
| Lab strain call | 13 non-lab | 13 non-lab |
| Medium dimension (median; complex 0, defined minimal 1) | 0.63 | -0.04 |
| Growth-phase dimension (median; mid exponential about 0.15, stationary about 1.15) | 0.29 | 0.17 |

- **Medium.** All eight seeds call every sample from a patient rich. The urine cultures are called minimal, seven of
  them by all eight seeds and six with split votes (`atlas/axis_fig_heads_seed_votes`): urine is neither a broth nor
  a defined minimal medium. On the medium dimension the sample from the patient is below its own culture in 13 of 13
  patients (`fig_axes_phase_by_medium`: thirteen nearly parallel lines from the defined-minimal samples of the atlas
  down into the complex-medium ones).
- **Growth phase.** Both sides are exponential (one urine culture, HM01, is called stationary by the bundle and by 3
  of the 8 seeds), and the sample from the patient is further towards exponential growth than its culture in 13 of 13
  patients.
- **Lab strain.** Every sample is called a non-laboratory strain by every seed, as clinical isolates should be.
- **Paired test** (`atlas/casestudy_*`, `casestudy_uti_metrics.json`): with the samples centred per patient and each patient scored
  on a direction of the embedding fitted without it, the sample from the patient is above its culture in 13 of 13
  patients (sign test and Wilcoxon p = 1.2e-4). Two conditions this different are expected to separate; the calls
  above say what the difference is.

**What is not growth state or medium?** Little that these methods can show (exploration, not part of `run.sh`).
The two call dimensions hold a tenth of the paired change of the embedding, but the rest is growth state too: the
directions in which the cultures of other studies move with growth phase, along time courses and between media
(six directions of the whole embedding, fitted without this study) hold three quarters of it, against a quarter for
six random directions. The genes the model moves for what remains are cold-shock genes, higher in the samples from
patients (`cspA`, `cspG`, `cspH`, `deaD`, `lpxP`: most likely the handling of the urine samples), ribosomal proteins
(growth, not fully taken off) and, lower in the patient, sugar transport and acetate use (`mal`, `mgl`, `xyl`, `acs`,
`aceBA`), the scavenging of a culture short of carbon. No infection-specific programme (envelope stress, iron uptake,
fimbriae) stands out. A pathway analysis of the genes along the paired direction was part of this example and was
taken out for that reason: its sets (translation and ribosomes towards the patient; RpoS, Crp and the TCA cycle towards
the culture) restate the difference in growth.

**Limits.** One study and 13 patients. The cultures were grown in urine in the laboratory, so "culture" here is one
condition, and the atlas has few samples like it. That a sample from a patient looks like fast growth in a rich
medium says what the expression state resembles, not that the bladder is a rich broth.
