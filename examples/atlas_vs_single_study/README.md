# Example: what the atlas adds to one study's DESeq2 analysis

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`: `deseq_<condition>/`, `tables_*`, `figures_*`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one.

**Question.** A lab that compares two conditions runs DESeq2 on its own samples. What does the atlas give beyond that:
do the genes of one study hold in the next, can a sample be placed without a control from the same lab, and does a
score for one condition also follow others?

```bash
bash ../atlas_temperature_axis/run.sh axes             # once: these two axes are the atlas's scores
bash ../atlas_oxygen_axis/run.sh axes                  #       for two of the conditions
conda activate ecoli_ingest; bash run.sh deseq         # DESeq2 on every study alone -> atlas/deseq_<condition>/
conda activate ecoli_atlas;  bash run.sh               # the comparison and the figure -> atlas/tables_*, atlas/figures_*
```

Two steps, because DESeq2 (R) is in the inGEST environment and the model in the ATLAS one.

**Design.** Three conditions (`scripts/conditions.py`). For each, the studies of the atlas that hold both sides of the
contrast, with at least two samples on each, are taken one at a time as "the new study"; everything that predicts
it is made without it (`scripts/compare.py`).

| Condition | Contrast | Studies | New to the model (TEST or projected) |
|---|---|---|---|
| temperature | neighbouring temperatures of a study, per 10 °C (untreated, grown there or adapted; 20 to 44 °C; no colonies or biofilms) | 9 (10 pairs) | 3 |
| growth phase | mid exponential → stationary (not late stationary), untreated | 10 | 2 |
| oxygen | aerobic → anaerobic or microaerobic | 5 | 1 |

Three sources are compared:

- **one other study**: DESeq2 on that study alone (`scripts/run_deseq.R`: high against low, strain in the design
  where a study has several strains on both sides), as its authors would have run it. One value per other study; the
  figure shows their mean.
- **meta-analysis**: the mean of the other studies' DESeq2 results, every study counting once. This is what the atlas
  has to beat: it needs no model, only somebody who collects and analyses all the studies.
- **atlas**: for genes, the model's decoder (the new study's low samples moved along the direction of the embedding
  that the other studies show for the condition); for samples, the atlas's own score for the condition, made without
  the sample's study (the phase call out of fold, or the axis of [atlas_temperature_axis](../atlas_temperature_axis/README.md) or
  [atlas_oxygen_axis](../atlas_oxygen_axis/README.md)).

Writes `atlas/tables_<condition>_{genes,samples,specificity}.tsv`, `atlas/tables_<condition>_summary.txt` and
`atlas/figures_fig_atlas_vs_single_study` (a column per condition, a point per held-out study, the line at the mean).

| Measure (mean over the held-out studies; run 2026-12-13) | Source | temperature | growth phase | oxygen |
|---|---|---|---|---|
| Genes a single study calls (DESeq2, padj < 0.05) | | 1,156 to 3,844 | 1,143 to 4,406 | 854 to 2,889 |
| **A.** Correlation with the held-out study's fold changes | one other study | 0.18 | 0.37 | 0.20 |
| | meta-analysis | 0.30 | 0.56 | 0.32 |
| | atlas | 0.32 | 0.63 | 0.32 |
| **A.** Direction right on its strong genes (padj < 0.05, \|log2 FC\| ≥ 1) | one other study | 0.62 | 0.72 | 0.60 |
| | meta-analysis | 0.69 | 0.82 | 0.64 |
| | atlas | 0.71 | 0.85 | 0.67 |
| **B.** Placing its samples without a control (AUROC against the other studies' samples) | one other study | 0.64 | 0.92 | 0.72 |
| | meta-analysis | 0.78 | 0.96 | 0.82 |
| | atlas | 0.79 | 0.96 | 0.87 |
| **C.** Specificity: \|r\| with another variable among baseline samples (lower is better) | one other study | 0.59 | 0.29 | 0.40 |
| | meta-analysis | 0.61 | 0.37 | 0.60 |
| | atlas | 0.19 | 0.08 | 0.26 |

B is the mean of the two directions a study has (its high samples against the others' low ones and the reverse; for
temperature its cooler and its warmer samples against the others' 37 °C samples). C is the larger of two correlations:
with the phase call and the medium call (temperature, oxygen), the medium call and the temperature axis (growth
phase).

**What it shows.**

- **One study is a poor guide to the next** unless the effect is as large as growth phase: for temperature and
  oxygen, another lab's DESeq2 result gets the direction of this lab's strong genes right 60 to 62% of the time, with
  thousands of genes called significant in each.
- **Putting studies together is what helps**, and for genes the atlas does that about as well as a meta-analysis made
  by hand: ahead for growth phase (0.63 against 0.56 in the correlation), level for temperature and oxygen. With 5 to
  10 studies the two cannot be told apart: which is ahead for temperature and oxygen changes with the mean or the
  median over the studies.
- **With a control from the same study** the atlas's score and the meta-analysis signature separate the two sides
  (AUROC 0.95 to 0.98 and 0.89 to 0.99, in `_summary.txt`), so the atlas adds little there. Without one, a single
  study's signature is weak (0.64 and 0.72 for temperature and oxygen). The atlas is ahead of the meta-analysis for
  oxygen (0.87 against 0.82; 0.86 against 0.71 for the low-oxygen samples) and for temperatures above 37 °C (0.99
  against 0.85; two studies); for temperatures below 37 °C (0.76 against 0.74) and for growth phase the two are level.
- **The steady gain is specificity.** A signature made of DESeq2 genes, from one study or from many, follows growth
  phase and medium (|r| 0.4 to 0.6 for temperature and oxygen): it would read a stationary culture as a change of
  temperature. Within a lab the condition and the growth state change together, and averaging labs keeps what they
  share. The atlas's score is fitted over hundreds of studies of every phase and medium and follows them least
  (temperature 0.19, growth phase 0.08; oxygen 0.26, where dense cultures do run short of oxygen).

**Limits.**

- Few studies: 5 for oxygen (each predicted from four others), 2 above 37 °C. The points in the figure spread widely.
- The embedding was trained with the training-pool studies (for the phase call with their labels; the phase score
  used here is out of fold). Only the studies new to the model are a clean test of the decoder: for growth phase, 0.44
  (atlas), 0.40 (meta-analysis) and 0.26 (one other study) on the two TEST studies.
- The freedom from phase and medium comes mostly from fitting a score over the whole atlas, not from the network: the
  same axis fitted on principal components of the expression is about as free of them.
- A signature is the 100 genes with the largest and the 100 with the smallest DESeq2 statistic; other sizes were not
  tried. The tables also have an axis fitted within the other studies only (`atlas axis, within-study fit`): it
  places samples well but follows growth phase and medium (0.27 and 0.32 for temperature), since a condition changed within a lab changes
  the growth rate too.
- Carbon source (sugar against non-sugar) was tried as a fourth condition and left out: it has to be restricted to
  exponential cultures in a defined minimal medium, so unlike the other three it is not tested over the variety of the
  atlas, and with nothing confounded in that slice it has no specificity to gain (genes: 0.31, 0.47, 0.47; placement:
  0.75, 0.86, 0.81 for one study, the meta-analysis and the atlas).
