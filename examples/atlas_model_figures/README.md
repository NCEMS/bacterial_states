# Example: figures of the training data and of the atlas model

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one.

**Question.** What is in the training data, how well does the model call growth phase, medium and lab strain on
held-out studies, how much does a sample's own study still show in the embedding, and which genes move each call?
The batch structure of the
raw expression between LB studies of the laboratory strains is its own example,
[atlas_lab_strain_exponential_LB_variation](../atlas_lab_strain_exponential_LB_variation/README.md).

```bash
conda activate ecoli_atlas
bash run.sh                  # ecoli_atlas figures ... --models ../../outputs/models --out figures --strict,
                             # then ecoli_atlas drivers --head {phase,medium,lab_strain} --gsea (all 8 seeds)
```

Writes `atlas/figures_*` (one PDF and PNG per figure, the tables beside them, `figures_figure_metrics.json`). `--strict` fails the run
when the embedding made from the tables differs from the bundle's `embedding.tsv` or the TEST metrics differ from the
manifest; both checks pass (embedding within 1e-4 over 7,731 samples).

| Figure | What came out (bundle `outputs/models`, run 2026-12-06; `fig_study_leakage` 2026-12-13) |
|---|---|
| `fig_split_balance`, `fig_corpus_composition` | class shares of the three calls per fold and TEST; composition of the corpus |
| `fig_head_test_eval` | confusion matrix of each call on TEST |
| `fig_head_scores` | each head's score by class: AUROC on TEST phase 0.95, medium 1.00, lab strain 1.00 |
| `fig_head_gene_correlates` | genes most correlated with each head's probability |
| `fig_study_leakage` | share of a TEST sample's 25 neighbours from its own study (231 samples, 45 studies; chance 0.04): 0.18 in the z-scored expression the model is given, 0.17 in its corrected counts (the technical covariates swapped for a reference library's, put through the same transform as the encoder input) and 0.12 in the embedding; with reComBat installed (`--recombat`), a hatched reference bar at 0.045, at chance, for a correction that is given the study of every sample, TEST ones included, and takes each study's mean off. The bars have no error bars (the bootstrap intervals over the 45 studies are in `figure_metrics.json`; they are wide, expression 0.06 to 0.33); the letters over the bars say which differ: every pair is tested on the paired differences of the samples (bootstrap over studies, 20,000 resamples, Holm over the 6 pairs, 0.05). All four bars have a letter of their own (Holm p 0.0006 to 0.008; one study of 24 samples carries a large part of every difference). The decoded counts (0.15) and the call blocks alone (0.07) are in `figure_metrics.json`, not drawn nor tested. The other arms are not told the studies, and a lower share is not better as such, since studies differ in biology |
| `fig_threshold_curves` | balanced accuracy against the threshold, out-of-fold |
| `fig_atlas_umap`, `fig_atlas_umap3d` | the whole atlas (7,731 samples, 428 studies) on a UMAP of the embedding, coloured by split, the three calls' labels, the phase score and the 10 largest studies, and on the three pairwise views of a 3-D UMAP (the layout "UMAP, whole embedding" of `view_atlas.html`), coloured by the calls' labels and the largest studies; coordinates in `atlas_map.tsv`. The UMAP separates rich from minimal medium and lab from non-lab strains, with stationary samples at its edges |

## What moves each call

Which genes, and which groups of co-transcribed genes (expression units), move the model's growth-phase, medium and
lab-strain calls, and which GO terms do they represent? `bash run.sh drivers` runs this part alone.

Writes `atlas/drivers_<head>_*`: `units_*.tsv` (read this one), `drivers_*.tsv` (genes), `gsea_*_up.tsv` / `gsea_*_down.tsv`,
`modules_*.tsv`, the figures and `drivers_<head>.json`. Attributions are integrated gradients averaged over the seeds;
`seeds_in_top` and `study_in_top` say how often a unit stays among the top rows over the seeds and when the studies are
drawn again. The attribution sign is the effect on the score, not the direction of the gene (`direction` says up or
down in the data). The GO enrichment is therefore run twice: on the genes higher in the second class (`_up`) and on
those lower in it (`_down`), each ranked by attribution, so a term with a positive NES in `_down` is a set of genes that
fall in the second class and whose fall moves the score towards it.

| Call | Units that move the score towards the second class (higher / lower in it) | GO terms towards the second class: genes higher / lower in it |
|---|---|---|
| exponential → stationary (444 samples, 33 studies) | up: `pspABCDE`, `hyaA-appA`, `yeeY-yefM`, `astEBDAC`, `relB`, `paaABCD`; down: ribosomal protein operons (`rplQ`…, `rpsO`), `murE-ftsA`, `nuo` | higher: arginine catabolism, fatty acid β-oxidation, phenylacetate catabolism, heat response; lower: ribosome, translation, NADH dehydrogenase (complex I) |
| rich → minimal (2,603 samples, 132 studies) | up: `thi`, `liv`, `his`, `trp`, `leu`, `ilv`; down: `fdo`, `nuo`, `tnaCAB`, `fec`, `rbs`, `deo` | higher: arginine, branched-chain and histidine biosynthesis; lower: NADH dehydrogenase (complex I); flagellum and chemotaxis move it towards rich |
| non-lab → lab strain (5,762 samples, 304 studies) | up: `gat`, ribosomal proteins, `opp`, `eut`, `aceBAK`; down: capsule (`etk-gfcA`), `arn`, `yfiR-yfiB`, cellulose (`bcs`) | higher: transposition, translation; lower: Ara4N-lipid A, iron response, c-di-GMP phosphodiesterases |

Seed agreement of the unit rankings: 0.86 (phase), 0.87 (medium), 0.93 (lab strain).
