# Example: csrA mutants against their wild type in three studies

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one.
>
> **The axis is now the whole fit.** Until 2026-12-17 the csrA axis was fitted within studies (`axes --within-study
> --equal-studies`), which section 1 still describes. On the current model the plain fit (one direction through the
> compared samples, every study the same weight, each study scored by the fit of the other two) puts the mutants above
> their wild type in all three studies (mutant minus wild type 0.77, 0.17 and 2.05 for GSE102381, GSE103415 and
> GSE107833; every mutant-wild-type pair in order; 8, 8 and 7 of 8 seeds) and agrees with the within-study fit (cosine
> of the directions 0.89), so `run.sh` uses it. Its scores are on one scale for all samples, and the studies lie at
> different places on it (the wild type of GSE103415 at 1.1, above the mutants of GSE102381 at 0.2), so a genotype is
> read against its own study's wild type (`axis_csrA_groups.tsv`: `relative_*`, `own_scale_*`). New steps: the
> whole-axis drivers (`drivers_across_atlas_*`) and `responses`.

**Question.** Three studies of the atlas compare a *csrA* mutant with its wild type, in different strains and media.
Do the mutants move the same way in the embedding, which genes move them, what are their nearest atlas samples, and
is the direction they share specific to CsrA, and which of its genes do the studies have in common?

**Data.** All three are training studies of the model, so the model was fitted on these samples (the mutants were
fitted but never scored). `samples.csv` (tracked) lists the 51 samples of the three studies that are in the model,
with the genotype read from the GEO titles; its column `csrA` marks the two groups compared in each study.

| Study | Strain and conditions | Wild type | *csrA* mutant | Other samples of the study |
|---|---|---|---|---|
| GSE107833 | MG1655 (*pgaC* background, pBR322), Kornberg medium, OD 2 | 3 | 3 | *csrD*, *csrB csrC* and combinations, complemented strains (24) |
| GSE102381 | MG1655, LB, OD 0.5 | 2 | 2 (*csrA*::kan) | the same cultures 2.5 to 15 min after rifampicin (11) |
| GSE103415 | enteropathogenic E2348/69, M9 with casamino acids and glucose, OD 1 | 3 | 3 | none |

The *csrA*-targeting antisense PNA of GSE191313 (a 15-minute knockdown in UPEC 536) is not used.

```bash
conda activate ecoli_ingest
bash run.sh deseq            # DESeq2 on every study alone (R); 1 minute
conda activate ecoli_atlas
bash run.sh                  # axis, drivers, shared, neighbors, view; about 10 minutes
bash run.sh axis             # about 1 minute
bash run.sh drivers          # loads the atlas counts and attributes over the 8 seeds: 2 minutes on 16 CPUs, 5 GB
bash run.sh shared           # the shared and the one-study tables of the drivers; reads atlas/deseq_* when it is there
bash run.sh neighbors        # about 1 minute
bash run.sh view             # about 5 minutes (two UMAP layouts)
```

The numbers below are from the run of 2026-12-15 with the current model (`outputs/models`); sections 3 and 4 from
that of 2026-12-14.

## 1. A csrA dimension of the embedding (`atlas/axis_*`)

```bash
python3 scripts/csrA_levels.py ../../atlas_data/metadata_v2.tsv samples.csv metadata_csrA.tsv
ecoli_atlas axes --models ../../outputs/models --metadata metadata_csrA.tsv \
    --axis csrA:csrA:wild_type,csrA_mutant --within-study --equal-studies --folds 3 --seeds --out axes
python3 scripts/axis_groups.py axes samples.csv
```

The three studies differ in strain, medium and growth state far more than a mutant differs from its wild type, so
the axis is fitted within studies (`--within-study`): each study is centred on itself before the fit, and a score
is read against the study's own wild type (0) in units of the *csrA* effect in the studies the axis was fitted on
(1). `--equal-studies` lets every study count the same in the fit whatever the size of its *csrA* effect. With three
studies and three folds, every study is scored by the axis fitted on the other two.

| Study scored (axis from the other two) | *csrA* mutant minus wild type | Seeds with the mutant higher | Over the seeds: median (range) |
|---|---|---|---|
| GSE107833 | 1.66 | 8 of 8 | 1.35 (0.34 to 1.95) |
| GSE102381 | 0.47 | 8 of 8 | 0.55 (0.35 to 1.17) |
| GSE103415 | 0.45 | 8 of 8 | 0.42 (0.09 to 0.72) |

The mutant lies on the mutant side of its wild type in every study and in every seed
(`drivers_within_study_csrA_genes.tsv`), at about half of the *csrA* effect of the other two studies in GSE102381 and
GSE103415 and at one and a half times in GSE107833. Without `--equal-studies` the steps are 1.62, 0.43 and 0.36: the
study with the largest effect did not set the direction.

The other samples of the studies were only scored (`axis_csrA_groups.tsv`, `axis_csrA_groups`). The table gives
them in the units above (`ordinal_*`) and on the study's own scale (`own_scale_*`: the score divided by that of the
study's own *csrA* mutants, so that its wild type is 0 and its mutant 1); the figure is drawn on the study's own scale,
which reads the other genotypes as parts of that study's *csrA* effect. The mutant is 1 on it by construction, so the
test of the axis is the table above, not this scale.

| GSE107833 | Score | On the study's own scale |
|---|---|---|
| wild type | 0 | 0 |
| *csrA* | 1.66 | 1 |
| *csrB csrC* | −0.97 | −0.58 |
| *csrD* | 0.49 | 0.29 |
| *csrA csrD* | 2.21 | 1.33 |
| *csrA csrD* + plasmid *csrA* | 1.38 | 0.83 |
| *csrA csrD* + plasmid *csrD* | 1.78 | 1.07 |
| *csrB csrC csrD* | 0.71 | 0.42 |
| *csrB csrC csrD* + plasmid *csrB* | 1.25 | 0.75 |
| *csrB csrC csrD* + plasmid *csrD* | 0.48 | 0.29 |

- **GSE107833.** The *csrB csrC* mutant, which lacks the two small RNAs that sequester CsrA, lies on the opposite
  side of the wild type, a little over half as far from it as the *csrA* mutant; the *csrA csrD* double mutant lies
  a third further than the *csrA* mutant on its side. The *csrA* plasmid brings the double mutant part of the way
  back (0.83), the *csrD* plasmid less (1.07). The replicates are wide apart: the three wild types spread from −0.39
  to 0.58 on this scale and the three *csrA* mutants from 0.75 to 1.35, so the two groups do not overlap, but are
  not far from it.
- **GSE102381.** Rifampicin moves the wild type twice as far as the mutation does (2.0 and 2.1 on the study's own
  scale after 2.5 and 5 min), the mutant goes to the same place (1.9), and both are still there at 10 to 15 min (1.9,
  and 1.9 and 1.6): the axis also reads the arrest of transcription, more strongly than it reads *csrA*.

### Is the direction specific to csrA? (`atlas/axis_csrA_other_contrasts.tsv`)

```bash
python3 scripts/other_contrasts.py ../../outputs/models ../../atlas_data/metadata_v2.tsv axes samples.csv
```

No. Every other mutant of the atlas with untreated reference samples of its own study under the same conditions
(344 contrasts in 112 studies) was put on the axis the same way.

| *csrA* study (axis fitted without it) | Shift along the axis | Cosine with the axis | Other mutants with at least this cosine | Other mutants with at least this shift |
|---|---|---|---|---|
| GSE107833 | 1.66 | 0.76 | 22% | 12% |
| GSE102381 | 0.47 | 0.87 | 8% | 35% |
| GSE103415 | 0.45 | 0.81 | 16% | 35% |

Four in ten of all other mutants (42%) have a cosine beyond ±0.6 with the *csrA* axis fitted on all three studies,
and an eighth to a third of them shift as far along it as a held-out *csrA* mutant does. Strains that express a
foreign protein (*bla*, phage gene IV) and deletions of *fur*, *dam* and *fumA* are better aligned with it (cosine
0.93 to 0.96) than any *csrA* study. The direction the *csrA* mutants share is one that many perturbations move
along. The embedding places these mutants consistently, but it does not single out CsrA.

## 2. The genes that move the axis, shared and study by study (`atlas/drivers_within_study_*`, `atlas/shared_*`)

```bash
ecoli_atlas drivers $T --models ../../outputs/models --axis atlas/axis_csrA_summary.json --within-study --by-study \
    --modules ../../atlas_data/modules/modules.tsv --go --out drivers
python3 scripts/shared_drivers.py drivers deseq
```

Each study starts from its own mean profile and the attributions are regressed on wild type (0) against mutant (1),
over the 8 seeds; `$T` is the set of atlas tables as in `run.sh`. `--by-study` divides every study's values by its
own step on the axis (0.84, 0.83 and 1.74 for GSE102381, GSE103415 and GSE107833 on the axis fitted on all three), so
that the three count the same, and adds every study's values to the tables with `shared`: the smallest of the three
when all have the same sign, else 0. A unit ranks high by `shared` only if every study supports it.

Of the 3,184 expression units, 870 have the same sign in every study and 700 have 80% or more of their size from one
study. Among the 100 leading units by mean attribution, 61 are shared in sign and 34 are one study's alone (29 of
them GSE107833's). The seeds agree on the ranking (rank correlation 0.71).

**Shared** (`units_shared.tsv`; log2 change of the mutant in GSE107833 / GSE102381 / GSE103415):

| By `shared` | Unit | Change in the mutants | Moves the score | Rank by mean attribution |
|---|---|---|---|---|
| 1 | *moaABCDE* (molybdenum cofactor) | +1.4 / +0.7 / +1.0 | up | 3 |
| 2 | *yieEF* | +1.9 / +1.7 / +1.7 | up | 5 |
| 3 | *ybjT-ltaE-poxB* | +1.6 / +1.4 / +1.0 | up | 9 |
| 4 | *yhhJ-rbbA-yhiI* | +1.7 / +1.3 / +1.4 | down | 4 |
| 5 | *seqA-pgm* | +1.1 / +0.8 / +1.1 | up | 17 |
| 6 | *malGFEH* | +1.5 / +2.6 / +1.5 | down | 16 |
| 8 | *leuO* | +2.7 / +2.1 / +2.2 | up | 23 |
| 9 | *ybaQ* | −3.7 / −4.1 / −1.7 | up | 14 |
| 17 | *modABC* (molybdate uptake) | −4.1 / −1.9 / −0.3 | up | 2 |

**One study's alone** (`units_one_study.tsv`):

| Unit | Rank by mean attribution | Study | Its part | Change there, and in the other two |
|---|---|---|---|---|
| colanic acid operon (16 genes) | 1 | GSE103415 | 84% | +4.7; +0.1 and −0.3 |
| *sdhCDAB-sucABCD* | 7 | GSE107833 | 86% | +3.3; +0.4 and +1.2 |
| *nikABCDER* (nickel uptake) | 8 | GSE107833 | 92% | −3.3; −0.1 and 0.0 |
| *yjiA-yjiX-btsT* | 10 | GSE107833 | 99% | −2.9; 0.0 and −0.1 |
| *ynfEFGH* | 11 | GSE107833 | 93% | −2.5; −0.2 and +0.1 |
| *cadAB* | 15 | GSE107833 | 89% | −3.3; 0.0 and −0.9 |

The capsule (colanic acid) signal that leads the mean ranking, and the Capsule iModulon with it, is the EPEC
study's: the operon does not change in either MG1655 study.

- **Modules** (`drivers_within_study_csrA_modules.tsv`, 606 scored): two pass a false discovery rate of 0.05, both
  iModulons: Molybdenum and Capsule (0.018 each). FliA (flagella, lower in the mutants) follows at 0.19. No
  RegulonDB regulon or KEGG module passes 0.05 (the nearest: ModE-repressed, 0.06).
- **GO terms** are scored as modules too (`--go`: the rows of the three `go_*` sources in the module table and one
  figure per ontology). An earlier run tested them by enrichment among the genes higher and lower in the mutants
  (colanic acid and polysaccharide synthesis, enterobactin synthesis, the response to acidic pH and to antibiotics
  higher; de novo IMP synthesis lower); those tables are no longer written.

### The same split in the counts (`atlas/deseq_*`, `atlas/shared_genes_deseq.tsv`, `shared_drivers_by_deseq.tsv`)

```bash
python3 scripts/deseq_inputs.py ../../atlas_data/atlas_v2_counts.tsv samples.csv deseq
Rscript scripts/run_deseq.R deseq             # ecoli_ingest environment
```

DESeq2 of mutant against wild type in each study alone gives 952, 360 and 634 genes that change two-fold at an
adjusted p below 0.05 (GSE107833, GSE102381, GSE103415). The fold changes of the two MG1655 studies correlate at
0.44, those of the EPEC study with each of them at 0.01 and 0.10. The known targets of CsrA come out in every
study in which the strain has them: *pgaA* and *pgaB* (+5.7 to +6.2) and *dgcT* (+4.2) in the two MG1655 studies
(no reads in EPEC), *dgcZ*, *glgC*, *glgB*, *nhaR* and *acs* up and *csrB*, *csrC*, *flhC* and *pfkA* down in all
three. 36 genes are up and 12 down in all three.

| A gene changes in | Genes | Share of all attribution | Of the top 100 by mean attribution | Of the top 100 by `shared` |
|---|---|---|---|---|
| all three studies | 48 | 5% | 14 | 15 |
| two studies | 214 | 12% | 23 | 20 |
| one study | 1,144 | 37% | 51 | 36 |
| no study | 3,163 | 44% | 8 | 29 |
| opposite directions | 101 | 3% | 4 | 0 |

Ranking by `shared` takes the genes that change in one study only from 51 to 36 of the top 100, but the genes that
change in all three studies stay a small part of what moves the axis. Of those 48, 79% have the same sign of
attribution in every study and only 56% move the score towards the mutant. Known parts of the Csr system:

| Gene | Change in the mutants (log2, mean) | Rank by mean attribution | By `shared` | Moves the score |
|---|---|---|---|---|
| *leuO* | +2.3 | 8 | 6 | up |
| *dgcZ*, *nhaR* | +2.5, +1.5 | 35, 101 | 237, not shared (little attribution in EPEC) | up |
| *pgaA* | +3.8 | 73 | not shared (no reads in EPEC) | up |
| *csrC*, *csrB* | −4.4, −3.8 | 158, 113 | 38, 117 | up |
| *pfkA* | −1.3 | 153 | 108 | down |
| *glgB*, *glgC* | +1.5, +2.3 | 232, 180 | 129, 80 | down |
| *flhC* | −1.5 | 761 | 198 | up |

The glycogen genes rise in the mutants of all three studies, yet the axis counts that rise against the mutant side
in all three. The dimension is a direction of the embedding that the mutants share, not a readout of CsrA's
targets: DESeq2 on a single study finds those directly, and the driver tables say which of the axis's genes the
studies have in common.

## 3. Nearest atlas samples (`atlas/neighbors_*`, `atlas/compare_<study>_*`)

```bash
ecoli_atlas neighbors GSE107833 GSE102381 GSE103415 --models ../../outputs/models --metadata ../../atlas_data/metadata_v2.tsv --out neighbors
ecoli_atlas extract GSE107833 --models ../../outputs/models --seeds --out atlas --prefix extract_GSE107833_        # and the other two
ecoli_atlas compare --embeddings atlas/extract_GSE107833_embedding.tsv --models ../../outputs/models --atlas-metadata ../../atlas_data/metadata_v2.tsv \
    --exclude-study GSE107833 --metadata samples.csv --group-by genotype --out atlas --prefix compare_GSE107833_
```

Each study is compared with the atlas without itself; the other two *csrA* studies stay in, so a mutant could find
the mutants of another study. It does not: none of the 15 nearest atlas samples of any wild-type or *csrA* group
is a mutant of the Csr system (`atlas/compare_<study>_neighbors.tsv`, `compare_<study>_group_neighbors.tsv`).

| Group | Nearest atlas samples (most frequent) |
|---|---|
| GSE107833 wild type | MG1655 and BW25113 in mid-exponential phase, M9 and LB (GSE316857, GSE110137) |
| GSE107833 *csrA* | MG1655 in M9 carrying synthetic circuits (GSE206047, 62% of the neighbours), BW27786 in LB under high osmolarity (GSE224463) |
| GSE102381 wild type | MG1655 in LB, mid-exponential (GSE283264, GSE126710, GSE141694) |
| GSE102381 *csrA*::kan | LB and MOPS cultures of K-12 strains (GSE121595, GSE111874, GSE45443) |
| GSE103415 wild type | pathogenic strains in cell-culture medium (GSE197379, GSE225626), UPEC 536 in Mueller-Hinton (GSE191313) |
| GSE103415 *csrA* | other isolates (GSE264631, GSE235964), E2348/69 in cell-culture medium (GSE346981) |

The neighbours follow strain, medium and growth state. Every group of the three studies is called exponential
(p(stationary) below 0.001) and the calls do not differ between the genotypes (`group_summary.tsv`).

## 4. The atlas with the three studies highlighted (`atlas/view_atlas.html`)

```bash
ecoli_atlas view --models ../../outputs/models --metadata ../../atlas_data/metadata_v2.tsv ... \
    --presets scripts/presets.json --out atlas/view_atlas.html
```

One self-contained page with an interactive 3-D map of the atlas; open it in a web browser. Its **Example** menu
(`scripts/presets.json`) holds the three studies together, coloured by the perturbed gene, and each study on its own
(GSE107833 by the genotype of the GEO titles). Selecting a sample rings its replicates and its nearest replicate
groups of other studies, which the Neighbors tab lists.
