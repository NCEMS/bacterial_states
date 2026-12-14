# CLAUDE.md — working in `bacterial_states`

## What this repo is

Two independently installable packages in one repo (GitHub `NCEMS/bacterial_states`):

- **`ecoli_ingest/`** — Ecoli_inGEST. A Snakemake RNA-seq workflow (fastp → FastQC → Centrifuge [on unless `centrifuge: false`] →
  `vg giraffe` → featureCounts → DESeq2 → MultiQC) shipped as package data inside a small Python
  package (dependency: pyyaml). The `ecoli_ingest` CLI runs the workflow **in the current
  directory**: `init` writes `config.yaml`, `check` validates tools/resources/reads, `run` executes.
  Two execution paths: the `ecoli_ingest` conda env (`environment.yaml`, primary) or the Apptainer
  image (`--container always`); `auto` picks based on whether `snakemake` and `vg` are on PATH.
- **`ecoli_atlas/`** — Ecoli_ATLAS. Pure-Python (torch, sklearn, pandas) encoder–decoder with a
  count likelihood, trained on the recounted atlas (`docs/atlas_model_v2.md`, first stage). CLI:
  `prepare`, `train` (`--hparams` JSON), `tune` (Optuna search over network sizes, loss weights and epochs on the study folds:
  out-of-fold NLL and mean head AUROC as a Pareto front, never TEST; `tune.py`, `scripts/slurm_tune.sh`), `embed`, `evaluate`, `figures` (data composition and the model figures), `casestudy`,
  `axes` (ordered categories as dimensions of the embedding), `drivers`, `compare` (new samples against the
  atlas of a bundle), `extract` (atlas studies as an `embed` output, for the tools made for new samples), `neighbors` (atlas studies against the rest of it) and `view` (one self-contained HTML page with an
  interactive 3-D map of a bundle's atlas; `viewer/`, presets in `viewer/presets.json`; optional: `--modules` colours by RegulonDB sets only, all of them
  (`viewer/regulons.py`; user decision 2026-11-25: no iModulons, KEGG or single genes), `--time-series` lines, `--overlay-metadata` sample sheet /
  `--overlay-series` / `--overlay-counts` for own samples, seed agreement from `seed_<n>/`, neighbours between replicate groups (atlas: study + condition, other studies only; own samples: same sample-sheet values) by the distance between group centres (`--atlas-k`, `-k`, default 25; selecting a sample rings its replicates at half tone and the nearest groups' samples in pink; Neighbors tab lists the groups); check any page change in a real browser: Playwright
  Chromium with `--use-angle=swiftshader`, `work/viewer_check/`; the read-based examples write `atlas/atlas_view.html`, `run.sh view`). Everything is on `main`
  (`update-atlas` and `ingest-update` were merged on 2026-11-22). The v1 package is only in the code release
  `v1.0.0`; see "v1 history" at the end.
- `bin/ecoli_ingest`, `bin/ecoli_atlas` run either CLI from the checkout without `pip install`.

## Data lives outside git — hard rules

Never `git add` any of these (all in `.gitignore`): `resources/`, `old_resources/`, `atlas_data/`,
`raw_data/`, `data/`, `outputs/`, `work/`, `notebooks/`, and any `*.pt *.sif *.gbz *.cf *.fastq*
*.bam *.ipynb`. Specifically:

| Local path | What | Status |
|---|---|---|
| `resources/{vg,annotation,centrifuge,container}` | inGEST reference bundle (13 GB) | downloaded; the image goes to `resources/container/ecoli_ingest.sif` (`download container`); the old `rnaseq_vg.sif` there is not used by the code |
| `atlas_data/` | `atlas_v2_counts.tsv`, `atlas_v2_antisense_counts.tsv`, `atlas_v2_samples.tsv` (from `collect_results.py`), `metadata_v2.tsv`, `sample_qc.tsv` | training inputs of the atlas model. `merged_count_table.txt`, `metadata_revised.csv` and the NCBI feature table there are the v1 inputs (see v1 history) |
| `work/atlas_full/results/<batch>/` | the atlas recount: 102 batches plus re-runs (`PE_R01`) | source of the three `atlas_v2_*` tables and of the `full_*` columns |
| `outputs/models/` | the current model bundle (8 seeds; GSE271069 in TEST since 2026-11-22; unversioned path: only downloaded release packages carry a version) | written by `ecoli_atlas train`. `outputs/` holds only `models/`, `sweeps/` (every sweep and variant bundle, `outputs/sweeps/models_<name>/`), `archive/` (earlier bundles, e.g. `models_2026-11-22`, and earlier paper outputs) and `v1_originals/` |
| `outputs/v1_originals/` | the v1 originals, moved there on 2026-11-22 (user decision) to free their paths: `models/`, `atlas/` (Colab-trained bundle and its atlas; published as `ecoli_atlas_models_v1.tar.gz` in the `resources-v1` release), `figures/` (Colab reference figures, mixed sessions), `predictions/` (`final_embedding.csv`, 3342 samples), `factor_gene_correlations.txt` (GSEA list) | **never overwrite or commit**; not readable by the current code |
| `outputs/v1_originals/{models_repro,models_repro_sweep,atlas_repro,figures_repro,predictions_paper1}/` | v1 refits and reproductions made on `main`, moved there with the originals (2026-11-22) | kept for comparison |
| `work/neighbors_*/` | `ecoli_atlas neighbors` runs (oxygen studies, withheld GSE224463) | scratch |
| `examples/<name>/` | one folder per example (`examples/README.md` is the index): read-based ones (`GSE147611_*`, `GSE67402_*`, `GSE271069_*`: `config.yaml`, `samples.csv`, `run.sh ingest|atlas`) and atlas-only ones (`atlas_model_figures` (with the drivers of the three calls), `atlas_lab_strain_exponential_LB_variation`, `atlas_axes` (oxygen, carbon source, glycerol, temperature; no growth-phase axis: user decision 2026-12-06, an axis through the whole embedding confuses the head's clear result, since the residual block offsets the phase dimension on the ribosomal operons, `work/axis_check/NOTES.md`), `GSE128997_uti`, `GSE224463_rpoS_stress_time_courses`, `atlas_lab_strain_exponential_LB_variation_genotype_followup`, `atlas_vs_single_study` (needs the axes of `atlas_axes`, and R with DESeq2 from the inGEST environment for `run.sh deseq`), `csrA_knockout` (csrA mutant against wild type in three training studies, GSE107833 / GSE102381 / GSE103415: `axes --within-study --equal-studies`, `drivers --within-study --by-study`, `run.sh deseq` (R, inGEST environment) and `scripts/shared_drivers.py` for what the studies share against what one has alone, neighbours, `atlas_view.html` with `scripts/presets.json`; 2026-12-14: the mutants lie on the mutant side in every study and nearly every seed, but the direction is not specific to csrA (`scripts/other_contrasts.py`: other mutants are as aligned with it), and the known CsrA targets come out of each study's DESeq2, not of the drivers: the genes that change in all three studies carry 5% of the attribution), `atlas_acid_axis` (acid against untreated in the eight studies with both, `scripts/acid_levels.py`; the axis fitted between studies and within studies and the within-study drivers of each, `scripts/compare_fits.py`; 2026-12-14: both fits order 7 of 8 studies, agree (cosine 0.69) and are led by the EvgA circuit, not by the gad genes)); only `README.md`, `run.sh`, `config.yaml`, `samples.csv` are tracked (plus `scripts/` and the input tables listed in `.gitignore` for an example with its own analysis: `atlas_lab_strain_exponential_LB_variation_genotype_followup` tracks `reads.tsv` and `sample_states.tsv`), everything a run writes there is ignored | each `run.sh` runs from its folder against `../../outputs/models` (`MODELS=` for another bundle). Paper figures, case studies, axes and drivers are made by the examples, not written to `outputs/` |
| `work/experiment3/` | the tutorial run (4 samples) used for verification | a run directory; results in `experiment3_results/` |
| `notebooks/` | the two original Colab notebooks | read-only reference; never edit or commit |
| `raw_data/` | original Drive dump incl. unused files and the Contreras paper data | `Contreras Paper/Paper1_all_samples_counts.tsv` is the inference test case |

Download URLs live in exactly two files: `ecoli_ingest/src/ecoli_ingest/resources.py` and
`ecoli_atlas/src/ecoli_atlas/download.py`. The inGEST core bundle and both ATLAS bundles are assets of the GitHub
release `resources-v2` (`.../releases/download/resources-v2/<name>`; data releases are tagged `resources-vN`, code
releases `vX.Y.Z`, e.g. `v1.0.0`). They are built by `release/make_release.py --root . --out work/release_v2` (reproducible bytes;
the per-file checksums of the core bundle are in `resources.manifest.tsv`, the archive checksums are pinned in
`download.py`): core = vg index, counting annotation, genome FASTA and its NCBI GenBank file (`_genomic.gbff`, from the same 2026-11-14
download as the GFF the counting annotation is built from; not used by the workflow, it is the breseq reference of
`examples/atlas_lab_strain_exponential_LB_variation_genotype_followup`; added to the `resources-v2` core asset on 2026-11-28); training-data = the `atlas_v2_*` tables,
`metadata_v2*` with its GEO text and evidence, `sample_qc.tsv`, `time_courses.tsv`, `atlas_v2_missing_genes.tsv`
(= `outputs/models/missing_genes.tsv`), `atlas_v2_splits.csv` (= `outputs/models/splits.csv`, the shipped split; added 2026-12-03); models = `outputs/models/` with every seed. `resources-v1` (built in
`work/release_v1/`) holds the v1 model and the old annotation. The Centrifuge index comes from the Centrifuge
authors' bucket (`genome-idx.s3.amazonaws.com/centrifuge/`). The Apptainer images are the environment of a major
version, not of a code release (user decision 2026-11-24, replacing per-release images): `<pkg>_env<id>.sif` in the
release `containers-v<major>` (`resources.CONTAINER_ENV` / `download.IMAGE_ENV` = "2"), built from the linux-64 lock whose
SHA-256 is pinned beside the id (`CONTAINER_LOCK_SHA256`, `IMAGE_LOCK_SHA256`; tests and `release/build_container.sh`
refuse a changed lock: a new lock = a new environment id and image, never a replaced one), labelled
`org.ncems.environment` / `org.ncems.lock-sha256` (`ecoli_ingest check` compares the lock label). The host launchers run
their own code in them (inGEST: the host Snakefile; ATLAS: `ECOLI_ATLAS_SRC`, or `ECOLI_ATLAS_IMAGE` with `bin/ecoli_atlas`);
the package copy inside serves only `apptainer run` without an install. Downloads are checked against a pinned SHA-256
(`CONTAINER_SHA256`, `IMAGE_SHA256`; env2 pinned 2026-11-24, built at 04ae568: `ecoli_ingest download container`,
`ecoli_atlas download image`). The user builds the images on a separate AWS
(Amazon Linux 2023) machine and publishes them; ~1.1 and ~0.8 GiB, under the 2 GiB asset limit. No CUDA image: the CUDA
stack is ~4.9 GB compressed (measured 2026-11-24). Zenodo archive of both images and the locks at the paper release.
Bundle file names are `ecoli_ingest_*` / `ecoli_atlas_*` (other microbes may follow).

## Git

- **Never commit or push without asking the user first.** Prepare, show the file list, wait.
- Use `git mv` for moves so history follows.

## Environments and running things

```bash
# host (login node has no GPU; training goes through SLURM)
conda activate ecoli_ingest        # snakemake + all workflow tools
conda activate ecoli_atlas         # torch, sklearn, pandas, matplotlib

pytest ecoli_atlas/tests                # in ecoli_atlas;  pytest ecoli_ingest/tests in ecoli_ingest
cd work/experiment3 && ecoli_ingest check && ecoli_ingest run -n        # tutorial run dir
T="--counts atlas_data/atlas_v2_counts.tsv --metadata atlas_data/metadata_v2.tsv --qc atlas_data/sample_qc.tsv \
   --features resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv \
   --antisense atlas_data/atlas_v2_antisense_counts.tsv --time-series atlas_data/time_courses.tsv"
ecoli_atlas figures --metadata atlas_data/metadata_v2.tsv --splits outputs/models --out examples/atlas_model_figures/figures
# the shipped model (= sbatch ecoli_atlas/scripts/slurm_train.sh with its defaults); never --split-only into outputs/models:
# the shipped split is the 2026-11-21 search plus GSE271069 moved to TEST, and a new search does not give it back
ecoli_atlas train $T --out outputs/models --splits atlas_data/atlas_v2_splits.csv --seeds 1,2,3,4,5,6,7,8 --cv --device cuda
```

Temporary files go in the session scratchpad or under `work/`, never in the package directories.

## Conventions

- The Snakefile must stay runnable with `--directory <rundir> --configfile <rundir>/config.yaml`
  and `--config resources_dir=…`; resource defaults are in the Snakefile header and mirrored in
  `ecoli_ingest/paths.py` (`RESOURCE_FILES`). Keep them in sync.
- Workflow tool list has one source of truth: `ecoli_ingest/environment.yaml`. Both `environment.yaml` files pin every
  direct dependency to one version (inGEST: the versions of the atlas recount's `tool_versions.json`; ATLAS: the bundle's
  `manifest.json` environment; `tests/test_environment.py` checks both), no pip sections. `locks/<platform>.txt`
  (linux-64, osx-64, osx-arm64; conda explicit files, URL + MD5) are written by `release/make_locks.py` and never edited
  by hand; the inGEST linux-64 lock is the exported recount env (`--from-env`), the others are solved (glibc 2.28,
  macOS 12). ATLAS has two environments (user decision 2026-11-24): `environment.yaml` = using the model (no optuna or
  pytest; locks for 3 platforms; the image) and `environment-train.yaml` = the same pins plus optuna, pytest and reComBat (`figures --recombat`, the reference bar of `study_leakage`; added 2026-12-13 with `make_locks.py --add`, which keeps a lock and appends only the new packages: a plain re-solve changed 46 other builds)
  (`locks/train-linux-64.txt`, `make_locks.py --env train`; conda env `ecoli_atlas_train`, which the SLURM scripts
  activate, falling back to `ecoli_atlas`). GPU torch: `ecoli_atlas/requirements-cuda.txt` (hash-pinned, `--no-deps`, same
  torch), swapped into the training environment. Images:
  `ecoli_ingest/build/Singularity.def` and `ecoli_atlas/container/Singularity.def` (`ecoli_atlas/build/` is gitignored pip output) install the linux-64 lock on a digest-pinned micromamba base, plus the package;
  `release/build_container.sh <pkg>` builds (needs root or fakeroot: not on this cluster; the user builds on AWS) and prints
  the upload command.
  No support for the old image or layout (`rnaseq_vg.sif`, `resources/build/`; user decision 2026-11-23).
- inGEST counting is described in `docs/counting.md`; there is no backward compatibility with the v1 counting.
- Counting annotation: `resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.{gff,bed,
  features.tsv,rfam_merge_report.tsv}`, built by `ecoli_ingest/build/build_annotation.py` from the
  unmodified NCBI GFF and the Rfam hit table (both kept in `work/ingest_update/ncbi/`). Never
  hand-edit it; the older `_genomic.gff` / `_siRNA.gff` / `.bed` there were edited by hand and are
  used by the v1 code only. NCBI entries win over duplicate Rfam hits (same strand, or
  opposite strand to an NCBI ncRNA gene); `RFAM_EXCLUDE` lists the families
  left out (REP repeats, DnaX frameshift element, SECIS).
- Feature ids are `<Type>_<locus_tag>_<symbol>` (`CDS_b0002_thrA`, `ncRNA_b4577_sgrS`, also `tRNA_`,
  `rRNA_`, `pseudo_`) and `ncRNA_<Rfam id>[_n]` for Rfam hits; one row per gene, no `gene` rows.
  `annotate_counts` is offline and reads only the counting annotation; symbol, locus tag, type,
  source, Rfam accession, Dbxref and product are columns of the extended table.
- Counting: `featureCounts -t gene -g ID -O -s <per BAM> [-p --countReadPairs]`. Only
  strand-specific libraries are counted (`call_strandedness.py`, checkpoint
  `strand_passed_samples`, `strandedness.tsv`); there is no unstranded mode. Multi-mapping reads
  are left where the aligner put them (one alignment per read, no NH tag).
- Atlas candidates and QC (`docs/prescreen.md`): `atlas_build/preprocessing/build_manifest.py`
  writes `work/atlas_manifest/{runs,samples,studies}.tsv` from ENA; `atlas_build/prescreen/
  prescreen.py` screens a 200,000-read subsample per sample into `work/prescreen/samples/<GSM>.json`;
  `qc_table.py` keeps `atlas_data/sample_qc.tsv` (`pre_*` prescreen, `full_*` full run, `in_model`).
  Both tiers are parsed by `qc_metrics.py`. The workflow's Centrifuge rules classify a random sample of the reads
  (`centrifuge_max_reads`, default 1,000,000 reads or pairs, 0 = all; `scripts/subsample_fastq.py`, fixed seed, total from
  the fastp report; user decision 2026-12-05). Never run Centrifuge with `--mm` on an index that
  sits on the network file system (minutes per sample); the prescreen copies it to `/dev/shm`.
  Species check: `species_metrics` (share of genus-resolved Centrifuge reads in Escherichia or
  Shigella, largest other genus), not the workflow's `pct_ecoli` gate, which fails real E. coli
  libraries such as GSE67402. Keep downloads rate-limited (`--fetch-interval`, default 2 s).
  When stopping a run, kill by exact process name (`pkill -x python`, `pkill -x vg`); `pkill -f`
  with the script path also kills the shell that issues it.
- QC record (`docs/atlas_qc_inputs.md`): rules `bam_qc`, `species_qc`, `tool_versions`, `sample_qc`
  write `<s>/qc/<s>.qc.json` and `<s>/coverage/<s>.cov100.npz`; `featurecounts_combined` also writes
  `all_samples_antisense_counts.txt`. `species_metrics.py` (workflow script) is shared with the
  prescreen via `qc_metrics.py` and is the workflow's species gate (`species_gate`, default on with
  Centrifuge; `species_verdict`, `SPECIES_THRESHOLDS`): rule `species_early` stops clearly foreign
  samples in the QC checkpoint before alignment, rule `species_qc` gives the verdict used by
  checkpoint `strand_passed_samples` (`not_counted_reason` in `strandedness.tsv`). The old keys
  `centrifuge_organism` / `centrifuge_min_percentage` are ignored with a warning. `species_qc` needs
  Centrifuge's `initial.tsv` (a temp file), so it cannot be added to a finished run without
  re-running Centrifuge. `keep_alignments: false` makes `_sort.bam` temporary (deleted
  after the QC steps); default is to keep it. The `.gam`, the gzipped trimmed reads and Centrifuge's
  other intermediates (`centrifuge/tmp/`) are always deleted once used. `qc_table.py add-full` turns each record into
  `full_*` columns (`qc_metrics.RECORD_COLUMNS`). `background_share` / `background_share_gc` in the record are the antisense
  depth of the typical gene as a share of the aligned bases outside rRNA and tRNA genes (user, 2026-12-05: not of everything
  aligned, which moves with rRNA depletion), without and with the GC bias taken off (`gene_background`;
  `add-full --bed --genome` adds them to older records from the saved tracks). `dna_fraction_est` in the record is the
  coverage-based estimate (median over bins of the lower strand's depth), calibrated with
  DNA-spiked twins (`atlas_build/twins/make_twins.py`, `work/dna_calibration/`); the antisense fit
  is kept as `dna_fraction_fit` only. `gc_bias` in the record (`gc_bias.py`: GC slope and curvature of the coverage
  inside genes) needs the reference FASTA `annotation/GCF_000005845.2_ASM584v2_genomic.fna`, in the core bundle since `resources-v2`
  (`check` warns when it is absent; the record then has no `gc_bias`).
- Sample metadata v2 (`docs/metadata_v2.md`): `atlas_build/metadata/` holds the label scheme, one
  curated `labels/<GSE>.json` per study and the scripts; `apply_labels.py` writes
  `atlas_data/metadata_v2.tsv` and must report `0 problems`. Change labels in the JSON files or
  `label_scheme.yaml`, never in the table. `usable` = standard RNA-seq by the text, prescreen pass,
  not a later copy of a duplicated sample. `atlas_data/metadata_revised.csv` (v1) is never overwritten.
- After the recount: `atlas_build/full_run/collect_results.py` joins the batches' count tables
  (a re-run sample is taken from the batch that counted it), `qc_table.py add-full --batches`
  fills `full_*` (never replacing a counted result by a not-counted one; add `--genome
  resources/annotation/GCF_000005845.2_ASM584v2_genomic.fna --bed <counting BED>` so that the recount's records,
  which predate `gc_bias`, get `full_gc_slope` / `full_gc_curv` from their coverage tracks), and `qc_table.py
  mark-model --metadata atlas_data/metadata_v2.tsv --min-cds-reads 200000 --max-dna-fraction 0.10 --model atlas_v2` sets
  `in_model` (usable, counted, at least 200,000 reads on CDS features, DNA estimate at most 10%). `ecoli_atlas` uses the
  samples with `in_model` set.
- Atlas model (`ecoli_atlas/README.md`): features are the inGEST ids; mRNA and other RNAs are
  inputs and outputs, rRNA and tRNA are not used (neither features nor covariates; composition moves with the cells'
  state); size factors from mRNA. Covariates (`config.COVARIATES`, 12: 11 QC values and the short-feature level made from the counts) enter only the decoder's low-rank linear term. Phase head: `mid_exponential` against `stationary` where `phase2` is set;
  **`late_stationary` has no label and is in no phase evaluation, not even as a check.** The embedding
  has one block per call (phase 1, medium 1, lab strain 1; v1's 6 / 12 / 4 held nothing more, 2026-11-21, `train
  --block-dims`) and a residual of 24, fitted in v1's two stages: block encoders
  on their labelled samples, then the residual encoder and count decoder on all training samples with
  the blocks frozen. Lab strain = `strain_group` K-12/B/C/W (the laboratory lineages) against the other known groups.
  A K-12-against-the-rest call (`k12`) was tried on 2026-11-20 and dropped: with missing genes masked, B, C and W strains
  sit with K-12 in the blocks not trained on strain (`work/strain_axis/`). `outputs/sweeps/models_v2_k12` is that sweep; the
  current code refuses it (`ModelBundle.load` checks the bundle's calls).
  Genes a strain lacks are called from the counts (`preprocess.missing_genes`, on by default) and masked:
  out of the size factor, the gene statistics and the count likelihood, 0 as encoder input;
  `--no-mask-missing` gives the unmasked fit, and bundles made before the calls embed without them.
  The calls are also pooled over a study's samples that lack the same genes (`--no-pool` off; `embed`
  pools over the samples of its table, `--studies` splits them).
  `--antisense` (antisense count table) vetoes calls of silent genes that have antisense reads; a
  bundle trained with it needs the table again in `evaluate` / `figures` / `embed` to give the same calls.
  Genomic DNA: samples with `dna_fraction_est` above 10% are left out of the model (`mark-model --max-dna-fraction`, `high_dna`) and
  `embed` warns for them (`high_dna` in `samples.tsv`); it does not refuse. Likewise samples below the depth gate of 200,000 CDS reads
  (`low_depth`, `cds_reads`, config `min_cds_reads`): outside the trained depths. No general shallow-means-stationary
  trend in the atlas (thinned deep samples kept their call), but GSE67402 thinned to 200 k was called stationary. The two corrections (`train --dna-decoder`: additive term in the
  count mean; `--dna-inputs`: expected DNA reads taken off the encoder inputs; `data.dna_density`) are off: tried on 2026-11-21, no gain on
  the atlas and the input correction harms shallow libraries (`outputs/sweeps/models_v2_dna*`, `work/dna_term/`).
  `ecoli_atlas axes` places samples on ordered axes of an embedding (ordinal and anchor scores, always
  scored without the sample's study; `--holdout` for extrapolation tests); its example inputs and runs
  are in `work/axes_example/`. `axes --within-study` (2026-12-14) fits on differences within studies (each study with two or more fitted
  categories centred on itself; scores relative to the study's own lowest category; no `--query`), for contrasts that exist
  only inside a few studies; the summary records it and `drivers.read_axis` / `refit_axis` centre the same way. `--equal-studies`
  with it: every study's centred samples divided by the size of its contrast and every study-category cell the same weight. The within-study fit divides the
  columns by the SD of the fitted samples as they are, not by the SD left within studies (fixed 2026-12-14: with the latter the
  lab-strain dimension, which hardly varies inside a study, took most of the weight and the score followed p(lab) at r 0.98).
  `drivers --within-study --by-study` (2026-12-14): every study's values divided by its own step of the score, per-study columns,
  `shared` (smallest value when all studies agree in sign) and `top_study_share` (`drivers.by_study_columns`).
  `train --fit` also offers `one-pass` (same blocks, one loss) and `unstructured` (no blocks) for
  comparison on the same `splits.csv`; `two-stage` is the default. `train --phase-head ordinal` fits
  the phase head on exponential < transition < stationary (proportional odds) instead of the two
  classes; `binary` is the default and the call (`p_stationary`) is scored the same way for both.
  `ecoli_atlas drivers` (`drivers.py`) ranks the genes that move a head's score between two of its
  classes by integrated gradients; attribution sign = effect on the score, `direction` = up or down in the data.
  It averages over the `seed_<n>` bundles of a sweep and adds the attributions up over expression
  units (neighbouring same-strand genes correlated within studies); the unit table is the one to read. `drivers --axis
  axis_<name>_summary.json` attributes an `axes` dimension instead of a head (its saved weights apply to the embedding
  columns standardised over the axis's fitted samples, not to the raw `embedding.tsv`); with a sweep it refits the
  axis on every seed's embedding (`refit_axis`, identical to running `axes` on that seed) and averages the seeds. Gene-set enrichment (`gsea.py`,
  preranked: one-sided `prerank_one_sided` (numpy, = fgsea scoreType pos, gseaParam 0; default of the `figures` panel) or
  two-sided gseapy (default of `drivers` and the case studies), `--gsea-sides`; GO sets in `reference/go_gene_sets_ecocyc.tsv.gz` built by `scripts/go_gene_sets.py` from
  the EcoCyc GAF, genes matched by lower-case symbol) is the `figures` panel `gsea` (between-study ranking of
  `batch_genes`, MG1655 and BW25113) and `drivers --gsea` (genes ranked by signed attribution, apart for the genes up and down in the high class: `gsea_<contrast>_up|down`). The v1 paper's GSEA was
  R fgsea, one-sided (`outputs/v1_originals/GSEA/runGSEA.ipynb`); the one-sided test reproduces it on the v1 rankings
  (NES r 0.9998; `work/gsea_one_sided/validate.py`), the two-sided NES and p-values are not comparable with it.
  Curated modules (`modules.py`, `drivers --modules TSV`): module net attribution against an operon-aware size-matched
  null, study bootstrap, seeds; tables from `ecoli_atlas download modules` (regulondb + imodulon from SBRG/precise1k pinned
  commit with SHA-256, KEGG REST with retrieval date; `download.MODULE_SOURCES`; nothing shipped) into
  `atlas_data/modules/`. Exploratory origin: `work/module_drivers/`. EcoCyc is left out (licensed, no open URL; user decision
  2026-11-23): a user's own EcoCyc export can be given as a `--modules` table. The medium call is rich (complex
  broth) against minimal (salts and a carbon source); every medium in between has no label. A study gives at most `study_cap` samples per epoch (default: the size
  of the second-largest study; only GSE206047 is cut), and within one class of a call it counts for at
  most `label_cap` samples (default: the second-largest study of that class; `data.label_weights`). Splits are by whole study and, as in v1, TEST and
  the folds hold reference samples only (untreated, reference genotype: `labels.is_reference`); the
  other samples of training studies are fitted but never scored, those of TEST studies are
  projected only. Cross-validation is study-blind (unlike v1): holding out a fold removes every
  sample of its studies from the fit. The phase call is scored only where `growth_phase_basis` is
  `stated`; inferred phases are fitted on but not scored, and the statistics come from the reference training samples. `GSE224463` is
  withheld; the four case studies and GSE67402 (the worked example) are TEST. `embed` fails below `--min-feature-coverage` (0.9).
- Bundles (`artifacts.py`, `schema_version` 2) store tensors only (`torch.load(weights_only=True)`
  works). Seeds are ranked on out-of-fold scores (`--cv`), never on TEST.
- Class calls are at probability 0.5.
- The results directory is `<experiment>_results/` unless the config sets `results_dir`.
- Reads given by accession: one `sra_download` job per run calls `sra_reads.py fetch`. `sra_method:
  auto` (default) uses sra-tools (prefetch + fasterq-dump, read names rewritten to the ENA style)
  and falls back to the ENA FASTQ files; both sources give byte-identical FASTQ.
- The launcher runs Snakemake with `--rerun-triggers mtime` (unless the user passes their own), so
  rule code / parameter changes never redo finished steps of an existing run directory; changed
  settings need `-- --forcerun RULE`.
- Paired-end fastp always gets `--detect_adapter_for_pe`; the config key
  `fastp_detect_adapter_for_pe` is ignored with a warning. (The atlas training counts in
  `merged_count_table.txt` were made without it. GSE271069's `results/` on disk is a run without
  it; its trimming-on run is in `run_adapter_on/`.)
- Sample ids: inGEST count columns are BAM paths; `io.sample_id_from_column` strips them to the
  config sample name.
- Argparse only (no click/typer); keep both packages free of each other's imports so they can be
  split into separate repos / bioconda recipes later.
- `ecoli_atlas figures` draws the data composition (`fig_split_balance`, `fig_corpus_composition`)
  from the metadata and a `splits.csv`, and with `--models` and the tables the model figures (`figures/context.py` puts the tables through the bundle as `evaluate` does;
  `figure_metrics.json` checks the embedding and the TEST metrics against the bundle; `--strict`).
  `ecoli_atlas casestudy` has `uti`, `oxygen` (GSE189154 only; GSE78756 and GSE80451 are unstranded, never used; the command stays, its example `GSE189154_oxygen` was removed on 2026-12-13, user decision: a direction fitted within one study of 14 samples adds nothing to the oxygen axis of `atlas_axes` and to `atlas_vs_single_study`; the study stays in TEST; the `uti` example reports the calls of every seed and the growth-phase and medium dimensions first, as the GSE67402 example does, and has no pathway analysis since 2026-12-13, user decision: infection against urine culture is growth state and medium as the atlas sees it, and taking the growth directions of the whole embedding off leaves no infection-specific programme, `work/uti_residual/NOTES.md`) and
  `glu-cas` (GSE271069, forced into TEST since 2026-11-22; the model trained on it before; the command stays, the example no longer runs it since 2026-12-13, user decision: it reports the seeds' calls and the two dimensions along each culture instead, as the other time-course examples do).
  **Non-stranded libraries are rejected everywhere** (user rule 2026-11-22): strand purity max(fraction_forward,
  fraction_reverse) >= 0.8, a bar that cannot be lowered (`call_strandedness.MIN_FRACTION`, `checks.MIN_STRAND_FRACTION`,
  `data.MIN_STRAND_FRACTION`, `qc_table.MIN_STRAND_FRACTION`, prescreen `--min-strand-fraction`); a `strandedness:
  forward|reverse` in the inGEST config is checked against the measured fractions (`strand_mismatch`), not trusted;
  `ecoli_atlas` `embed` / `prepare` / `train` refuse a sample below the bar or without strand fractions.
  They run as examples (`examples/atlas_model_figures`, `examples/<study>/casestudy`); never into `outputs/v1_originals/` (v1 originals and
  refits), and never into a bundle (out-of-fold scores made for `threshold_curves` stay beside the
  figures). Run the two test suites in their own envs:
  `pytest ecoli_atlas/tests` (ecoli_atlas), `pytest ecoli_ingest/tests` (ecoli_ingest).
- Drivers of an axis and what the atlas adds to one study (2026-12-13). A contrast of two classes that are mostly
  different studies ranks what differs between those studies: for the temperature axis copper, cysteine and phosphate
  operons, the warm and the cool side unrelated. `drivers --within-study` (`drivers.within_study_drivers`; `--within-x
  COLUMN` for a numeric position such as `growth_temperature`) starts every study from its own mean profile and regresses
  the attributions on the samples' position within the study; it takes no `--contrast`. Temperature in
  `examples/atlas_axes`: one axis, 20-30 < 37 < 42 C with 15 and 44 C held out (user decisions 2026-12-13: one cool level
  by temperature, cultures grown there and cultures shifted and adapted alike; colonies and biofilms, `culture_mode`
  agar_surface / biofilm, in no level, since an axis fitted with them follows the growth state; a cold and a heat axis
  apart were one direction), levels from `scripts/temperature_levels.py`, GSE64021 (48 C shock) left out. An axis fitted
  over the whole atlas follows phase and medium little among the 37 C samples (r -0.12, -0.19); one fitted within
  studies follows them more (0.27, 0.35), and so do signatures
  made of DESeq2 genes. `examples/atlas_vs_single_study`: every study with a within-study contrast held out and predicted
  by another study's DESeq2, by the meta-analysis of the others (the arm to keep in any such comparison) and by the
  atlas, for temperature, growth phase and oxygen (carbon source was built as a fourth case and taken out by the user on
  2026-12-13: restricted to exponential cultures in minimal medium, it is not tested over the variety of the atlas). The
  atlas is level with the meta-analysis for genes (ahead for phase only; figure and tables give means over the studies);
  its steady gain is specificity. That gain comes
  mostly from fitting over many studies, not from the network (principal components do about as well;
  `work/value_added/NOTES.md`): do not claim the architecture removes confounding. Exploration:
  `work/temperature_axes/NOTES.md`, `work/value_added/NOTES.md`.
- Between-study variation of LB cultures (`examples/atlas_lab_strain_exponential_LB_variation`; panels `batch_genes`,
  `gsea`, `batch_tracking`, `batch_clusters`; `pca_batch` stays in the package, no example runs it): the samples are
  `figures.pca.lab_subsets` (exponential, untreated wild type, LB, 37 C or unstated; MG1655, BW25113, other lab strains)
  without `LB_EXCLUDED_STUDIES` and `LB_EXCLUDED_SAMPLES` there (each with its reason; user decisions 2026-12-12: LB with
  something added, a nonstandard library, the most divergent single-sample study, controls taken 5 min after a
  dilution). A sample is left out for its genotype only where the submitters note it in GEO (user rule 2026-12-12);
  observed variation is described in the README of `..._genotype_followup`, which leaves out only the mixed libraries
  and what the parent leaves out (`scripts/common.py` takes both lists from `figures.pca`). `batch_clusters`
  (`figures/batch_clusters.py`; user decision 2026-12-12, in place of the regulon cores, the activated / repressed halves
  and a stepwise deconvolution, which are not to be re-proposed): the genes cluster by the co-variation of their study
  means after the line against the ribosomal proteins (tree cut at r 0.41, `CUT`), and RegulonDB and the iModulons only
  name the clusters, by an overlap rule; no test, the table gives the study SD against the replicate SD. Exploration
  behind it: `work/variation_clusters/NOTES.md`, `work/batch_tracking_stepwise/NOTES.md`.

## Round-2 backlog

Next after the DNA term is settled (user, 2026-11-21): how the QC covariates enter the model. The model is not trained
without QC (user decision: no hiding of covariates in training), and `embed` refuses samples without QC values (except, on request, a missing GC fit: `embed --fill-missing-gc
study|atlas`, user decision 2026-11-22, recorded in `gc_filled`) (done
2026-11-21: `embed --ingest-results RUN_DIR` reads counts, antisense counts and the QC records in one step; `qc_record.py`,
`data.check_qc`). Covariates are technical only (`config.COVARIATES`, 11 since the instrument flags were dropped;
`work/qc_blocks/`); the block encoders never see them.

Batch-corrected counts (planned 2026-11-21, after the block-encoder work; exploration in `work/batch_correction/`).
Corrected counts = a sample's OBSERVED log counts with the technical part swapped for that of a reference library:
log y + W (c_ref - c) (the decoder's covariate term is additive in the log rate) minus the mechanistic GC offset;
every sample keeps its own detail. Decoded counts (the decoder at z) are a separate, denoised product, not corrected
counts: they lose real within-study contrast through the embedding (stationary - exponential LFC r 0.88 against a
noise ceiling of ~0.98 on training studies, 0.71 on the TEST study). Batch removal needs a covariate term of the right
form and technical effects separable from biology (covariates are near-constant within a study, so the term is learned
from between-study differences; within one strain and condition the between-study share is still ~4x the null, and the
measured covariates remove ~0.01-0.02 of it). Order:
1. BUILT 2026-11-21 (`technical.py`, `reference/feature_gc_counting_v2.tsv`; GC covariates kept at the sample's own values in the
   swap so GC is not taken off twice). `embed --corrected-counts` (observed + W (c_ref - c) - GC offset; reference c: paired-end, training means, paired-end
   mean fragment sizes, gc_slope = gc_curv = 0) and `--decoded-counts` (denoised), with metrics, on the current model, no
   retraining: between-study share of one reference condition (MG1655 / K-12, mid exponential, aerobic, 37 C, M9 glucose
   and LB) against a shuffled-label null; within-study `phase_lfc` and medium contrasts kept; no gene GC / length trend
   left against the covariates; twin pairs agree better than raw, once twins exist. The decoded product also reports how
   much within-study contrast it keeps against the split-half noise ceiling.
2. BUILT 2026-11-21 as `train --gc-offset` (`models.GCTerm`; GC columns out of the linear term; scale in the manifest).
   Learned scale (outputs/sweeps/models_v2_gcterm): 0.62, z took the rest (GC-slope R2 from z 0.33 -> 0.57), NLL +0.6 SD: the split
   is not identified. `--gc-scale fixed` (outputs/sweeps/models_v2_gcterm_fixed): decoded GC trend 0.13 (learned 0.42), NLL 6.224,
   z GC-slope R2 0.55 overall / 0.36 within conditions / 0.20 within replicates (linear term: 0.30 / 0.13): both variants put
   more GC into z, so the linear term stays the default and the QC module (`work/qc_module/`) takes the work over. Mechanistic GC offset in the decoder: gc_slope * x_g + gc_curv * x_g^2 from each gene's GC profile, one learned
   scale (the gene-level check gave factor 1.05, R2 0.39; `work/gc_bias/`); same idea for fragment size x gene length.
   Preview without fitting: subtracting it from the observed counts removes the per-sample GC trend entirely (corr with
   gc_slope 0.61 -> 0.02; the learned linear term only 0.61 -> 0.35) and keeps within-study LFCs (r 0.9995).
3. Technical twins beyond the DNA variants, and an invariance loss on twin pairs: will not be done (user, 2026-12-05).
4. Replaced 2026-11-22 by the QC covariate module (user decision: no batch correction between studies; study
   clustering within a condition is not explained by the QC covariates, `work/batch_correction/`). Goal: all
   technical variation in one module, so that z carries biology only and true biological replicates agree in the
   decoded counts. Replicate groups: `metadata_v2.tsv` `replicate_group` / `replicate_basis` / `technical_of` (read
   from the GEO text, `work/replicates/`; 2,641 groups, 6,916 samples). Measures (`work/qc_module/replicates.py`):
   z -> QC R2 within replicates (baseline GC slope 0.24, strand purity 0.15, which is mostly genomic DNA), QC share of
   the decoded replicate spread (0.048; corrected counts 0.026). Steps: C1+C2 BUILT 2026-11-22 (`train --qc-module`
   = GC term at fixed scale + DNA term + GC-cleaned encoder inputs + no covariates in the encoder; each also as its own
   flag). GC offset = the fitted curve averaged over each feature's 300 bp windows (the inGEST fit window; package
   table `reference/feature_gc_counting_v2.tsv` has the window profile; `work/qc_module/gc_fragment.txt`: better than the
   gene-mean GC in every fragment-size stratum, fragment-sized windows add nothing; GC leakage into z is largest in
   long-fragment libraries, so not the approximation). With the GC term or cleaned inputs the size factors come from
   the GC-cleaned counts (`gc_size_factors`, fixed 2026-11-22): a mean-centred offset against a median-of-ratios size
   factor left a per-sample constant (SD 0.04, r 0.62 with gc_slope) that only z could fit - a likely reason both
   GC-term sweeps put more GC into z. The first qc-module sweeps were stopped for it. C3 replicate penalty (within-group cross-covariance of z and c, group sampler); C4 QC augmentation (another
   sample's GC offset, depth and DNA reads applied to the counts; z invariant); C5 a replicate pull, only if needed.
   RESULT (2026-11-22 sweeps, user decision): the encoder side alone is the DEFAULT (`clean_inputs` on,
   `encoder_covariates` off; flags kept both ways): GC in z 0.24 -> 0.03 within replicates, 0.33 -> 0.02 over all
   samples, TEST NLL 6.206. The decoder additions (`--qc-module`) are not used: they kept GC in z across samples and
   worsened NLL; corrected counts are the QC-free product. Open: strand purity (genomic DNA) still leaks into z within
   replicates (0.15-0.17) in every arm. C3-C5 on hold.
   Strand-purity diagnosis (`work/qc_module/strand_diag.txt`, `strand_fix_check.txt`): it is genomic DNA (z -> DNA
   estimate R2 0.37, z -> strand purity beyond DNA ~0), 1.4-1.7% of z's within-replicate variance; in the counts DNA
   compresses the dynamic range (slope over genes follows expression, rho 0.75, not length), so the mechanistic DNA
   term explains none of it. Taking it off the encoder inputs removes 40-70% but adds replicate noise (antisense
   subtraction +63% median; expected-DNA or smooth background +21% on genes under 50 reads).
   Removing the 6 DNA directions from z after training takes the leak to 0 and keeps kNN, but the decoded within-study
   treatment contrasts fall from r 0.80 to 0.67 (`bio_checks_k6.txt`): the directions are entangled with biology for
   the decoder. `train --dna-penalty W` (within-replicate R2 of DNA from the residual, in the loss) is the DEFAULT, W = 1
   (2026-11-22, user decision; outputs/sweeps/models_v2_dnapen_w1): z -> DNA within replicates 0.38 -> -0.03, decoded treatment
   contrasts r 0.80 kept, kNN phase / medium / lab strain 0.78 / 0.89 / 0.86, matched same-study 0.67 -> 0.60, TEST NLL
   6.220 (6.206 without). Open: GC between studies within matched conditions came back to R2 0.15 (0.03 without the
   penalty, 0.30 baseline); within replicates it stays at 0.01.
   REVISED 2026-12-05 (user decisions; `work/dna_revisit/NOTES.md`, `work/depth_trial/NOTES.md`): the penalty takes named
   values, `train --replicate-penalty W --penalty-targets a,b` (`config.PENALTY_TARGETS`; manifest `replicate_penalty`;
   `evaluate` reports every target under `replicate_leakage`). Defaults (2026-12-06): `strand_purity` (made from the strand
   fractions; what is off the strand is an even layer, genomic DNA, plus reads that lost their strand in proportion to
   expression, `work/dna_revisit/strand_loss.txt`; it replaces the DNA estimate as the target, the 10% gate stays on
   `dna_fraction_est`) and `short_feature_level` (computed from the GC-cleaned counts at training: median log2 count of
   features under 200 bp minus that of CDS genes of 600+ bp; `preprocess.short_feature_level`; it has 0.3 of the penalty weight, `config.PENALTY_WEIGHTS`, user decision 2026-12-06:
   it moves with growth phase within studies and at the full weight the decoded treatment contrasts fell from r 0.79 to 0.78,
   while 0.1-0.5 still take it out of z between replicates; `work/dna_revisit/NOTES.md`). Both are also decoder
   covariates (`config.COVARIATES`, 12: the earlier 11 plus the short-feature level; its feature sets are in the bundle).
   The decoder covariates alone leave both values in z; the penalty alone leaves the short-feature level between studies
   (0.57 over all samples, 0.17 with both). The background share (`background_share_gc`) was the DNA target for a day: as a
   decoder covariate it lowered the decoded phase fold changes on TEST (8/8 seeds), and strand purity does the same work in
   the penalty; it stays a QC value of the record that the model does not use. The gene-length trend of the counts was the largest technical signal in z between
   replicates (R2 0.71 without a penalty, 0.45 with the DNA penalty, 0.03 now). Tried and not adopted: gene-body slope,
   the background share, tRNA ratio (follows growth phase across studies), standalone short RNAs (follow growth phase), and a
   penalty over the whole covariate panel (user: too much unexplained; `work/c3_panel/`, do not re-propose).
   Analyses (figures, observed fold changes in `evaluate`, fold changes and units of `drivers`) take `TrainingData.expression`,
   the plain log2(count / s + 1) of the GC-cleaned counts, never the shrunk encoder input (fixed 2026-12-06).
   Encoder input since 2026-12-05: log2((count + c m_g) / (s + c) + 1), c = `train --input-shrink` 0.03, m_g the gene's
   typical normalised count (stored in the bundle as `input_mean`; `preprocess.input_log`): thinning deep libraries to
   250,000 mRNA reads changed 7% of phase and 11% of medium calls before, 2.5% and 4% with it. Tried and not adopted for
   depth: thinning augmentation (kNN lower, 8x training time), masking low expected counts (phase call worse), the size
   factor as an encoder input. The depth gate stays at 200,000 CDS reads (user).
   Between-gene GC trend (reopened and closed by the user on 2026-12-06, left out of the model; do not re-propose;
   `work/gene_gc/NOTES.md`): a sample's slope and curvature of its counts on the GC of the genes' 300 bp windows
   (`gc_gene_slope`, `gc_gene_curv`; `preprocess.gene_gc_trend`, fitted on one fixed set of well-expressed CDS genes: a set of
   "genes with enough reads in the sample" moves with depth and biases the curvature). As penalty targets they leave z
   (slope 0.41 -> 0.14 over all samples, 0 within replicates) and raise kNN, but the decoded within-study contrasts fall at
   weight 1; as decoder covariates they over-correct GC in the decoded counts; off the inputs they do little. At weight 0.3
   or 0.1 the cost is small, but nothing a user receives improves, the trend is partly biology (lower in stationary phase,
   AT-rich gene classes) and the weight would be chosen on TEST. The code stays, off by default (`train --gene-gc-inputs`,
   the two names in `--penalty-targets` / `--covariates`, `--penalty-targets NAME:F` for a target's own weight).
   Closed without a change (user, 2026-12-05; do not re-propose): a gene-level GC normalisation of the encoder inputs (the
   within-gene fit leaves a gene-level GC trend, 74% between studies, that z carries; taking it off with decoder covariates
   cost kNN phase), likelihood refinement of the residual block (brings back what the penalty removes), any further depth
   work, and the counting rule (`-O` with fragments: `docs/counting.md`; the gene-length trend is partly this geometry).
   Study adversary and twins for batch removal are dropped; read-1-only recounts of paired-end libraries could give
   real layout / fragment-size twins for C4.
5. A nonlinear covariate branch on c alone (kept out of f(z)), only if the replicate measures show it is needed.

Atlas model, second stage: corrected counts,
hyper-parameter search (`tune` BUILT 2026-11-23; study `work/hpo/study1`, 160 trials, run 2026-11-24: the current model is KEPT,
user decision. The front's small block encoders raised out-of-fold phase AUROC but lost within-study phase order and kNN phase
(8/8 seeds) with no TEST gain; the best variant (trial 31's residual and decoder with the current blocks and loss weights,
`outputs/sweeps/models_hpo_31_blocks0_losses0`) gave NLL -0.055 and 13% lower decoded replicate spread, at the cost of a
same-study rate of 0.345 vs 0.323 and lower kNN lab strain; sweeps in `outputs/sweeps/models_hpo_*`); the re-run of the GSE271069 example from its reads (`examples/GSE271069_*/run.sh ingest`; done 2026-11-23, 16 downloads in its `ingest_run.log`).
MultiQC report: update its tables and `workflow/scripts/multiqc_config.yaml` (user, 2026-12-05). Known to be out of date: the
Centrifuge panel's `pattern` names a path the workflow does not write.

## v1 history

The only place in the repository where v1 is described (user rule 2026-11-22: no v1 history, terms or paths in any
other repository file).
- Code release `v1.0.0` (factor encoders, `verify-models`, `download` of the v1 bundles); data release `resources-v1`
  (v1 model `ecoli_atlas_models_v1.tar.gz` and the old hand-edited annotation `_genomic.gff` / `_siRNA.gff` / `.bed`).
- v1 originals and refits in `outputs/v1_originals/` (never overwritten, not readable by the current code); the v1
  paper's GSEA notebook (R fgsea, one-sided) in `outputs/v1_originals/GSEA/runGSEA.ipynb`; the v1-era runs of the two read-based examples
  in `outputs/v1_originals/examples/`.
- v1 training inputs `atlas_data/merged_count_table.txt` (all libraries counted unstranded, 4,493 genes by b-number,
  made without fastp `--detect_adapter_for_pe`) and `atlas_data/metadata_revised.csv` (3,393 rows); never overwritten.
  Counts of the current inGEST do not match the v1 model.
- v1 model: three classifier encoders (blocks 6 / 12 / 4) plus a residual autoencoder (24), z-scored CPM input, MSE
  decoder; the current model keeps its two-stage fit and residual size, with one dimension per call.
- The comparison of metadata v2 with v1 labels (`atlas_data/metadata_v2_vs_v1.tsv`) and the v1-atlas columns of the
  candidate manifest were made by code that is now removed (`apply_labels.py --v1`, `build_manifest.py
  --atlas-samples/--old-qc`); `sample_qc.tsv` loses its `in_atlas_v1` column at the next `qc_table.py` write.
