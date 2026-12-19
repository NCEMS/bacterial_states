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
| `examples/<name>/` | one folder per example (`examples/README.md` is the index): read-based ones (`GSE147611_*`, `GSE67402_*`, `GSE271069_*`: `config.yaml`, `samples.csv`, `run.sh ingest|atlas`) and atlas-only ones (`atlas_model_figures` (with the drivers of the three calls), `atlas_lab_strain_exponential_LB_variation`, `atlas_axes` (oxygen, carbon source, glycerol, temperature; no growth-phase axis: user decision 2026-12-06, an axis through the whole embedding confuses the head's clear result, since the residual block offsets the phase dimension on the ribosomal operons, `work/axis_check/NOTES.md`), `GSE128997_uti`, `GSE224463_rpoS_stress_time_courses`, `atlas_lab_strain_exponential_LB_variation_genotype_followup`, `atlas_vs_single_study` (needs the axes of `atlas_axes`, and R with DESeq2 from the inGEST environment for `run.sh deseq`), `csrA_knockout` (csrA mutant against wild type in three training studies, GSE107833 / GSE102381 / GSE103415: `axes --within-study --equal-studies`, `drivers --within-study --by-study`, `run.sh deseq` (R, inGEST environment) and `scripts/shared_drivers.py` for what the studies share against what one has alone, neighbours, `atlas_view.html` with `scripts/presets.json`; 2026-12-14, rerun 2026-12-15: the mutants lie on the mutant side in every study and every seed, but the direction is not specific to csrA (`scripts/other_contrasts.py`: other mutants are as aligned with it), and the known CsrA targets come out of each study's DESeq2, not of the drivers: the genes that change in all three studies carry 5% of the attribution), `atlas_acid_axis` (acid against neutral in six matched pairs of five studies, listed by hand in `scripts/acid_levels.py`: a strain's acid samples and its own neutral samples, no mutant strains at all (the HU mutants of GSE134667 and the *olsFC* strain of GSE233657 were matched and are out too; DGF-298 and the empty-vector strain stay), no unmatched media, no citric-acid studies sampled after the acid was taken away (GSE225782, GSE226409), GSE221155 pH 5 against the glucose cultures, without `W3110_glc__1`, a glycerol culture by its expression; user decisions 2026-12-15; all fitted samples are exponential cultures of lab strains: the case that led to `axes --scale atlas`; the axis fitted between studies and within studies and the within-study drivers of each, `scripts/compare_fits.py`; overview pictures of the pairs on the axis with their pH and of score against pH (column `acid_pH`; rank correlation about -0.7, no order among the acid pH values), `scripts/overview.py` (no atlas UMAP of the pairs, user decision 2026-12-15: single replicates jump on a one-seed map); GSE111094 out since 2026-12-16, user decision: its acid and its neutral wild type are of two deposits, and the two sides of a pair have to be of one; the example's table and overview picture give medians, as the score is scaled on medians (user decision 2026-12-16); 2026-12-16: both fits order all five studies and all six pairs, agree (cosine 0.92, drivers rank r 0.99) and are led by the weak-acid response (marRAB), the maltose regulon falling and the capsule, not by the gad genes or the EvgA circuit, which led the first version with eight studies and every untreated sample as neutral)); only `README.md`, `run.sh`, `config.yaml`, `samples.csv` are tracked (plus `scripts/` and the input tables listed in `.gitignore` for an example with its own analysis: `atlas_lab_strain_exponential_LB_variation_genotype_followup` tracks `reads.tsv` and `sample_states.tsv`), everything a run writes there is ignored | each `run.sh` runs from its folder against `../../outputs/models` (`MODELS=` for another bundle). Paper figures, case studies, axes and drivers are made by the examples, not written to `outputs/` |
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
  `axes --scale atlas` (default since 2026-12-15, user decision; `fitted` = the earlier behaviour; `axis_scores(column_sd=)`; the summary's `scale`, read by
  `drivers.read_axis` / `refit_axis`, a summary without it is `fitted`): the columns are divided by their SD over all atlas samples, not over the fitted
  samples. With the fitted SD a dimension nearly constant among the fitted samples is blown up and scores of samples elsewhere follow it (acid axis: p(lab)
  r 0.98; carbon axis of `atlas_axes`, minimal medium only: p(minimal) r -0.95). Axes fitted on samples from all over the atlas (oxygen, temperature, phase,
  medium, their held-out levels included) do not change, and the drivers hardly change anywhere (unit rank r 0.99-1.00); the csrA axis moved most (cosine 0.78).
  `atlas_axes`, `csrA_knockout` and `atlas_acid_axis` were rerun with it on 2026-12-15; the read-based examples' phase and medium axes and
  `atlas_vs_single_study` were not (same scores to 0.003).
  `drivers --within-study --by-study` (2026-12-14): every study's values divided by its own step of the score, per-study columns,
  `shared` (smallest value when all studies agree in sign) and `top_study_share` (`drivers.by_study_columns`).
  `ecoli_atlas responses` (2026-12-16; `responses.py`, `figures/responses.py`; user decisions: the name, its own command, module figures and no GO, modules
  with the direction of their members, a picture of response against attribution): axis = where a sample lies, drivers = which genes the model uses
  (attribution), responses = how every gene's expression changes along it (the data alone, no model run). Response = the within-study slope of log2
  expression on the position, mean of the studies (the `log2fc` of `drivers --within-study`), range over study draws (`--boot`). `--modules` scores
  signed sets (`modules.signed_membership`, `score_signed_modules`): activated targets +1, repressed -1, one regulon per regulator; iModulon members with a
  negative gene weight -1 (`genes_negative`, a column `build_module_table` writes since 2026-12-16; `atlas_data/modules/modules.tsv` was rebuilt from its
  saved sources with it, the other columns unchanged). `--drivers DIR` adds `attribution` / `reading` and the two response-against-attribution pictures.
  `examples/atlas_acid_axis` is the example: the between-study axis is its result, the within-study fit an agreement check only (user decision 2026-12-16:
  the two agree, cosine 0.92, and only the plain fit scores every sample on one scale), `run.sh axes | overview | drivers | responses | compare`.
  `examples/atlas_heat_shock` (2026-12-16; pairs in `scripts/heat_levels.py`, user decisions: short heat exposures only, no cultures grown or adapted at high
  temperature, GSE195509 out (its short exposure is in a degP deletion strain), of GSE211824 the early-log pair alone (its stationary-phase cultures taken out again the same day), GSE64021 in (48 C in MOPS,
  15 min to 2 h against the MOPS cultures), the control of GSE48151 taken from the data (the two MOPS-P 0h samples: the heated samples are minimal-medium
  cultures by the model's call and nearest to them)): four studies, four pairs. The responses are the RpoH response in all four studies; the axis is weak
  (steps 0.1 to 1.9, follows the minutes of exposure and the phase call, untreated cultures spread as widely), not to be used to call heat shock elsewhere. The growth-temperature
  axis cannot be split at 37 C: one study holds two temperatures at or above 37 C (`work/temperature_halves/`).
  Representation benchmark (2026-12-16, `work/representation_benchmark/`, job 23040188): the six axes fitted the same way (ordinal model, whole studies
  held out) on the encoder's inputs (4,670 z-scored genes), on 27 / 50 PCs of them and on the embedding (8 seeds). The embedding does NOT improve the transfer
  of an axis to held-out studies: pairs in order genes 1.00 / 0.91 / 0.96 / 1.00 / 1.00 / 0.90 against embedding 0.98 / 0.80 / 0.71 / 0.93 / 0.98 / 0.83 (oxygen,
  carbon, glycerol, temperature, acid, heat), and the genes need no more studies (learning curves). The embedding is ahead in what it was built for: the
  technical covariates leak least into its scores between replicates (R2 0.01-0.03 against 0.03-0.17), its scores vary least between studies among untreated
  samples, and the held-out 15 C level (0.96 against 0.88-0.92; PCs 0.56-0.67). Calls on TEST are 0.99-1.00 on every representation (no test). A direct fit on
  the genes uses the canonical responders (acid: ydgU, asr, malT, the EvgA circuit; heat: htpG, groSL, clpB, dnaKJ), so the marRAB-led drivers are the
  encoder's own. Do not claim that the embedding improves axis inference or classification over the expression itself.
  Follow-up the same day (`work/embedding_variants/`, sweeps `outputs/sweeps/models_res48|res96|res192|lin24|lin96`, 8 seeds, no folds; jobs 23043939, 23043940):
  a wider residual block (48 / 96 / 192) does not close the gap (pairs in order glycerol 0.69-0.72, carbon 0.83-0.84; held-out 15 C worse at 96 and 192), although
  as many PCs do (195 PCs: 0.96 glycerol, 0.92 carbon): the residual block holds 90% of its variance in 12 directions at 24 columns and in about 21 at 192, so the
  added columns are not new directions. A linear decoder (`dec_depth` 0 in `--hparams`, new in `models.py`) transfers the axes no better and decodes the genes'
  responses worse (r 0.75 against 0.83; the glycerol regulon not at all). The current model is kept; neither is a way to make the embedding competitive for axes.
  Dispersion (same day; jobs 23049708, 23049709; `outputs/sweeps/models_shared24|shared96|shared192`): with a dispersion per gene the model gives the
  condition-specific operons (lac, ara, glp, cus, zinT, asr, cadB, trp) the largest noise level and leaves them unexplained (log theta against the gene's atlas SD:
  rank r -0.84; the embedding holds 26% of the within-study variance of a gene without a co-varying partner, 58% with more than 20). `hparams.dispersion`
  "shared" (one dispersion for all genes; new in `config.HParams` / `models.py`, set through `--hparams`) gives part of it back at the same width: glycerol pairs in
  order 0.71 -> 0.82, carbon AUROC 0.78 -> 0.88, decoded glpD +0.8 -> +2.0 of +5.6 and asr +5.0 -> +5.9 of +8.9, technical leakage and the held-out 15 C level
  unchanged, TEST NLL worse (6.29 -> 6.66) as the likelihood is less free. Still below the genes and below 195 PCs. Not adopted: the user has not decided.
  Trials running (same day; jobs 23058329, 23058330; `work/embedding_variants/train_directions.sbatch`, `stage3.py`): what limits the directions (abl_*), a
  within-study contrast term (`hparams.contrast_w`, `losses.within_study_contrast`; con1 / con5 / con20) and a third stage on the decoder's residuals.
  FOLLOW-UP (user question 2026-12-16, to propose with those results if the contrast term helps; not written, not run): weight every sample-and-gene entry
  of the contrast term by its read count, e.g. count / (count + k) with k a few tens of reads, so that changes of well-counted genes weigh more and noise in
  low-count genes fades. Not a weight per gene by typical expression (it down-weights the inducible operons, low in most samples) and not the linear scale
  (the most abundant genes dominate).
  RESULTS (jobs 23058329, 23058330; `work/embedding_variants/evaluate_directions_23058330.log`, `stage3/`): (1) the replicate penalty is what holds the
  specific directions back: without it (abl_pen0) pairs in order glycerol 0.82 -> 0.93, carbon 0.84 -> 0.90, with everything off (abl_all0) 0.94 / 0.91,
  level with the genes, but the technical values come back between replicates (R2 0.004-0.017 -> 0.02-0.06, all off 0.02-0.12) and the held-out 15 C level
  stays lost (0.82-0.86); the KL term does nothing, dropout and the alignment terms little, three times the epochs overfit (TEST NLL 6.80). (2) 24 columns
  fitted on the shipped model's residuals (PCA or autoencoder alike; not in the package): glycerol 0.71 -> 0.94, decoded glpD +0.7 -> +4.2 of +5.4, held-out
  15 C kept (0.97), carbon unchanged (0.80), temperature 0.93 -> 0.90, technical leakage up (0.03-0.09: the new columns have no penalty). (3) the contrast
  term: small (glycerol 0.71 -> 0.79 at weight 5, heat 0.83 -> 0.90 at 20, heat-shock genes decoded better, TEST NLL unchanged, 15 C 0.88). Nothing adopted.
  Penalty weights and squared error (same day; jobs 23062491, 23062492; `evaluate_penalty_23062492.log`; sweeps `models_pen01|pen03|pen_strand|pen_short|mse_log|mse_z`):
  on the 96-column shared-dispersion model a replicate penalty of weight 0.1 gives nearly all of what turning it off gives (pairs in order glycerol 0.92, carbon
  0.90; 0.3: 0.89 / 0.89) and keeps the technical values out between replicates (R2 0.01-0.03; off 0.02-0.06). Of the two targets strand purity is the one that
  costs the glycerol response (short-feature level alone, `pen_short`: glycerol 0.92; strand purity alone, `pen_strand`: 0.83; carbon 0.88-0.90 with either).
  The held-out temperatures stay poor at 96 columns whatever the penalty (15 C 0.73-0.86). `hparams.count_loss` (new; "nb" default, "mse_log", "mse_z": a squared
  error on the encoder's input scale in place of the count likelihood) on the shipped settings: log2 units give glycerol 0.83, carbon 0.84, 15 C 0.95, leakage
  as shipped, about what the shared dispersion gives at 24 columns, but decode the responses smaller (asr +3.6 against +5.0); z-scores (every gene the same
  weight) are worse than the shipped model (glycerol 0.65, carbon 0.78, oxygen 0.91). Nothing adopted.
  Penalty grid at 24 columns (same day; jobs 23063877, 23063878; `evaluate_grid_23063878.log`; sweeps `models_g24_s<strand weight>_f<short-feature weight>`, shared
  dispersion): the two targets stay out of the embedding between replicates at a tenth of the shipped weights (R2 from the whole embedding 0.03 / 0.02 at
  0.1 / 0.03, as at 1 / 0.3; a dropped target comes back: strand purity 0.18-0.22, short-feature level 0.27-0.31). At this width the penalty matters little:
  glycerol pairs in order 0.82 -> 0.86-0.89 with strand purity at 0.3 or less, carbon 0.80-0.83 whatever the weights (the carbon gain of the 96-column runs
  comes with the width, which costs the held-out temperatures); the short-feature level at full weight is worse (glycerol 0.80). Nothing adopted.
  48 columns (same day; jobs 23065163, 23065164; `evaluate_g48_23065164.log`; sweeps `models_g48_s01_f003`, `models_g48_s1_f03`): residual 48, shared dispersion and
  the penalty at a tenth (`--penalty-targets strand_purity:0.1,short_feature_level:0.03`) is the best compromise found: pairs in order 0.98 / 0.90 / 0.91 / 0.98 /
  1.00 / 0.90 (genes 1.00 / 0.91 / 0.96 / 1.00 / 1.00 / 0.90), held-out 15 C 0.90 and 44 C 0.82 (shipped 0.96 / 0.90, genes 0.88 / 0.96), the targets out of the
  embedding between replicates (0.04 / 0.04; scores 0.01-0.03), decoded glpD +3.5 of +5.6, 19 directions, TEST NLL 6.55 (shipped 6.29). With the shipped weights
  at 48 columns: carbon 0.83, glycerol 0.84. A CANDIDATE only: chosen on these six axes, not yet evaluated on calls, neighbours, replicates or out of fold;
  the user has not decided.
  Full evaluation of the candidates, the v1 model fitted on the current atlas, and the unpaired tests (2026-12-17; jobs 23079689, 23080439, 23079844,
  23080227, 23080415, 23080446, 23080835, 23080730, 23079862, 23079961; sweeps `outputs/sweeps/models_cv_g24|g36|g48_s01_f003` (8 seeds, `--cv`),
  `models_g48_s01_f003_shrink0`; scratch `work/v1_retrain/` (code of release v1.0.0 on the current samples, genes, labels and split), `work/driver_check/`,
  `work/unpaired_benchmark/` (plan `~/.claude/plans/linear-beaming-bentley-of-849dd003-...md`), `work/embedding_variants/evaluate_full_23080439.log`).
  (1) Candidates (shared dispersion, penalty at a tenth): the calls are those of the shipped model (same block encoders); 48 columns keeps the axis and decoded
  gains (carbon / glycerol pairs in order 0.90 / 0.91, decoded glpD +3.5, phase fold changes on TEST r 0.80 against 0.77), 36 columns is no better and unstable
  for heat and 44 C. COST found: neighbours agree less on phase and lab strain (kNN 0.84 -> 0.71, 0.90 -> 0.73; already at 24 columns), the short-feature level
  comes back between studies (R2 over all samples 0.18 -> 0.44; not within replicates), out-of-fold NLL 6.33 -> 6.55. The neighbour loss is the weak penalty
  (96-column ablations: penalty off 0.94 -> 0.70, push and pull off no loss) and is a matter of weight: the three call columns multiplied by 3 in the distance
  give 0.91-0.99 for every model, with the untrained labels and the same-study rate unchanged within 0.02 (`column_weight.py`). (2) v1 retrained: behind the
  shipped model on the axes (pairs in order 0.93 / 0.77 / 0.64 / 0.69 / 0.78 / 0.84), the calls (TEST balanced accuracy 0.88 / 0.95 / 0.92), technical leakage
  between replicates (0.34 / 0.29) and replicate SD; ahead only at 44 C and in thinning stability. (3) Not the cause of the small decoded responses: the input
  shrinkage (`--input-shrink 0`: same decoded values) and the decoder's covariate term (at most 0.15 log2 units of a signature gene's change; 11% of the decoded
  top responders for heat, 2-3% elsewhere). (4) Driver check (do the genes an axis is read from match the genes that respond): the candidates read asr and ydgU
  first for acid (shipped: ranks 821 and 296, led by malT and marA), three times the attribution on the glp operon, ibpB / htpG first for heat at 48 columns;
  the gad genes and evgA stay far down in every model; growth temperature unchanged. (5) Unpaired tests: the embedding beats the genes clearly only for acid
  (axis fitted with one category per study: pooled AUROC 0.96 against 0.73, range of the difference +0.09 to +0.33); on oxygen, carbon, glycerol and temperature
  the genes are level or ahead, the genes with the covariates regressed out linearly do as well as the embeddings at a fixed threshold, the embeddings do not
  retrieve untrained labels better than the genes, and a training set confounded with a technical property misleads the embeddings less than the genes but
  about as much as the genes with the covariates out (fragment size the worst for all). Thinning to 250,000 reads moves the embeddings' scores by about one
  replicate SD and the thinned library is its original's nearest neighbour in 59-61% (genes 99%); DNA-spiked twins (6 pairs) move the embeddings more than the
  genes on most axes. The same-study rate (0.34-0.36 against 0.56 for the genes) is the within-study push and control pull (off: 0.55), not better retrieval.
  Later the same day (jobs 23081584, 23081312, 23081313; `confounded_clean.tsv`, `evaluate_blocks_23081313.log`, sweeps `models_g48_b<columns per call>_f<short weight>`):
  the damage first put down to fragment size is library layout (single-end libraries have no fragment size and sat on one side): single-end against paired-end
  studies misleads every representation (loss of pooled AUROC 0.2-0.55), while fragment size among paired-end libraries misleads the embeddings far less than the
  genes or the genes with the covariates out (48 columns -0.07 / -0.05 / -0.11 for oxygen / carbon / glycerol, genes -0.10 / -0.29 / -0.38). Wider call blocks on
  the 48-column candidate (`--block-dims`, 4 or 9 per call) bring the neighbour agreement back (kNN phase / medium / lab strain 0.85 / 0.94 / 0.95 at 9 with the
  short-feature weight 0.3; shipped 0.84 / 0.88 / 0.90) but the added block columns carry the technical values between replicates (strand purity / short-feature
  level R2 from the whole embedding 0.04 / 0.04 at 1 column, 0.14 / 0.15 at 4, 0.24 / 0.29 at 9: the block encoders have no penalty), carbon pairs in order
  0.90 -> 0.86. The short-feature weight 0.3 against 0.03 at 1 column: kNN phase 0.71 -> 0.74, lab strain 0.73 -> 0.78, between-study leak 0.44 -> 0.36, but
  carbon 0.90 -> 0.82, held-out 15 C 0.90 -> 0.81, decoded glpD +3.5 -> +2.9. A weight on the single call columns in the distance stays the cleaner fix.
  Do not claim the embedding beats the expression itself for unpaired comparisons in general. Nothing adopted; the user has not decided.
  `examples/atlas_axes` has a `responses` step for its four axes (`run.sh axes | drivers | responses`; temperature per degree with `--within-x`), without
  `--drivers` (user, 2026-12-16).
  `drivers --joint-boot N` (default 1000; 2026-12-16): the seeds and the studies drawn again in one draw (`drivers.joint_bootstrap`;
  `joint_sd`, `joint_lo`, `joint_hi`, `joint_same_sign`, `joint_in_top` in the gene, unit and module tables; the line on the bars of the
  drivers figures, in place of the seed SD). The seed columns and `--study-boot` stay as they are: each holds the other source fixed. Modules
  also get `top_study` / `top_study_share` and `z_lo` / `z_hi` (the joint range on the scale of `z_net`, the line on the module bars); `drivers --modules`
  scores a RegulonDB regulator's activated and repressed targets as one regulon (`modules.whole_regulons`; `--directed-regulons` for the two sets) and
  draws one figure per source with 20 modules (`fig_modules_<contrast>_<source>`); in the gene, unit and module figures a bar is pale when its 2.5% to 97.5%
  joint range holds 0, the only stability mark drawn (user decision 2026-12-16, in place of the seed and study-draw paling); the acid example runs without `--gsea` (user decisions 2026-12-16). User decisions 2026-12-16: no stability filter on genes or modules, the single-study share is
  recorded and never a filter, no all-studies tier, genes are read as well as units.
  `train --fit` also offers `one-pass` (same blocks, one loss) and `unstructured` (no blocks) for
  comparison on the same `splits.csv`; `two-stage` is the default. `train --phase-head ordinal` fits
  the phase head on exponential < transition < stationary (proportional odds) instead of the two
  classes; `binary` is the default and the call (`p_stationary`) is scored the same way for both.
  `ecoli_atlas drivers` (`drivers.py`) ranks the genes that move a head's score between two of its
  classes by integrated gradients; attribution sign = effect on the score, `direction` = up or down in the data.
  It averages over the `seed_<n>` bundles of a sweep and adds the attributions up over expression
  units (neighbouring same-strand genes correlated within studies); the unit table is the one to read. `drivers --axis
  axis_<name>_summary.json` attributes an `axes` dimension instead of a head (its saved weights apply to the embedding
  columns standardised as `axes` did for the fit, not to the raw `embedding.tsv`); with a sweep it refits the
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

Comparison across models (user, 2026-12-17): after this round every example is to be generated with three bundles: the v1 model fitted on the current
atlas, the shipped model and the new best model. For the first the package has the fit `classifier_autoencoder` (`train --fit classifier-autoencoder`;
`models.ClassifierAutoencoder`, `train.fit_classifier_autoencoder`, `config.CLASSIFIER_AUTOENCODER` = the tuned sizes, learning rates and loss weights of the v1
bundle's manifest, 40 / 60 epochs; encoder input `input_scale: cpm` = z-scored linear counts per million over the training pool; current labels, split and
alignment identities; tests in `tests/test_classifier_autoencoder.py`). Package files describe it by its design and do not name v1. `evaluate` gives it no count
measures. The bundle is to go to `outputs/sweeps/models_classifier_autoencoder` (`work/v1_retrain/bundle_check.sbatch`: train, acid axis and drivers, benchmark
beside the embeddings of the release's own code in `work/embedding_variants/stage3/v1_retrain`; `work/v1_retrain/to_bundle.py` converts the release-code networks
instead and is not needed once the native fit is checked).
Block penalty (jobs 23083286, 23083287; `evaluate_blockpen_23083287.log`): with `hparams.block_penalty` the wider call blocks keep their neighbour agreement and
lose most of the technical leak between replicates (4 columns per call: strand purity / short-feature level R2 0.14 / 0.15 -> 0.05 / 0.09 at penalty 10; 9 columns:
0.24 / 0.29 -> 0.10 / 0.15); 4 columns with penalty 10 (`models_g48_b4_p10`): pairs in order 0.96 / 0.88 / 0.92 / 0.98 / 1.00 / 0.85, kNN 0.75 / 0.92 / 0.88
(shipped 0.84 / 0.88 / 0.90), short-feature level between studies 0.28 (candidate 0.44, shipped 0.18), decoded glpD +3.4, phase call on TEST 0.955 balanced
accuracy (0.928). Nothing adopted.

Weights of the calls in distances (2026-12-17, scaffolding only, no model trained with it yet): `hparams.block_scale` / `train --block-scale phase=3,...` =
a factor on a call's standardised block inside the embedding (`AtlasModel.block_scale`, made from the hyper-parameters, not in the state dict, so earlier
bundles load unchanged; `embedding_blocks[..]["scale"]` in the manifest; tests in `tests/test_block_scale.py`). The user prefers the weight in the embedding to
a weighted distance in `neighbors` / the viewer. Per-call block sizes with the block penalty are being tried (jobs 23084480, 23084481, `models_g48_c<phase>_<medium>_<lab>[_bf03]`,
`hparams.block_penalty_factors` = the blocks' own target factors).

Per-call block sizes (jobs 23084480, 23084481; `evaluate_percall_23084481.log`, `block_leak_percall.tsv`; block penalty 10, 8 seeds): what counts is a call's
share of the columns, not its own width: phase 9 / medium 1 / lab strain 4 (`models_g48_c9_1_4`) gives kNN phase / medium / lab strain 0.86 / 0.88 / 0.88 (shipped
0.84 / 0.88 / 0.90; 9 / 9 / 9 gave phase 0.77, 9 / 1 / 9 phase 0.78 and lab strain 0.98, 16 / 1 / 4 phase 0.88), pairs in order 0.98 / 0.87 / 0.90 / 0.98 / 1.00 / 0.81,
decoded glpD +3.3, leak from the whole embedding 0.06 / 0.09. Every block alone holds little of the targets between replicates (R2 0.00-0.03 up to 9 columns,
0.04-0.06 at 16; residual 0.02 / 0.03), so per-call penalty factors are not needed; the blocks' own short-feature factor at 0.3 (`_bf03`) lowered nothing and
cost phase agreement (0.81). Next to try: the scale factors (`--block-scale`) on blocks of one column, which add weight without columns.

Scale factors on one-column call blocks (jobs 23085672, 23085673; `evaluate_scale_23085673.log`; `models_g48_sp<phase factor>_sl<lab strain factor>`, 8 seeds): the
weight works without columns and without leak (strand purity / short-feature level between replicates 0.04 / 0.04, as the candidate). kNN phase / medium / lab
strain: factors 2 / 1 / 2 0.78 / 0.86 / 0.93; 3 / 1 / 2 0.90 / 0.85 / 0.88; 4 / 1 / 2 0.92 / 0.84 / 0.85; 3 / 1 / 1 0.91 / 0.85 / 0.67 (shipped 0.84 / 0.88 / 0.90):
the calls compete, a larger phase factor takes from lab strain. With 3 / 1 / 2: pairs in order 0.95 / 0.85 / 0.92 / 0.98 / 0.99 / 0.89 (candidate 0.98 / 0.90 /
0.91 / 0.98 / 1.00 / 0.90), decoded glpD +3.3, calls unchanged. The neighbour table of `benchmark.py` rescales the columns and does not show the factors; read
`knn_agreement` of `evaluation.json`. Nothing adopted; no out-of-fold evaluation of a scaled model yet.

Weighted candidates with the study folds (jobs 23088097, 23088098; `evaluate_scale_cv_23088098.log`; `outputs/sweeps/models_cv_g48_sp3_sl2`,
`models_cv_g48_sp3_sm15_sl25`): factors phase 3 / medium 1.5 / lab strain 2.5 on the 48-column candidate is the best found: kNN 0.85 / 0.87 / 0.94 (shipped
0.84 / 0.88 / 0.90), pairs in order 0.96 / 0.88 / 0.94 / 0.98 / 1.00 / 0.91 (shipped 0.98 / 0.80 / 0.71 / 0.93 / 0.98 / 0.83), held-out 15 C 0.84 and 44 C 0.90
(shipped 0.96 / 0.90), leak between replicates 0.04 / 0.04, decoded glpD +3.3, phase fold changes on TEST r 0.80 (0.77), calls on TEST and out of fold those of
the shipped model (same block encoders). Its costs against the shipped model: the short-feature level between studies (R2 over all samples 0.41 against 0.18),
out-of-fold NLL 6.57 against 6.33, held-out 15 C. The folds score the calls and the count fit only; neighbours, axes and leakage are not out of fold.
PROPOSED as the "new best model" of the three-way comparison of the examples; the user has not decided.

Three-way runs of the examples (2026-12-17/18; jobs 23090823, 23092395; `work/three_way/run_model.sh`, `three_way.sbatch`, `compare_models.py`): every example
for the shipped model, the proposed best model (`models_cv_g48_sp3_sm15_sl25`) and the comparison model (`models_classifier_autoencoder`), in copies under
`work/three_way/<model>/examples/` (the folders of `examples/` untouched; links to the inputs, `MODELS=` the bundle), status in `work/three_way/<model>/status.tsv`,
side-by-side tables and `report.txt` in `work/three_way/comparison/`. Shipped and best: all 17 steps ran. Comparison model: all but what needs a count decoder
(`atlas_vs_single_study`, the study-leakage panel of `atlas_model_figures`); the `--strict` check of the LB figures fails for it on rounding (embedding
re-computed to 0.0005). `embed` from inGEST results works for it. Its expression values for units and responses come from counts without GC cleaning, so its
unit table has 3,009 units against 3,184 and its "data alone" tables differ a little from the other two.

Shipping the weighted 48-column model (user decision 2026-12-17: `models_cv_g48_sp3_sm15_sl25` becomes the atlas model). Committed on `main` that day, not
pushed: b1b910c (axes --scale, drivers --joint-boot, responses), 94f9724 (examples), fb599da (shared dispersion, --block-scale), 5bdf8e4 (classifier-autoencoder).
Taken out of the package before those commits as one-off trials (user decision): `hparams.contrast_w` with `losses.within_study_contrast`, `hparams.count_loss`
(the squared errors), the linear decoder (`dec_depth` 0) and `hparams.block_penalty` / `block_penalty_factors`; the code is
`work/embedding_variants/removed_trials/trial_options.patch`. The shim that let bundles recording them as off still load (`config.RETIRED_HPARAMS`) was dropped the same day (user decision):
EVERY bundle trained in this session before the removal (`models_classifier_autoencoder`, `models_cv_g*`, `models_g48_sp*`, ...) fails to load on the unknown names
and needs that patch or a retrain; `outputs/models` and the archived bundles load. The sweep bundles trained with one (`models_g48_b*_p*`, `models_g48_c*`, `models_mse_*`, `models_lin*`, the contrast runs) need that patch.
Every mention of these options in the notes above is history.
The new settings are the package defaults since acf8b97 (`config.PENALTY_WEIGHTS`, `BLOCK_SCALE`, `HParams.res_dim` 48, `dispersion` "shared"; a bundle
without those keys loads with `LEGACY_HPARAMS`). Release training (user decision: retrain anew from the committed defaults, not a copy of the sweep bundle):
job 23104489 (log `work/embedding_variants/train_release_23104489.log`) reproduced `models_cv_g48_sp3_sm15_sl25` exactly (embedding identical) and IS `outputs/models`
since 2026-12-17 (selected seed 1); the bundle before it is `outputs/archive/models_2026-12-17`. The folders of `examples/` still hold runs on the earlier bundle:
the user reorganises the examples first, no rerun before that. The models asset is rebuilt (`work/release_v2/ecoli_atlas_models_v2.tar.gz`, SHA-256 a15963c7..., 320 MB; the earlier one beside it as
`ecoli_atlas_models_v2.before_2026-12-17.tar.gz`) and pinned in `download.py` (a49a01a). Uploaded on 2026-12-17 with `gh release upload --clobber` (digest checked through the API;
`SHA256SUMS` too) and the tag `resources-v2` moved from 4eb0657 to a49a01a and pushed, on the user's word. `main` on GitHub was still at a3a6acd then: until
`main` is pushed its `download.py` rejects the new asset. The training-data asset is unchanged (same split and missing-gene table). STILL TO DO: rerun every example and
update the READMEs' numbers; the asset REPLACES the models asset of
`resources-v2` (user decision 2026-12-17; the user uploads; checkouts with the earlier pinned checksum will reject the new file).

Examples reorganised (2026-12-17, user decisions; plan `~/.claude/plans/linear-beaming-bentley-of-849dd003-...md`; uncommitted until the user says). THIS
SUPERSEDES the example names and output paths in the notes above. (1) Names: `atlas_*` = atlas tables only, `ingest_atlas_*` = reads through inGEST first:
`atlas_oxygen_axis`, `atlas_carbon_source_axis`, `atlas_glycerol_axis`, `atlas_temperature_axis` (the four axes of the former `atlas_axes`, one folder each),
`atlas_csrA_knockout`, `atlas_GSE128997_uti`, `atlas_GSE224463_rpoS_stress_time_courses`, `ingest_atlas_GSE147611_greAB_deletion`, `ingest_atlas_GSE271069_*`,
`ingest_atlas_GSE67402_*`; the others kept their names. (2) Outputs: `ingest/` (the inGEST run: `ecoli_ingest run --directory ingest --config config.yaml`; the
finished runs were moved there and `run -n` reports nothing to do) and `atlas/` (everything else), no other output folder; `INGEST_OUT=` / `ATLAS_OUT=` /
`MODELS=` override. In `atlas/` every file starts with its step: `axis_`, `drivers_whole_`, `drivers_by_study_`, `responses_`, `overview_`, `embed_`,
`extract_`, `compare_`, `neighbors_`, `figures_`, `casestudy_`, `deseq_` (DESeq2 run by an example's own R script on atlas counts; what the inGEST workflow
runs stays in `ingest/`), `view_atlas.html`. Exceptions: `atlas_vs_single_study` has folders `atlas/deseq_<condition>/`; the genotype follow-up has
`atlas/genotype_tables/`, `atlas/genotype_figures/`, `atlas/genotype_samples.tsv` and `breseq/reference/` (its scripts share two folders, `scripts/common.py`).
(3) Package: `--prefix TEXT` on `axes`, `drivers`, `responses`, `embed`, `extract`, `compare`, `neighbors`, `figures`, `casestudy` (`outputs.py`:
`run_prefixed` in `cli.main` writes to a working folder and moves under prefixed names, `prefixed_name` = the naming rule; `responses --drivers-prefix`;
`outputs.embed_output` lets `axes --query`, `compare --embeddings`, `view --embeddings` read an `embed_`-prefixed folder or an embedding file under any
prefix; tests `tests/test_outputs.py`). (4) Every axis example runs two driver sets (whole axis = `--contrast lowest:highest`; by study = `--within-study
--by-study`) and `responses --drivers` with the by-study set (this replaces the 2026-12-16 decision not to compare them in `atlas_axes`). (5) Fits: acid has
one fit, its within-study fit and `compare` step are gone (`overview_acid_by_study.tsv` keeps the per-study table); heat shock keeps both fits
(`axis_within_*`, `compare_*`); temperature drivers and responses per level, not per degree (`--within-x` taken off); csrA is the WHOLE fit now (trial on the
new model: mutant minus wild type +0.77 / +0.17 / +2.05, all pairs in order, 8 / 8 / 7 of 8 seeds, cosine with the within-study fit 0.89; the studies lie at
different places on the one scale, so `scripts/axis_groups.py` reads a genotype against its study's wild type). (6) Outputs of the earlier bundle were moved
to `before_2026-12-17/` in each example (the user deletes them after the reruns); the old run logs at the top of the example folders are to be deleted (user
request). (7) STILL TO DO: rerun every example on the new bundle (SLURM for drivers / responses / figures; ask first), then replace the READMEs' numbers
(each README carries a status note saying its numbers are of the earlier bundle); `work/three_way/run_model.sh` still uses the old names and layout.
Run on the new model so far, on the work node: the axis steps of oxygen, acid and csrA, csrA neighbours, and `run.sh atlas` of GSE147611.

Example folders renamed again (2026-12-17, user decision, after the `atlas/` and `ingest/` folders made the prefixes redundant): NO `atlas_` / `ingest_atlas_`
prefix. Current names: `oxygen_axis`, `carbon_source_glycerol`, `carbon_source_organic_acid`, `carbon_source_other_sugar` (each against glucose; they replace
`carbon_source_axis` and `glycerol_axis`, user decision: other sugars lay halfway along the sugar / non-sugar axis, 0.43, though fitted as sugar), `temperature_axis`, `low_pH_growth` (was `acid_axis`), `heat_shock_treatment` (was `heat_shock`), `csrA_knockouts` (plural),
`model_figures`, `lab_strain_exponential_LB_variation`, `lab_strain_exponential_LB_variation_genotype_followup`, `atlas_vs_single_study` (kept: "atlas" is its
subject, not a prefix), `GSE128997_uti`, `GSE224463_rpoS_stress_time_courses`, `GSE147611_greAB_deletion`, `GSE271069_nutrient_stress_time_course`,
`GSE67402_growth_starvation_time_course`. Every older example name in this file refers to these.

Driver figures (user decision 2026-12-17, replacing the pale bars of 2026-12-16): in `fig_drivers_*`, `fig_units_*` and the drivers' `fig_modules_*` a bar is
coloured by the change in the data on a shaded scale (`figures/plotting.change_colours`: red up, blue down, full colour at 3 log2 for genes and units and at 2
for a module's `mean_log2fc`), no bar is pale, and the ranges have caps (`plotting.range_bars`); the responses figures keep red / blue by sign, with caps. Why:
a positive attribution with a negative change (the glycolate, propionate and acetate modules "towards glucose") read as if reversed; it is not (the fall of
those genes moves the score towards glucose).

`carbon_source` example, FINAL form of 2026-12-17 (user decisions in this order; it supersedes the three-axes note below): one axis, the quality of the
carbon source, acetate + pyruvate = 0 and glucose = 1 (`carbon_quality` of `scripts/carbon_levels.py`; compounds read from the evidence quotes by keyword,
`scripts/carbon_common.py`), fitted on exponential cultures of WILD-TYPE / REFERENCE strains in defined minimal medium (15 poor in 7 studies, 183 glucose in 55;
every pair in order in the 5 paired studies), every other carbon source only scored (`run.sh overview`: glucose 6-phosphate 1.03, GlcNAc 0.90, gluconate 0.83,
sorbitol 0.72, fructose 0.69, xylose 0.66, glycerol 0.50, fumarate 0.28, glucarate 0.26, succinate 0.21, pyruvate 0.18, ribose 0.12, acetate 0.10, galactose
0.01), `run.sh colinearity` (each compound against its own study's glucose cultures, embedding cosine and expression correlation, pairs of different studies
only, heat maps ordered by clustering), drivers (glc, gcl, glxR, allB, prp, xyl, rbs operons low and the ribosomal operon high towards glucose) and responses
(Crp z -12.9). Why wild type only: "untreated" does not exclude mutants; GSE156143 has a crp cyaA strain and GSE64848 delta-crp strains among their glucose
cultures, which made the three paired glycerol contrasts disagree (cosines 0.30 / 0.18 / -0.54; wild type only 0.54), and 86 of 137 glycerol samples are one
engineered-strain study. Tried and dropped: sugar against non-sugar, glucose against any other source, a separate glycerol axis (14 wild-type glycerol
cultures; poor sources score as high on it), four acids as the low end (same axis: cosine 0.99), galactose in the low end (user: awkward).
Neighbours and the call weights (same day): on the examples the new model's neighbours are not clearly better (phase mixed; medium agreement worse in several
groups of GSE224463 and GSE271069; csrA mutants find no csrA mutant of another study with either model). Scan without training
(`work/neighbor_weights/bench.py`, `grid.tsv`: call columns of the saved embeddings rescaled, 8 seeds, 46 weight sets, 11 label sets): kNN phase / medium / lab
strain 0.89 / 0.83 / 0.90 at the shipped 3 / 1.5 / 2.5; 0.93 / 0.94 / 0.99 at 4 / 3 / 4; 0.93 / 0.98 / 0.98 at 4 / 4 / 4; the untrained labels (oxygen, carbon
source, temperature class, treatment, base medium, strain, perturbed gene, whole condition) hardly move over the grid, so the scan cannot say when a weight is
too large. Training of the two sets: jobs 23126336 (`outputs/sweeps/models_cv_g48_sp4_sm3_sl4`) and 23126337 (`models_cv_g48_sp4_sm4_sl4`), `--hparams
work/neighbor_weights/<name>.json`, logs `work/neighbor_weights/train_*.log`. The user asked that the session evaluate them when done, then cancel its
interactive job; nothing is to be adopted without the user (a new shipped bundle = new release asset and checksum).
RESULT of the weight trial (both jobs completed in 37 min; `work/neighbor_weights/evaluate.sh`, `eval_<bundle>/`, `grid_<bundle>.tsv`; nothing adopted):
(a) the benchmark on the trained embeddings, kNN phase / medium / lab strain, 8 seeds: shipped 0.89 / 0.83 / 0.90; trained 4 / 3 / 4: 0.91 / 0.92 / 0.97; trained
4 / 4 / 4: 0.89 / 0.96 / 0.96 (the shipped embeddings merely rescaled: 0.93 / 0.94 / 0.99 and 0.93 / 0.98 / 0.98, so training with the weights gives LESS than
rescaling); untrained labels unchanged. (b) the package's own `knn_agreement` (8-seed mean): 0.85 / 0.87 / 0.94 -> 0.81 / 0.92 / 0.99 and 0.81 / 0.95 / 0.98: phase
down by its definition, up a little by the benchmark's. (c) calls, count fit (cv NLL 6.57 / 6.58 / 6.60), phase fold changes (r 0.80 / 0.79 / 0.79) and leakage
between replicates unchanged. (d) the examples' neighbours: medium agreement is repaired (mean over the groups of GSE224463, GSE271069, GSE147611: earlier model
0.94, shipped 0.83, 4 / 3 / 4 0.91, 4 / 4 / 4 0.93; GSE224463 wild type in cold 0.73 -> 0.98, high osmolarity 0.61 -> 0.98) and phase agreement 0.95 -> 0.96; the
casamino-acid cultures of GSE271069, a medium without a class, agree less on medium (CAS_P2 1.00 -> 0.62). (e) COST seen on the selected seed: the axes of the
small examples order fewer pairs with the retrained bundles (low pH 1.00 -> 0.88 for both, csrA 1.00 -> 0.93, heat shock 0.90 -> 0.85 / 0.77; oxygen 0.97 ->
0.99 / 0.94, temperature 0.97 -> 0.98 / 0.99, carbon source 1.00); one seed each, not checked over the 8 seeds. `axes` divides every column by its atlas SD, so
this is the retraining (the weights enter the alignment terms), not the factors themselves. MY RECOMMENDATION, for the user to decide: do not retrain; change
the factors of the SHIPPED bundle to 4 / 3 / 4 without training (the factor is a multiplier on the call columns made from `hparams.block_scale`: edit the
manifests' `block_scale` and `embedding_blocks[..].scale` and rewrite `embedding.tsv` of the bundle and of every seed). That gives the larger neighbour gain
(0.93 / 0.94 / 0.99) and leaves calls, axes, drivers and responses exactly as they are; it still changes the bundle's files, so the release asset and its pinned
checksum have to be replaced again. Before that, check the 8-seed axis ordering if a retrained bundle is preferred.
Training weight against use weight (2026-12-18; `work/neighbor_weights/four_way.py`, `four_way.tsv`, 8 seeds; no training): the four bundles trained with call
weights 1 / 1 / 1 (`models_cv_g48_s01_f003`), 3 / 1.5 / 2.5 (shipped), 4 / 3 / 4 and 4 / 4 / 4, their call columns set to the SAME use weights. The larger the training
weight, the longer the residual block (mean squared length 123 / 230 / 341 / 366: the within-study push has to make up for the heavier, frozen call columns) and
the worse everything at any use weight: at use weights 4 / 3 / 4 kNN phase 0.97 / 0.93 / 0.91 / 0.90, medium 0.97 / 0.94 / 0.92 / 0.91, lab strain 1.00 / 0.99 / 0.97 /
0.97; at 3 / 1.5 / 2.5 phase 0.95 / 0.89 / 0.85 / 0.83. Untrained labels a little better too at the lowest training weight (whole condition 0.113 against 0.108). Axes
(pairs in order, 8-seed means) level or better: oxygen 0.98 / 0.96 / 0.96 / 0.96, temperature 0.98 all, low pH 1.00 / 1.00 / 0.98 / 0.98, heat 0.90 / 0.91 / 0.86 / 0.85,
csrA 0.94 / 0.91 / 0.96 / 0.96, carbon quality 1.00 all. So: train WITHOUT weights and set the weights afterwards. To do it in the package the alignment terms
would be computed on the embedding without the factors (then the defaults reproduce `models_cv_g48_s01_f003`'s networks and only the factors differ). Not
done; the user decides (a new shipped bundle = new asset and checksum). PACKAGE CHANGE 2026-12-18 (user decision): the call weights apply after training only. `hparams.block_scale_trained` (default False):
`AtlasModel.unweighted()` takes the factors off for the decoder (`decode` takes the written embedding) and for the alignment terms of `train.run_epochs`, so
the fit is that of factors 1 / 1 / 1 whatever `block_scale` is; a bundle without the key (all made before) loads with `block_scale_trained` True
(`LEGACY_HPARAMS`) and behaves as trained. Test in `tests/test_block_scale.py` (residual block and decoded rates equal with and without a factor). The shipped
bundle in `outputs/models` is still the one TRAINED with 3 / 1.5 / 2.5: a retrain with the new code (= the networks of `models_cv_g48_s01_f003`), the choice of
the factors for it, the asset and the checksum are open, the user decides. Dispersion and covariate trials (user, 2026-12-18; scratch copy `work/qc_dispersion_trial/code` of the working tree, options NOT in the repository; jobs
23166515-19, `outputs/sweeps/models_trial_baseline|theta6|theta8|theta12|tiedcov`, 8 seeds with folds, `work/qc_dispersion_trial/<name>.json`, logs in `logs/`):
(1) `hparams.theta_fixed` holds the shared dispersion at 6, 8 or 12 (fitted: 4.35 in every seed of the shipped model, a tolerated spread of 48% beyond counting
noise; per gene in the earlier model: median 3.6, 5% of genes below 1.2): is a laxer noise level why large specific changes are decoded too small (asr +5.9
of +8.9, glpD +3.5 of +5.6)? The user asked for values near the fitted one, not 10 / 20 / 50. (2) `hparams.tied_covariates`: the decoder's linear covariate term
is also taken off the residual encoder's input (z-scored log2 expression: term / (ln 2 x gene SD); masked entries stay 0; block encoders untouched), one set
of weights for both sides, in place of the asymmetry (decoder term for 12 covariates, inputs cleaned of GC only, penalty on two values). `baseline` = the same
copy with neither option, the control (and what a retrained shipped model would be). The user said to wait with repackaging until these and the one-pass
trial are read. RESULT of the dispersion and covariate trials (`work/qc_dispersion_trial/evaluate.tsv`, `decoded.tsv` = `decoded.py`: the decoder at the saved embeddings,
differenced within studies, against the examples' observed responses; 8 seeds; neither adopted). `baseline` (the working tree's code, weights after training)
is what a retrained shipped model would be: residual length 121 (as the no-weight candidate), package kNN phase / medium / lab strain 0.87 / 0.91 / 0.98 with the
default factors 3 / 1.5 / 2.5 (shipped bundle 0.85 / 0.87 / 0.94), calls identical. (1) Dispersion held at 6 / 8 / 12 against the fitted 4.34: the decoded
responses hardly move (slope of decoded on observed over the 100 largest responses: low pH 0.76 -> 0.76 / 0.76 / 0.79, heat 0.63 -> 0.65 / 0.66 / 0.67, oxygen
0.77 -> 0.79 / 0.79 / 0.80, carbon quality 0.93 -> 0.92 / 0.91 / 0.94; asr +6.0 -> +6.2 of +10.1), while the short-feature level between studies rises (0.43 ->
0.53 / 0.52 / 0.58) and so does the same-study rate (0.34 -> 0.38). A lax dispersion is NOT why large changes are decoded too small. (2) Tied covariates: no
gain anywhere; GC slope comes into the embedding (within replicates -0.01 -> 0.12, all samples -0.01 -> 0.19: the inputs are already cleaned of GC with the
mechanistic offset and the tied term takes GC off a second time, a flaw of this trial's design), the short-feature level between studies 0.43 -> 0.56, csrA
pairs in order 0.94 -> 0.84. The decoder already gives back 63-93% of the largest responses.
Call-independence trial (user, 2026-12-18, after the one-pass result: keep the blocks, penalise the rest of the embedding for predicting the calls, try an
adversary too; scratch copy `work/call_independence_trial/code`, options not in the repository; jobs 23167237-41, `outputs/sweeps/models_callindep_ctrl|indep03|
indep3|adv5|indep3_adv5`): one-pass fit, 4 columns per call, factors 1, the replicate penalty on the whole embedding, the phase-order term added to the one-pass
loss, and (a) `hparams.indep_w` 0.3 or 3: the mean R2 of every call-block column from the residual block within the batch (linear, `within_group_r2`, targets
detached) or (b) `hparams.adversary_w` 5: an MLP trained alongside (three steps a batch) to read the call columns from the residual, the encoder penalised by its
R2 floored at 0; `ctrl` has neither. On the test data the linear penalty took that R2 from 0.44 to 0.04; the adversary alone did not move it in 25 epochs.
Weighted iModulons (user decision 2026-12-18; uncommitted until the user says): `modules.tsv` has `gene_weights` (the signed weights of PRECISE-1K's M matrix,
in the order of `genes`; `build_module_table`; `atlas_data/modules/modules.tsv` rebuilt from its saved sources, the other columns identical, the file before as
`modules.before_2026-12-18.tsv`). `modules.member_weights` = weight / mean absolute weight of the matched members (mean 1); `membership` puts the absolute value
in G (`drivers`), `signed_membership` the signed one in S (`responses`: the change projected on the iModulon); both scoring functions draw their random sets
with the module's weights (`_null_weights`; for unweighted modules the null is the one of before, to the digit); tables get `weighted`;
`--unweighted-modules` on `drivers` and `responses`. Carbon-source axis, weighted against unweighted: iModulon z correlated at 0.96 (drivers) and 0.99
(responses), 17 and 19 of the 20 largest shared; FucR/AllR/AraC 17.3 -> 24.1, YgbI 9.8 -> 6.1, Pyruvate-1 5.4 -> 7.6 among the drivers; RegulonDB and KEGG
unchanged (`work/weighted_modules/`).
Default call weights 3 / 3 / 3 (user decision 2026-12-18; `config.BLOCK_SCALE`; uncommitted until the user says), from the scan of use weights on
`models_trial_baseline` (`work/neighbor_weights/scan_models_trial_baseline.tsv`, 8 seeds): kNN phase / medium / lab strain 0.95 / 0.98 / 0.99, lowest seed 0.93,
calls 0.22 of the squared length (3 / 1.5 / 2.5: 0.95 / 0.88 / 0.98). This sets what a NEW training writes; `outputs/models` is still the bundle trained with
3 / 1.5 / 2.5 in the fit, and repackaging stays on hold. Every "default 3 / 1.5 / 2.5" above is history.
NEW SHIPPED BUNDLE 2026-12-18 (user: "commit the updated 3/3/3 model, push and build a new release_v2 bundle"): `main` pushed at 001cd3b (f1be5f4 weighted
iModulons, 001cd3b default weights). Release training job 23181291 from the committed defaults (log `work/release_2026-12-18/train_release_23181291.log`,
selected seed 1) IS `outputs/models` now: trained without weights in the fit, factors 3 / 3 / 3 on the written embedding; the bundle of 2026-12-17 is
`outputs/archive/models_2026-12-18`. Against it (8 seeds, `work/release_2026-12-18/evaluate.tsv`): calls identical; package kNN phase / medium / lab strain
0.85 / 0.97 / 0.99 (0.85 / 0.87 / 0.94); calls 0.22 of the squared length (0.09), residual length 124 (230); count fit out of fold 6.560 (6.572); axes level
(oxygen 0.99, temperature 0.98, carbon and low pH 1.00, heat 0.90, csrA 0.95); leaks unchanged; same-study rate 0.35 (0.32). Split and missing-gene table
unchanged, so the training-data asset stays. Models asset rebuilt: `work/release_v2/ecoli_atlas_models_v2.tar.gz`, SHA-256 6ee54592..., 320 MB (the one before
as `.before_2026-12-18.tar.gz`), pinned in `download.py` (UNCOMMITTED). NOT YET DONE, each on the user's word: commit of the checksum, upload to `resources-v2`
with `--clobber` (and `SHA256SUMS`), moving the tag, push. Until then GitHub `main` pins the earlier asset, which is still the one on the release. The
examples' neighbour tables of the bundle before are in `work/release_2026-12-18/neighbors_before/`.
GO terms as modules, sources by kind (user decisions 2026-12-18; uncommitted until the user says): the examples no longer run `drivers --gsea` (the
`gsea_<contrast>_up|down` tables and figures; deleted from the `atlas/` folders; the option stays in the package, and the LB example's own `figures_gsea_batch_*`
panel is another analysis). In their place `drivers --go` / `responses --go` (with or without `--modules`; `modules.go_module_table`, `read_module_tables`) score the
package's GO terms like any module, and a module's `source` (`modules.source_of`) is the kind for KEGG and GO: `kegg_pathway`, `kegg_module`,
`go_biological_process`, `go_molecular_function`, `go_cellular_component`, beside `regulondb` and `imodulon`; FDR, the in-top shares and the figures
(`fig_modules_<contrast>_<source>`) are per source, so there is no pooled `_kegg` figure any more. Every example's `MODULES` is `--modules <table> --go`.
OUTPUT FILE NAMES (user decisions 2026-12-18, plan `~/.claude/plans/linear-beaming-bentley-of-849dd003-...md`; uncommitted until the user says). THIS SUPERSEDES
every output file name in the notes above (and the `drivers_whole_` / `drivers_by_study_` prefixes). One pattern, written by the package itself:
`<step>[_<variant>]_<subject>_<content>[_<detail>].<ext>`; no `fig_` (a figure has the name of the table it draws), the subject without `axis_`, a step's JSON is
`..._summary.json`, no reading of the old names. `drivers` names its variant itself: `drivers_across_atlas_<axis or head>_{genes,units,modules}.tsv` (a contrast
of two classes; the contrast is in the JSON and the titles, in the name as `_<low>_to_<high>` only when one run makes several) and
`drivers_within_study_<..>_...` (`--within-study`), figures `..._genes`, `..._units`, `..._modules_<source>`, `..._gsea_up|down`. `responses`:
`responses_<..>_{genes,units,modules}.tsv`, `responses_<..>_modules_<source>`, `responses_<..>_vs_drivers_units|modules`, `responses_<..>_summary.json`; it finds
the drivers by those names (`--drivers-prefix` only for runs written under another prefix). `axes`: figures `axis_<name>_distributions|series`,
`axis_<x>_by_<y>`, `axis_heads_*`. `neighbors`: `pairs.tsv` (was `neighbors.tsv`; `compare` keeps `neighbors.tsv`); `extract`: `summary.json`; `figures`:
`metrics.json` and panel figures without `fig_`. Examples: no `--prefix` on drivers and no `--drivers-prefix`; heat shock's second fit is `axis_within_study_*`;
levels tables `axis_<name>_metadata.tsv`; csrA DESeq2 files `deseq_<study>_{counts,samples,results}.tsv`; overview and colinearity figures without `fig_`.
Axis example folders renamed (user decision 2026-12-18; `git mv`, uncommitted until the user says): `axis_oxygen` (was `oxygen_axis`), `axis_temperature`
(`temperature_axis`), `axis_carbon_source_quality` (`carbon_source`), `axis_heat_shock` (`heat_shock_treatment`), `axis_csrA_knockout` (`csrA_knockouts`).
`axis_acid` (`low_pH_growth`; the user's name for it). Every older example name in this file refers to these.
`atlas_vs_single_study` on the bundle of 2026-12-18 (user request; README rewritten, uncommitted; the same comparison on each of the 8 seeds in
`work/avs_seeds/`, `by_seed.tsv`). Genes: the atlas is ahead of the meta-analysis for phase in every study and seed (0.63 against 0.56), and on average for
temperature (0.34-0.38 against 0.30) and oxygen (0.33-0.37 against 0.32), not study by study (p 0.23, 0.31). Placing without a control: ahead below 37 C (0.86
against 0.74) and for low-oxygen samples (0.81 against 0.71); NOT above 37 C any more (0.79 against 0.85; 24-column model 0.99) nor for phase. Specificity is
NOT a steady gain: |r| of the atlas score with phase or medium is 0.28 / 0.13 / 0.28 on average (meta 0.61 / 0.37 / 0.61) but ranges over the seeds 0.09-0.48
(temperature) and 0.14-0.45 (oxygen), and it moved as much between the last three bundles (oxygen 0.26, 0.09, 0.42); on the shipped seed the oxygen score
follows the phase call at 0.42. Do not quote one seed's specificity as a property of the model.
`atlas_vs_meta_analysis` (was `atlas_vs_single_study`; user decisions 2026-12-19, plan `~/.claude/plans/linear-beaming-bentley-of-849dd003-...md`; uncommitted
until the user says; it supersedes the note above on the example's figure). Figure of TWO rows (`scripts/fig_summary.py`, was `fig_value_added.py`): genes =
share of the held-out study's strong genes with the direction right (one other study, meta-analysis, atlas decoder: all from the same studies); samples =
AUROC without a control (one other study, meta-analysis, the embedding axis fitted on the same studies, and set apart the whole-atlas axis or call).
`run.sh` runs the comparison on every seed (`atlas/seeds/seed_<n>/`, `SEEDS=0` off): shipped seed full circles, the others small; a study's atlas value is
its mean over the seeds; letters from paired signed-rank tests over the held-out studies, Holm within a panel (`leakage.holm`, `compact_letters`); 5 studies
cannot reach 0.05. `compare.py` writes `r_strong` and `r_all` (was `r`). Specificity and the correlations are in the README and
`figures_atlas_vs_meta_analysis.tsv`, not drawn. RESULT: the atlas beats the meta-analysis only for growth-phase genes (0.85 against 0.82, 9 of 10 studies,
Holm p 0.006); temperature genes 0.73 against 0.69 (p 0.19); samples: the same-studies axis is higher on average everywhere (0.88 / 0.99 / 0.91 against 0.78 /
0.96 / 0.82) but not after correction; the whole-atlas axis places samples NO better than the same-studies axis (phase 0.95 against 0.99 in 10 of 10, oxygen
0.83 against 0.91 in 5 of 5). Do not claim the atlas beats a meta-analysis beyond growth-phase genes.
Later the same day (user decisions): temperature in this example is COOL (15 to 30 C) AGAINST 37 C, two classes like the other conditions (8 studies); pairs
above 37 C are out (until then every neighbouring pair of temperatures was one contrast per 10 C, which took the heat response for the cold response
continued); panels that cannot be tested (5 studies) carry no letters; the panel titles name the two states; the README tables have conditions as rows. With
it: temperature genes 0.62 / 0.67 / 0.71 (one study, meta-analysis, atlas; no differences, atlas against meta-analysis in 5 of 8 studies), samples 0.68 a /
0.78 ab / 0.87 b / 0.89 b (the two atlas scores ahead of a single study only); the numbers in the note above for temperature are of the earlier definition.
Covariate-term ablation (user question 2026-12-18: does the decoder's linear covariate term earn its place?; scratch copy `work/covariate_ablation/code` of
c19803d, option `hparams.cov_term` = "all" | "none" | names joined by "+", a mask on the covariates inside `models.covariate_term`; the covariates stay in the
model because the GC-cleaned inputs read gc_slope and gc_curv, which is why `--covariates` cannot switch the term off): `outputs/sweeps/models_covterm_noterm|
gc_only|targets_only` (targets = GC + strand purity + short-feature level), 8 seeds with folds, against `models_trial_baseline` (all 12). Known before: the term
adds at most 0.15 log2 units to a signature gene's change; on the earlier model the penalty alone left the short-feature level at R2 0.57 over all samples, 0.17
with the decoder covariates too; the corrected-counts product is built on the term.
RESULT of the covariate-term ablation (jobs 23174782, 23174784, 23174786; `work/covariate_ablation/evaluate.tsv`, `decoded.tsv`; 8 seeds; nothing changed in
the package): the term earns its place for what it keeps out of the embedding, not for the counts. Without it GC slope comes into the embedding (within
replicates -0.01 -> 0.13, all samples -0.01 -> 0.39), strand purity over all samples -0.02 -> 0.17, the short-feature level over all samples 0.43 -> 0.69, the DNA
estimate 0.21 -> 0.30. Hardly moved by it: count fit out of fold 6.549 -> 6.567, decoded responses (slopes within 0.03), calls (same block encoders), neighbours
(kNN phase 0.87 -> 0.89), axes (44 C median 0.92 -> 0.81, heat 0.91 -> 0.90). GC columns alone keep GC out but not the other two (strand purity 0.19, short-feature
level 0.75 over all samples). The three targets alone (GC, strand purity, short-feature level) do as well as all 12 on every leak measured, with the
short-feature level between studies LOWER (0.43 -> 0.30), at a small cost in the count fit (6.566), heat (0.91 -> 0.87) and csrA (0.94 -> 0.90, seed means). Every
covariate read out the same way (`work/covariate_ablation/leak_all.py`, `leak_all.tsv`; it reproduces the package's values for GC slope and strand purity):
the other nine DO matter between studies. With the three targets alone the fragment sizes (R2 over all samples -0.13 to 0.00 with all 12 -> 0.13 to 0.28), the
read lengths (-0.14 to -0.05 -> 0.22 to 0.25) and the layout (0.16 -> 0.22) come into the embedding, nearly as much as with no term at all (0.18-0.29, 0.21-0.24,
0.37); the substitution rate stays out everywhere (0.04 at most). Within replicates nothing but GC without the term is predicted in any run (all at or below
0.02). So the full term of 12 covariates stays: the three-target version is not to be preferred.
RESULT of the call-independence trial (`work/call_independence_trial/evaluate.tsv`, `probe.tsv` = linear and network probes of the residual with whole studies
held out, `decoded.tsv`; 8 seeds; against the two-stage `models_trial_baseline`; NOT adopted, the two-stage design with one column per call stays). Only the
linear penalty at 0.3 does what was asked, and only for a linear readout: phase from the residual AUROC 0.90 -> 0.38 linear but 0.91 -> 0.77 by a network
(medium 0.83 -> 0.49 / 0.90 -> 0.60, lab strain 0.63 -> 0.44 / 0.74 -> 0.58). Its costs: decoded responses smaller (slope low pH 0.76 -> 0.63, heat 0.63 -> 0.54, asr
+6.0 -> +4.7), phase fold changes on TEST r 0.80 -> 0.75, count fit 6.55 -> 6.66, temperature pairs in order 0.98 -> 0.90 with the held-out 15 C level no longer
below the cool level (median -0.36 -> -0.01), csrA 0.94 -> 0.84, DNA estimate between replicates -0.01 -> 0.12. At weight 3 the residual block collapses
(squared length 8 against 121; the calls are 99% of a sample's length) and everything decoded falls further (heat 0.43). The adversary (weight 5) does not
remove what a linear readout finds (phase 0.94, medium 0.95, lab strain 0.95: more than without it) and costs as much. The control (one-pass, 4 columns, the
phase-order term added) still orders phases worse than the two-stage fit (0.84 against 0.91 within studies out of fold). Reading: the growth state in the
residual is not separable from the responses the axes and the decoder use; taking it out takes them with it.
RESULT of the one-pass trial (`work/one_pass_trial/evaluate.py`, `one_pass.tsv`, 8 seeds; against the two-stage model trained without weights; not adopted):
it does not do what it was tried for. Phase is predicted from the residual block alone as well or better (AUROC 0.90 two-stage; 0.92-0.94 one-pass at 1, 4 or
8 columns per call, with or without the penalty on the blocks), medium the same (0.79-0.84 against 0.82). Costs: phase order within studies out of fold 0.91 ->
0.80-0.84 and along time courses 0.90 -> 0.83-0.86 (the one-pass fit has no phase-order term), phase call on TEST 0.93 -> 0.83-0.88 (out of fold 0.83 -> 0.85-0.88),
lab-strain call on TEST 0.995 -> 0.97 with wide blocks. Wide blocks without a penalty carry the technical values between replicates (strand purity 0.18-0.19,
short-feature level 0.13-0.23, DNA estimate 0.37-0.40 from the whole embedding); the penalty on the whole embedding removes that (all below 0). Count fit and
the axes are about level (heat 0.81-0.90, csrA 0.89-0.97). Its call blocks are not standardised and take 27-31% of a sample's squared length. Details: One-pass trial with wider call blocks (user, same day): jobs 23164852-56,
`outputs/sweeps/models_onepass_b1|b4|b8|b4_pen|b8_pen` (the `_pen` ones from the scratch copy `work/one_pass_trial/code`, replicate penalty on the whole embedding;
factors 1 / 1 / 1; `work/one_pass_trial/b<n>.json`).

Carbon-source examples and low pH (2026-12-17, run on the work node; `work/examples_rerun/carbon.sh`, `work/axis_without_calls/three_carbon_axes.tsv|png`).
Three axes, each glucose (628 samples, 69 studies) against one source, minimal medium, exponential: glycerol (137 / 8; pairs in order 0.92, 3 paired studies),
organic acid (59 / 10; 1.00, 7), other sugar (63 / 10; 0.87, 8). Drivers: glycerol = the glp operons; organic acid = sdh, glc, gar, prp, lsr; other sugar =
xyl, ara, mgl, lac, gal. The three scores are not three dimensions: among minimal exponential cultures one direction holds 75% of their variance (all three
rise off glucose; Crp is the top module of each), a second 16% (glycerol against the rest), the third 8%. The organic-acid and other-sugar axes are nearly one
(r 0.74), and organic-acid cultures score higher on the other-sugar axis (1.12) than the other sugars do (0.68); only glycerol is specific (86% of glycerol
samples highest on their own axis; organic acid 22%, other sugar 76%). READMEs of the three still to write. `low_pH_growth`: GSE219022 (a 30 min shift) is out
of the pairs (user decision); four studies, four folds, every pair in order in 8 / 8 seeds, steps 0.65 / 0.58 / 1.09 / 1.57; the shift study, only scored,
still steps +0.46 with all pairs in order; cosine with the five-study direction 0.92. Its README still describes five studies.

Rerun and growth state in the axes (2026-12-17, on the work node; `work/examples_rerun/rerun.sh`, `status.tsv`: all 23 steps ok on the new model; READMEs of
the four split axis examples have the new numbers, the other READMEs still the earlier bundle's with their status note). Axes and drivers keep the phase and
medium components (the whole embedding, no `--blocks`); the fits put 0.91-1.00 of their squared weight on the residual block. Among baseline samples the score
follows the calls little for oxygen / carbon / glycerol (|r| up to 0.09 with phase or medium) but the temperature score follows P(stationary) at r -0.35 among
the 37 C samples (earlier model -0.12). The residual block alone predicts the phase label at AUROC 0.93 (medium 0.83), and wider call blocks do not change that
(0.82-0.93 for 4 to 16 phase columns, one seed each): width cannot take growth state out of the residual. Projection test (`work/axis_without_calls/run.py`,
`summary.tsv`, 8 seeds): with 5 phase and 5 medium directions projected out of the residual block (phase no longer predictable from it) the axes hold (pairs in
order temperature 0.98 -> 0.98 with the held-out 15 C / 44 C medians unchanged, acid 1.00, heat 0.91 -> 0.90, glycerol 0.94 -> 0.91, oxygen 0.96 -> 0.92, carbon
0.88 -> 0.85), so they are not read from the phase or medium directions; but the temperature score still follows P(stationary) among the 37 C samples (-0.29 ->
-0.26), so that association is not carried by the directions that separate the labelled phases. Not adopted, nothing in the package.

Future items named by the user on 2026-12-17 (not started): (a) the number of columns of each call block chosen separately (phase, medium, lab strain),
once the replicate penalty on the blocks is settled (`hparams.block_penalty`, trial of that day: the penalty of the residual block in the fit of every block
encoder, weight x the targets' factors; sweeps `outputs/sweeps/models_g48_b<columns>_p<block penalty>[_f03]`); (b) training on data resampled so that the
technical variation changes (augmentation). For (b) recall what is closed: thinning augmentation was tried and not adopted (2026-12-05: kNN lower, 8x training
time), technical twins beyond the DNA variants and an invariance loss on twin pairs were declined (2026-12-05). New on 2026-12-17: library layout misleads every
representation, and a library thinned to 250,000 reads is its original's nearest neighbour in only 59-61% for the embeddings; a proposal has to say what is
different from the closed trials (e.g. another sample's GC offset or DNA layer applied to the counts; read-1-only recounts as layout twins need new inGEST runs).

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
