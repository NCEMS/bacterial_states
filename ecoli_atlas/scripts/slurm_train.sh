#!/bin/bash --login
#SBATCH --job-name=ecoli_atlas_train
#SBATCH --ntasks=1
#SBATCH --gpus=v100s:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=ecoli_atlas_train_%j.log
# Train the atlas model on the recounted atlas tables and evaluate it on the held-out studies. The defaults train the
# shipped model: the shipped split (atlas_data/atlas_v2_splits.csv), the antisense veto, the time courses of the phase-order
# term, seeds 1-8 ranked on out-of-fold scores (--cv).
#
#   sbatch ecoli_atlas/scripts/slurm_train.sh                       # the shipped model (8 seeds, --cv)
#   SEEDS=77 CV=0 sbatch ecoli_atlas/scripts/slurm_train.sh         # one model, seed 77, no folds
#   FIT=one-pass OUT=outputs/sweeps/models_one_pass sbatch ecoli_atlas/scripts/slurm_train.sh
#                                                         # another way of fitting, on the same split
#   MASK=0 OUT=outputs/sweeps/models_unmasked ... sbatch ...  # without the missing-gene calls (zeros of absent genes are fitted)
#   REPLICATE_PENALTY=0 CV=0 OUT=outputs/sweeps/models_pen_off sbatch ...   # without the replicate penalty; PENALTY_TARGETS=a,b: other QC columns
#   HPARAMS=work/hpo/study1/best/trial_12.json OUT=outputs/sweeps/models_hpo_12 sbatch ecoli_atlas/scripts/slurm_train.sh
#                                                         # a point of a `tune` front, with the settings of the current model
#
# Run from the repository root. Name an x86 GPU type in --gpus (v100s, v100, a100, l40s): the conda
# environment does not run on ARM GPU nodes. The pip build of torch in the `ecoli_atlas` environment
# brings its own CUDA libraries; no CUDA module is loaded.
set -euo pipefail

DATA=${ECOLI_ATLAS_DATA:-atlas_data}
FEATURES=${FEATURES:-resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv}
OUT=${OUT:-outputs/models}
REPO=${REPO:-$PWD}

# the training environment (environment-train.yaml, CUDA torch from requirements-cuda.txt); CONDA_ENV= picks another
set +u
if ! conda activate "${CONDA_ENV:-ecoli_atlas_train}" 2>/dev/null; then
  echo "conda env ${CONDA_ENV:-ecoli_atlas_train} not found; using ecoli_atlas" >&2
  conda activate ecoli_atlas
fi
set -u
export PYTHONPATH="$REPO/ecoli_atlas/src${PYTHONPATH:+:$PYTHONPATH}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
python -c "import torch; assert torch.cuda.is_available(), 'CUDA is not available to torch'; print('torch', torch.__version__, torch.cuda.get_device_name(0))"

args=(--counts "$DATA/atlas_v2_counts.tsv" --metadata "$DATA/metadata_v2.tsv" --qc "${QC:-$DATA/sample_qc.tsv}"   # QC=: another QC table
      --features "$FEATURES" --out "$OUT" --device cuda --threads "${SLURM_CPUS_PER_TASK:-8}")
[[ -f "$DATA/atlas_v2_antisense_counts.tsv" ]] && args+=(--antisense "$DATA/atlas_v2_antisense_counts.tsv")   # veto for the missing-gene calls
# the shipped split (training-data bundle; = splits.csv of the models bundle); a new split search does not give it back
SPLITS=${SPLITS:-$DATA/atlas_v2_splits.csv}
[[ -f "$SPLITS" ]] && args+=(--splits "$SPLITS")
SEEDS=${SEEDS:-1,2,3,4,5,6,7,8}
[[ "$SEEDS" == *,* ]] && args+=(--seeds "$SEEDS") || args+=(--seed "$SEEDS")
[[ "${CV:-1}" == 1 ]] && args+=(--cv)                                # seeds ranked on out-of-fold scores (CV=0: off)
[[ -n "${EPOCHS:-}" ]] && args+=(--epochs "$EPOCHS")
[[ -n "${PHASE_HEAD:-}" ]] && args+=(--phase-head "$PHASE_HEAD")     # binary (default) or ordinal
[[ "${DNA_DECODER:-0}" == 1 ]] && args+=(--dna-decoder)               # genomic-DNA term in the expected counts (off by default)
[[ "${DNA_INPUTS:-0}" == 1 ]] && args+=(--dna-inputs)                 # expected DNA reads taken off the encoder inputs (off by default)
[[ -n "${REPLICATE_PENALTY:-}" ]] && args+=(--replicate-penalty "$REPLICATE_PENALTY")   # weight of the replicate penalty (default 1; 0 = off)
[[ -n "${PENALTY_TARGETS:-}" ]] && args+=(--penalty-targets "$PENALTY_TARGETS")         # its QC columns, comma-separated
[[ -n "${INPUT_SHRINK:-}" ]] && args+=(--input-shrink "$INPUT_SHRINK")                 # shrinkage of the encoder input (default 0.03; 0 = off)
[[ "${GENE_GC_INPUTS:-0}" == 1 ]] && args+=(--gene-gc-inputs)                          # between-gene GC trend off the encoder inputs
[[ -n "${COVARIATES:-}" ]] && args+=(--covariates "$COVARIATES")                       # the decoder's covariates, for comparisons
[[ "${POOL:-1}" == 0 ]] && args+=(--no-pool)                          # POOL=0: missing-gene calls per sample only
[[ "${MASK:-1}" == 0 ]] && args+=(--no-mask-missing)                  # MASK=0: genes a strain lacks stay measured zeros
[[ -n "${FIT:-}" ]] && args+=(--fit "$FIT")                           # two-stage (default), one-pass or unstructured
[[ -n "${HPARAMS:-}" ]] && args+=(--hparams "$HPARAMS")               # network sizes, loss weights, epochs (best/trial_<n>.json of `tune`)
[[ "${TIME_SERIES:-1}" == 1 && -f "$DATA/time_courses.tsv" ]] && args+=(--time-series "$DATA/time_courses.tsv")   # time pairs of the phase-order term (TIME_SERIES=0: levels only)
[[ -n "${PHASE_ORDER_WEIGHT:-}" ]] && args+=(--phase-order-weight "$PHASE_ORDER_WEIGHT")   # default 1 (0 = off)
python -m ecoli_atlas.cli train "${args[@]}"
