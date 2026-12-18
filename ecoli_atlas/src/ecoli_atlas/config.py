"""Training configuration and hyper-parameters, with round-trips to/from ``manifest.json``."""
from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields

# The supervised calls: head name -> (negative class, positive class). The probability a head
# reports is that of the positive class. Each call has its own block of the embedding.
HEADS = {"phase": ("exponential", "stationary"), "medium": ("rich", "minimal"), "lab_strain": ("non_lab", "lab")}


# The phase head (TrainConfig.phase_head):
#   binary   exponential against stationary, as the other calls
#   ordinal  one score with a threshold between neighbouring levels of PHASE_LEVELS; the call
#            (probability of `stationary`) is the probability of lying above the last threshold
PHASE_HEADS = ("binary", "ordinal")
PHASE_LEVELS = ("exponential", "transition", "stationary")


def fit_classes(head: str, phase_head: str = "binary") -> tuple:
    """The classes a head is fitted on, in the order of their codes."""
    return PHASE_LEVELS if head == "phase" and phase_head == "ordinal" else HEADS[head]


# How the model is fitted (TrainConfig.fit):
#   two_stage     block encoders on their labelled samples, then the residual encoder and the decoder with the blocks frozen
#   one_pass      the same blocks and residual, all fitted together in one loss
#   unstructured  one embedding without blocks, heads on the whole of it, all fitted together
FITS = ("two_stage", "one_pass", "unstructured", "classifier_autoencoder")
# classifier_autoencoder: a comparison model of another design (models.ClassifierAutoencoder, train.fit_classifier_autoencoder):
# one classifier per call whose last hidden layer is the call's block, then an autoencoder of the encoder input (z-scored
# counts per million) with a squared error. Its sizes, learning rates and loss weights are fixed here; a bundle records them
# as `architecture`. No covariates, count likelihood, replicate penalty, missing-gene calls or GC cleaning go with it, and
# `evaluate` gives it no count measures
CLASSIFIER_AUTOENCODER = {
    "blocks": {"phase": {"dim": 6, "width": 128, "depth": 3, "dropout": 0.2, "lr": 0.0015576497067936565},
               "medium": {"dim": 12, "width": 256, "depth": 3, "dropout": 0.2, "lr": 0.0009468284940778559},
               "lab_strain": {"dim": 4, "width": 256, "depth": 2, "dropout": 0.2, "lr": 0.0028853307617796725}},
    "residual": {"dim": 24, "width": 128, "depth": 2, "dropout": 0.1, "lr": 0.0005457342672348946,
                 "push_w": 0.1530192567234976, "ctrl_w": 1.2575272303194935},
    "epochs": 60, "weight_decay": 1e-5, "push_margin": 0.5,
}
INPUT_SCALES = ("log", "cpm")

# The covariates the model takes (TrainConfig.covariates; data.covariate_frame computes these and
# more). Technical values of the library and the sequencing run only (user decision 2026-11-21).
# Left out as biology, since they shift by 0.8-1.5 within-study SD between exponential and stationary
# samples (`work/qc_blocks/`): the rRNA / tRNA / mRNA composition, duplication rate, gene-body slope,
# GC content, share of reads on short features. Left out as redundant or handled elsewhere: depth on
# mRNA (the size factor), the DNA estimate (samples above 10% are gated out), DNA leakage (strand
# purity), intergenic share, trimming shares, cycles and mate-2 length (read-1 lengths), other genus.
# The GC bias is the within-gene fit of the QC record (inGEST gc_bias.py; `work/gc_bias/`): it shifts
# by 0.17 SD with phase, against 0.79 for the read GC share, which it replaces. The instrument flags
# were dropped: shuffling them changed TEST NLL by -0.005..+0.002 over seeds 1-4
# (train +0.003), i.e. they fitted the training studies only (`work/qc_blocks/NOTES.md`).
COVARIATES = ("paired", "fragment_q25", "fragment_q50", "fragment_q75",           # layout, fragment sizes (paired-end)
              "length_q05_r1", "length_q50_r1", "length_q95_r1",                  # read lengths after trimming
              "strand_purity", "log_substitution_rate",
              "gc_slope", "gc_curv",                                              # GC bias of the coverage inside genes
              "short_feature_level")                                              # short features against long genes, from the counts
# (2026-12-06, user decision: the two values of the replicate penalty, strand purity and the short-feature level, are
# also covariates of the decoder; the short-feature level is the new one. Bundles made before have the 11 covariates
# of their manifest.)


# Values the replicate penalty acts on (TrainConfig.penalty_targets): QC columns, values made from them (strand_purity),
# or SHORT_FEATURE_LEVEL, which is computed from the counts (preprocess.short_feature_level). The defaults (user decision
# 2026-12-06): strand purity (the share of reads on the expected strand: what is off it is genomic DNA, an even layer, and
# reads that lost their strand, in proportion to expression) and the level of short features against long genes (what
# differs between replicates in the retention of short RNAs and in the length dependence of the counts)
# The between-gene GC trend of a sample (optional; preprocess.gene_gc_trend): slope and curvature of its counts on the
# GC of the genes' 300 bp windows, against the genes' typical counts, with gene length held fixed; what the within-gene
# GC fit of the coverage leaves. Fitted on one fixed set of CDS genes, those with at least GENE_GC_MIN_EXPECTED reads
# expected in a library of GENE_GC_DEPTH mRNA reads: a set of "genes with enough reads in this sample" moves with
# depth and biases the curvature (thinned to 250,000 mRNA reads: +1.6 SD; the fixed set: +0.02; work/gene_gc).
# Usable as penalty targets (--penalty-targets), decoder covariates (--covariates) and taken off the encoder inputs
# (TrainConfig.gene_gc_inputs); none of these is a default
GENE_GC_NAMES = ("gc_gene_slope", "gc_gene_curv")
GENE_GC_MIN_EXPECTED, GENE_GC_DEPTH = 20.0, 200_000
SHORT_FEATURE_LEVEL = "short_feature_level"
PENALTY_TARGETS = ("strand_purity", SHORT_FEATURE_LEVEL)
# A target's own factor on the penalty weight (a target not named has 1). The short-feature level moves with growth phase
# within studies: at the full weight the decoded within-study contrasts fall (treatment contrasts r 0.792 -> 0.777), at
# 0.3 they are kept (0.787) and the value is still out of z between replicates (user decision 2026-12-06)
# Both factors at a tenth since 2026-12-17 (strand purity 1 -> 0.1, short-feature level 0.3 -> 0.03): the two values stay out of
# the embedding between replicates all the same (R2 0.04 / 0.04), and the condition-specific responses (glycerol, carbon
# source) are kept, which the full weights cost
PENALTY_WEIGHTS = {"strand_purity": 0.1, SHORT_FEATURE_LEVEL: 0.03}
# The weight of every call in distances between samples (HParams.block_scale): factors on the calls' standardised blocks.
# One column per call among 48 residual columns weighs too little for neighbours to agree on the call; with these factors
# they agree as they did with 24 residual columns (2026-12-17). 3 for every call since 2026-12-18 (user decision; before:
# medium 1.5, lab strain 2.5): the smallest factors with which the 15 nearest neighbours of other studies share each call
# in 0.95 or more (phase / medium / lab strain 0.95 / 0.98 / 0.99; with medium at 1.5: 0.88), the calls being a fifth of a
# sample's squared length; larger factors add 0.01 to 0.02. The factors apply to the written embedding only
BLOCK_SCALE = {"phase": 3.0, "medium": 3.0, "lab_strain": 3.0}
# What a bundle made before a hyper-parameter existed was trained with
LEGACY_HPARAMS = {"dispersion": "gene", "block_scale": {}, "block_scale_trained": True}
SHORT_MAX_LENGTH, LONG_MIN_LENGTH, SHORT_MIN_MEAN_COUNT = 200, 600, 20.0    # the two feature sets of the short-feature level
GC_SCALES = ("learned", "fixed")     # the scale of the decoder's GC term (TrainConfig.gc_scale)


@dataclass
class HParams:
    # the embedding is [one block per call | residual block]. One dimension per call (user decision 2026-11-21):
    # blocks of 6 / 12 / 4 held nothing more than the call's score (`work/phase_dims/NOTES.md`)
    block_dims: dict = field(default_factory=lambda: {"phase": 1, "medium": 1, "lab_strain": 1})
    res_dim: int = 48
    # block encoders (one small classifier per call, fitted on its labelled samples only)
    block_width: int = 256
    block_depth: int = 2
    block_dropout: float = 0.2
    block_lr: float = 1e-3
    # residual encoder and count decoder (fitted on all training samples, blocks frozen)
    enc_width: int = 512
    enc_depth: int = 2
    dec_width: int = 512
    dec_depth: int = 1
    dropout: float = 0.1
    cov_rank: int = 8            # rank of the decoder's covariate term
    # dispersion of the count likelihood: "shared" = one for all features (default since 2026-12-17), so that a feature with
    # rare, large changes cannot be given a noise level of its own and left unexplained; "gene" = one per feature
    dispersion: str = "shared"
    lr: float = 1e-3
    weight_decay: float = 1e-5
    kl_w: float = 1e-3           # weight of the KL term (per dimension of the residual block, or of the unstructured embedding)
    head_w: float = 1.0          # weight of each head's cross-entropy (one_pass and unstructured fits)
    push_w: float = 0.5          # within-study push
    ctrl_w: float = 1.0          # cross-study control pull
    push_margin: float = 0.5
    # the weight of a call in distances between samples: a factor on its standardised block in the embedding, {call: factor}
    # (default: BLOCK_SCALE; a call not named there or here: 1). The embedding of a bundle is written with it, so every distance on `embedding.tsv` (neighbours,
    # `compare`, `neighbors`, the viewer, the alignment terms of the fit) weighs the call accordingly without more columns;
    # the calls themselves and analyses that rescale every column (`axes`) do not change
    block_scale: dict = field(default_factory=lambda: dict(BLOCK_SCALE))
    # False (default since 2026-12-18): the factors are applied to the embedding that is written and nothing else; the fit
    # is the same whatever they are (the alignment terms and the decoder take the call blocks at factor 1). True: the
    # factors were part of the fit, as in bundles made before: with heavier call columns, which are frozen, the
    # within-study push made the residual block longer (mean squared length 123 at factor 1, 230 at 3 / 1.5 / 2.5, 341 at
    # 4 / 3 / 4), which took part of the weight back and made the neighbours worse at any weight applied afterwards
    block_scale_trained: bool = False

    @classmethod
    def from_manifest(cls, d: dict) -> "HParams":
        """The hyper-parameters a bundle records; one it does not record has the value of the time (``LEGACY_HPARAMS``)."""
        return cls(**({k: (dict(v) if isinstance(v, dict) else v) for k, v in LEGACY_HPARAMS.items()} | dict(d)))

    @property
    def z_dim(self) -> int:
        return sum(self.block_dims[h] for h in HEADS) + self.res_dim

    def block_scale_vector(self) -> list:
        """The factor of every column of the call blocks, in the order of the embedding."""
        unknown = sorted(set(self.block_scale) - set(HEADS))
        if unknown:
            raise ValueError(f"block_scale: unknown call {unknown[0]!r} (calls: {', '.join(HEADS)})")
        if any(not float(v) > 0 for v in self.block_scale.values()):
            raise ValueError("block_scale: the factors have to be above 0")
        return [float(self.block_scale.get(h, 1.0)) for h in HEADS for _ in range(self.block_dims[h])]

    def with_block_scale(self, text: str) -> "HParams":
        """A copy with the factors of some call blocks changed: ``text`` is ``name=factor[,name=factor...]``."""
        from dataclasses import replace
        scale = dict(self.block_scale)
        for part in filter(None, (p.strip() for p in text.split(","))):
            name, _, value = part.partition("=")
            try:
                scale[name.strip()] = float(value)
            except ValueError:
                raise ValueError(f"--block-scale: {part!r} is not name=factor") from None
        out = replace(self, block_scale=scale)
        try:
            out.block_scale_vector()
        except ValueError as err:
            raise ValueError(str(err).replace("block_scale:", "--block-scale:")) from None
        return out

    def with_block_dims(self, text: str) -> "HParams":
        """A copy with some block sizes changed: ``text`` is ``name=size[,name=size...]`` over the
        call blocks (``phase``, ``medium``, ``lab_strain``) and ``residual``; blocks not named keep their size."""
        from dataclasses import replace
        dims, res = dict(self.block_dims), self.res_dim
        for part in filter(None, (p.strip() for p in text.split(","))):
            name, _, size = part.partition("=")
            name = name.strip()
            if name not in (*HEADS, "residual"):
                raise ValueError(f"--block-dims: unknown block {name!r} (blocks: {', '.join(HEADS)}, residual)")
            try:
                n = int(size)
            except ValueError:
                raise ValueError(f"--block-dims: {part!r} is not name=size") from None
            if n < 1:
                raise ValueError(f"--block-dims: block {name} needs at least 1 dimension")
            if name == "residual":
                res = n
            else:
                dims[name] = n
        return replace(self, block_dims=dims, res_dim=res)


@dataclass
class TrainConfig:
    seed: int = 77
    fit: str = "two_stage"       # one of FITS
    phase_head: str = "binary"   # one of PHASE_HEADS
    # study-level splits
    test_frac: float = 0.10
    n_folds: int = 3
    n_candidates: int = 500
    fold_study_weight: float = 1.0
    withheld_studies: tuple = ("GSE224463",)                                  # projected only, in no split
    # forced into TEST, so that the examples and case studies stay out of sample: GSE128997 (UTI), GSE189154 (oxygen),
    # GSE271069 (glucose against casamino acids, examples/GSE271069_*) and GSE67402 (examples/GSE67402_*)
    test_studies: tuple = ("GSE128997", "GSE189154", "GSE271069", "GSE67402")
    # a study's samples above this number are drawn at random each epoch, so that one very large
    # study does not weigh more than a large ordinary one; None = size of the second-largest study
    study_cap: int | None = None
    # the same for the labels of a call: within one class, a study counts at most as this many samples;
    # None = for every class the size of the second-largest study in that class
    label_cap: int | None = None
    # preprocessing
    min_gene_presence: float = 0.5   # a gene enters the size-factor reference if nonzero in this share of training samples
    sd_floor: float = 0.1            # per-gene sd of the log expression is floored here
    # genes a strain does not have (preprocess.missing_genes): left out of the size factor, the gene
    # statistics and the count likelihood; the encoders see the gene's mean instead
    mask_missing: bool = True
    mask_min_expected: float = 10.0  # reads a run of depleted genes must have expected at the low end of expression
    mask_low_fraction: float = 0.02  # a gene is depleted at or below this share of its low-end expectation
    mask_quantile: float = 0.25      # the low end: this quantile of a gene's normalised count over the reference samples that have it
    mask_veto_reads: float = 2.0     # with antisense counts: a gene with more antisense reads than this ...
    mask_veto_fraction: float = 0.25 # ... and than this share of the sample's antisense background is present
    mask_pool: bool = True           # also call the genes missing from a study's samples of one strain on their summed counts
    mask_pool_min_calls: int = 20    # samples of a study with fewer calls than this form one group ...
    mask_pool_jaccard: float = 0.5   # ... the others are joined when their call sets overlap this much
    mask_transplant: float = 0.5     # share of the samples of a batch that also get the missing genes of another training sample
    # genomic DNA in the library (data.dna_density, from the QC table): reads on every gene in proportion to its length.
    # Samples above `max_dna_fraction` are kept out of the model when it is built (qc_table.py mark-model) and flagged by `embed`.
    # The two corrections are off: on the atlas they gave no gain and the input correction harms shallow libraries.
    max_dna_fraction: float = 0.10
    # the depth gate of the atlas (qc_table.py mark-model --min-cds-reads): no sample with fewer reads on CDS features was
    # trained on, and `embed` flags samples below it (`low_depth`). The model has not learned "shallow = stationary" in
    # general: deep atlas samples thinned to 200 k CDS reads kept their call (1 of 40 exponential flipped) and depth barely
    # tracks the phase score within replicate groups (r 0.10); but exponential libraries of GSE67402 thinned to 200 k,
    # and its total-RNA libraries (~100 k), were called stationary (`work/qc_module/depth_checks.txt`).
    min_cds_reads: int = 200_000
    covariates: tuple = COVARIATES   # columns of data.covariate_frame given to the residual encoder and the decoder
    # phase-order term of the phase block (stage 1; 0 = off): a pairwise ranking loss on the phase score over pairs of
    # samples whose order along the growth curve is known, inside one study (labels.ORDER_LEVEL) or one culture series
    # (`train --time-series`, atlas_data/time_courses.tsv). Every (source, study) counts the same. Weight 1 is the
    # shipped model's (user decision 2026-12-03: the default trains what is shipped)
    phase_order_weight: float = 1.0
    phase_order_batch: int = 256     # pairs drawn per step of the phase block
    # encoder input: log2((count + c m_g) / (s + c) + 1), m_g the gene's typical normalised count (preprocess.input_log;
    # stored in the bundle). c = 0: log2(count / s + 1), where a shallow library's genes with few reads fall to 0 and
    # the calls change with depth (thinning deep libraries to 250,000 mRNA reads changed 7% of the phase and 11% of the
    # medium calls; with c = 0.03, about 131,000 mRNA reads added to every library in the genes' typical proportions,
    # 2.5% and 4%; work/depth_trial, user decision 2026-12-05). Bundles made before have c = 0
    input_shrink: float = 0.03
    # what the encoders are given: "log" = the z-scored log2 expression (size factors, the options above); "cpm" = the
    # z-scored counts per million of the model's features on the linear scale, statistics over the whole training pool
    # (the input of a classifier_autoencoder bundle; no GC cleaning, shrinkage or missing-gene calls go with it)
    input_scale: str = "log"
    gene_gc_inputs: bool = False     # the between-gene GC trend (GENE_GC_NAMES) is taken off the encoder inputs
    dna_decoder: bool = False        # the count mean is size factor x RNA rate + expected DNA reads
    dna_inputs: bool = False         # the encoder inputs and size factors are made from the counts minus the expected DNA reads
    # mechanistic GC bias in the decoder (models.GCTerm): the library's GC fit at every feature's GC content, one learned scale;
    # gc_slope and gc_curv then leave the linear covariate term. feature_gc: table of the features' GC content (default: the
    # package table for the inGEST counting annotation, technical.load_feature_gc)
    gc_offset: bool = False
    # learned: the scale is fitted (it settled at 0.62 on the atlas, the rest of the GC effect going into z: `work/batch_correction/`);
    # fixed: held at 1, the gene-level value of the measured fit, so the decoder cannot split GC between the term and z
    gc_scale: str = "learned"
    feature_gc: str | None = None
    # what the encoders see (default since 2026-11-22, user decision; `work/qc_module/NOTES.md`): clean_inputs takes each
    # sample's measured GC offset (technical.gc_offset) off the counts the encoders see; encoder_covariates False keeps
    # the covariates out of the residual encoder, which then sees expression only. Together they took GC out of z (R2
    # 0.24 -> 0.03 within replicates, 0.33 -> 0.02 over all samples) with TEST NLL 6.206 against 6.217. The decoder keeps
    # its linear covariate term on all covariates. qc_module (not the default) adds the decoder's GC term at fixed scale
    # and the genomic-DNA term (``apply_qc_module``); it kept GC in z across samples (0.33)
    clean_inputs: bool = True
    encoder_covariates: bool = False
    # with the GC term or the cleaned inputs: size factors (and the size-factor reference) from the GC-cleaned counts, so
    # that the GC part cannot shift a library's size factor (a mean-centred offset against a median-of-ratios size factor
    # leaves a per-sample constant, SD 0.04, correlated 0.62 with gc_slope, that only z could fit). False in bundles
    # made before 2026-11-22
    gc_size_factors: bool = True
    # replicate penalty on the residual block (0 = off): each step also encodes the samples of replicate_penalty_groups
    # biological replicate groups (metadata_v2 `replicate_group`) of the training rows and adds, for every QC value of
    # penalty_targets (columns `full_<name>` or `<name>` of the QC table), replicate_penalty_w x the in-sample R2 of the
    # regression of that value on the residual block, both centred within the groups. Replicates share their biology, so
    # what the residual holds of a technical value between them is technical. Targets (user decision 2026-12-04,
    # `work/dna_revisit/NOTES.md`): `background_share` (antisense depth inside a typical gene as a share of everything
    # aligned: genomic DNA and other strand-blind reads) and `gene_body_slope` (5' to 3' coverage slope: degradation).
    # A target the QC table has no values for is left out, and so is the term without replicate groups (manifest
    # `replicate_penalty`). Bundles made before 2026-12-04 penalised the DNA estimate alone (`dna_fraction_est`)
    replicate_penalty_w: float = 1.0
    replicate_penalty_groups: int = 256
    penalty_targets: tuple = PENALTY_TARGETS
    penalty_weights: dict = field(default_factory=lambda: dict(PENALTY_WEIGHTS))   # {target: factor on replicate_penalty_w}
    qc_module: bool = False
    # training
    block_epochs: int = 40       # of each block encoder
    block_batch: int = 256
    epochs: int = 150            # of the residual encoder and the decoder
    batch: int = 512
    knn_k: int = 15
    hparams: HParams = field(default_factory=HParams)

    def __post_init__(self):
        if self.fit not in FITS:
            raise ValueError(f"fit must be one of {FITS}, not {self.fit!r}")
        if self.input_scale not in INPUT_SCALES:
            raise ValueError(f"input_scale must be one of {INPUT_SCALES}, not {self.input_scale!r}")
        if self.phase_head not in PHASE_HEADS:
            raise ValueError(f"phase_head must be one of {PHASE_HEADS}, not {self.phase_head!r}")
        if self.gc_scale not in GC_SCALES:
            raise ValueError(f"gc_scale must be one of {GC_SCALES}, not {self.gc_scale!r}")
        self.apply_qc_module()
        self.apply_fit()

    def apply_fit(self) -> None:
        """What goes with the fit ``classifier_autoencoder``: its encoder input and none of the other model's options; its
        block sizes and number of epochs where these are still at the other model's defaults."""
        if self.fit != "classifier_autoencoder":
            return
        if self.phase_head != "binary":
            raise ValueError("the fit classifier_autoencoder has binary calls only")
        self.input_scale, self.input_shrink = "cpm", 0.0
        self.mask_missing = self.mask_pool = self.clean_inputs = self.encoder_covariates = self.gene_gc_inputs = False
        self.dna_inputs = self.dna_decoder = self.gc_offset = self.qc_module = False
        self.replicate_penalty_w, self.phase_order_weight = 0.0, 0.0
        self.hparams.block_scale = {}                    # its blocks are not weighted
        if all(d == 1 for d in self.hparams.block_dims.values()):
            self.hparams.block_dims = {h: CLASSIFIER_AUTOENCODER["blocks"][h]["dim"] for h in HEADS}
            self.hparams.res_dim = CLASSIFIER_AUTOENCODER["residual"]["dim"]
        if self.epochs == 150:
            self.epochs = CLASSIFIER_AUTOENCODER["epochs"]

    def apply_qc_module(self) -> None:
        """With ``qc_module``: the decoder's GC term at fixed scale, its genomic-DNA term, GC-cleaned encoder
        inputs and an encoder without covariates."""
        if self.qc_module:
            self.gc_offset, self.gc_scale, self.dna_decoder = True, "fixed", True
            self.clean_inputs, self.encoder_covariates = True, False

    def to_dict(self) -> dict:
        d = asdict(self)
        d["withheld_studies"], d["test_studies"] = sorted(self.withheld_studies), sorted(self.test_studies)
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "TrainConfig":
        known = {f.name for f in fields(cls)}
        kw = {k: v for k, v in d.items() if k in known and k != "hparams"}
        if "replicate_penalty_w" not in d and "dna_penalty_w" in d:          # a bundle made before 2026-12-04: the DNA estimate alone
            kw["replicate_penalty_w"] = d["dna_penalty_w"]
            kw["replicate_penalty_groups"] = d.get("dna_penalty_groups", 256)
            kw["penalty_targets"] = ("dna_fraction_est", *d.get("penalty_also", ()))
        kw.setdefault("penalty_weights", {})                                 # a bundle made before the factors: every target at 1
        for k in ("withheld_studies", "test_studies", "covariates", "penalty_targets"):
            if k in kw:
                kw[k] = tuple(kw[k])
        hp_known = {f.name for f in fields(HParams)}
        return cls(hparams=HParams.from_manifest({k: v for k, v in (d.get("hparams") or {}).items() if k in hp_known}), **kw)
