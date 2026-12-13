"""Study leakage on TEST: the share of a sample's nearest neighbours that come from its own study, for the z-scored
expression the model is given, for its two count products and for the embedding it makes. The count products
(``technical.technical_counts``: the corrected counts, i.e. the observed counts with the technical covariates swapped
for those of a reference library, and the decoded counts, the decoder's expected counts at the sample's embedding with
the same swap) are put through the transform of the encoder input (size factor, shrunk log, z-score with the training
statistics), so that they differ from the input by the correction alone. The decoded counts and the head blocks
alone are in the numbers, not in the figure nor in the pairwise tests. None of these arms uses the study of a TEST sample, and none was fitted on TEST. With ``recombat``
(`figures --recombat`; ``figures.recombat``) a last bar is the expression after reComBat, which is given the studies,
TEST ones included: a reference, drawn hatched.

The figure has no error bars; `figure_metrics.json` has the intervals: percentile bootstrap intervals over the TEST studies (``study_boot``: ``N_BOOT`` resamples of whole
studies with replacement, each taking all of a drawn study's samples; the statistic is the mean over the samples
drawn), since the samples of a study are not independent. A difference between two arms is resampled the same way on
the samples both arms have a value for. The neighbours are not found again in a resample.

Letters over the bars (compact letter display): every pair of the bars drawn is tested on the paired difference of the
samples' values, with a two-sided p from ``N_BOOT_TEST`` resamples of whole studies (twice the smaller share of
resampled mean differences on either side of 0), Holm-corrected over the pairs; two bars that share a letter do not
differ at ``ALPHA``. `figure_metrics.json` has every pair (``pairwise``: difference, p, Holm p)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..config import HEADS
from ..metrics import same_study_rate
from .plotting import savefig

K = 25
N_BOOT = 2000
N_BOOT_TEST = 20000       # resamples of the pairwise tests (the smallest p is 1 / (N_BOOT_TEST + 1))
ALPHA = 0.05


def study_boot(values: np.ndarray, study: np.ndarray, n_boot: int = N_BOOT, seed: int = 0, alpha: float = 0.05) -> tuple:
    """Percentile bootstrap interval of the mean of ``values`` (one per sample) from resampling whole studies
    (``study``: the study of every value): (lo, hi)."""
    values = np.asarray(values, dtype=float)
    _, code = np.unique(np.asarray(study), return_inverse=True)
    tot, cnt = np.bincount(code, values), np.bincount(code).astype(float)
    rng = np.random.RandomState(seed)
    draw = rng.randint(0, len(tot), (n_boot, len(tot)))
    boots = tot[draw].sum(1) / cnt[draw].sum(1)
    return float(np.quantile(boots, alpha / 2)), float(np.quantile(boots, 1 - alpha / 2))
ORDER = ("input", "corrected", "decoded", "blocks", "embedding", "recombat")
PLOTTED = {"input": ("z-scored\nexpression", "0.6"), "corrected": ("corrected\ncounts", "#9ecae1"),
           "embedding": ("atlas\nembedding", "#2ca02c"),
           "recombat": ("reComBat\n(given the studies)", "#de2d26")}
GIVEN_STUDIES = ("recombat",)        # arms that use the study of the TEST samples


def study_boot_p(diff: np.ndarray, study: np.ndarray, n_boot: int = N_BOOT_TEST, seed: int = 0) -> float:
    """Two-sided bootstrap p of mean(``diff``) = 0 from resampling whole studies: twice the smaller share of the
    resampled means at or beyond 0 on either side (with the observed sample counted once)."""
    diff = np.asarray(diff, dtype=float)
    _, code = np.unique(np.asarray(study), return_inverse=True)
    tot, cnt = np.bincount(code, diff), np.bincount(code).astype(float)
    rng = np.random.RandomState(seed)
    draw = rng.randint(0, len(tot), (n_boot, len(tot)))
    boots = tot[draw].sum(1) / cnt[draw].sum(1)
    side = min((boots <= 0).sum(), (boots >= 0).sum())
    return float(min(1.0, 2 * (side + 1) / (n_boot + 1)))


def holm(p: dict) -> dict:
    """Holm-adjusted p-values of {key: p}"""
    keys = sorted(p, key=p.get)
    out, run = {}, 0.0
    for i, k in enumerate(keys):
        run = max(run, min(1.0, (len(keys) - i) * p[k]))
        out[k] = run
    return out


def compact_letters(names: list, different: set) -> dict:
    """{name: letters}: names that share a letter are not in ``different`` (a set of frozenset pairs); the insert-and-
    absorb algorithm (Piepho 2004). Letters follow the order of ``names``."""
    groups = [set(names)]
    for pair in sorted(different, key=lambda q: sorted(names.index(x) for x in q)):
        a, b = tuple(pair)
        new = []
        for g in groups:
            new.extend([g - {a}, g - {b}] if a in g and b in g else [g])
        groups = [g for i, g in enumerate(new)                        # drop sets inside another, and repeats
                  if g and not any((g < h) or (g == h and j < i) for j, h in enumerate(new) if j != i)]
    groups.sort(key=lambda g: sorted(names.index(x) for x in g))
    letters = "abcdefghijklmnopqrstuvwxyz"
    return {n: "".join(letters[i] for i, g in enumerate(groups) if n in g) for n in names}


def count_products(ctx, rows: np.ndarray) -> dict:
    """{"corrected", "decoded"}: the model's count products of the samples ``rows`` as encoder inputs (see the module
    text). Raises ValueError where the bundle cannot make them (no GC covariates or no GC table for its features)."""
    from ..preprocess import input_log, size_factors
    from ..technical import GC_COLUMNS, feature_gc_for, load_feature_gc, technical_counts
    data, sc = ctx.data, ctx.data.scaler
    if any(n not in sc.names or n not in sc.numeric for n in GC_COLUMNS):
        raise ValueError("the bundle has no GC bias covariates")
    Y = data.Y[rows].numpy().astype(np.float64)
    C = data.C[rows].numpy()
    miss = data.M[rows].numpy() if data.M is not None else np.zeros(Y.shape, dtype=bool)
    raw = lambda n: (C[:, sc.names.index(n)] * sc.sd[sc.numeric.index(n)] + sc.mu[sc.numeric.index(n)]).astype(np.float64)  # noqa: E731
    gc = None if hasattr(ctx.bundle.model, "gc_term") else feature_gc_for(data.fs, load_feature_gc())
    prod = technical_counts(ctx.bundle.model, data.fs, sc, Y, C, ctx.z[rows], data.log_s[rows].numpy(), miss, gc,
                            raw(GC_COLUMNS[0]), raw(GC_COLUMNS[1]), corrected=True, decoded=True)
    out = {}
    for name, counts in prod.items():
        m = miss | (counts <= 0) if name == "decoded" else miss          # a gene the decoder gives no count: as missing
        s = size_factors(counts, data.ref_log, m)
        out[name] = data.zscore.apply(input_log(counts, s, data.extra.get("input_mean"), ctx.cfg.input_shrink), m)
    return out


def leakage_stats(ctx, k: int = K, recombat: bool = False) -> dict:
    pool = ctx.data.te_rows
    if len(pool) < 3:
        raise ValueError("fewer than 3 TEST samples; the leakage figure needs a TEST set")
    kk = int(min(k, len(pool) - 1))
    gse = ctx.data.gse_codes[pool]
    cid, ann = ctx.data.identity["cond_id"][pool], ctx.data.identity["is_annot"][pool]
    sizes = pd.Series(gse).value_counts()
    chance = float(np.mean([(sizes[g] - 1) / max(len(pool) - 1, 1) for g in gse]))
    cands = {"input": ctx.data.X.numpy()[pool], "embedding": ctx.z[pool]}
    skipped, rc_info = None, None
    if recombat:
        from .recombat import recombat_expression
        E_rc, rc_info = recombat_expression(ctx)
        cands["recombat"] = E_rc[pool]
    try:
        cands.update(count_products(ctx, np.asarray(pool)))
    except (ValueError, KeyError, FileNotFoundError) as exc:
        skipped = str(exc)
    head_blocks = [ctx.blocks[h][pool] for h in HEADS if h in ctx.blocks]
    if head_blocks:
        cands["blocks"] = np.concatenate(head_blocks, axis=1)
    data, kept = {}, {}
    for n, E in cands.items():
        data[n], kept[n] = same_study_rate(E, gse, cid, ann, kk, return_kept=True)
    stats = {}
    for n in [n for n in ORDER if n in data]:
        lo, hi = study_boot(data[n], gse[kept[n]])
        stats[n] = {"mean": float(np.mean(data[n])), "ci": [lo, hi], "n": int(len(data[n])),
                    "n_studies": int(len(np.unique(gse[kept[n]])))}
    paired = {}
    for a, b in (("embedding", "blocks"), ("embedding", "input"), ("blocks", "input"), ("corrected", "input"),
                 ("decoded", "input"), ("embedding", "decoded"), ("recombat", "input"), ("embedding", "recombat")):
        if a in data and b in data:
            both = kept[a] & kept[b]                                 # the samples with a value in both arms
            full = lambda n: np.where(kept[n], np.cumsum(kept[n]) - 1, 0)       # noqa: E731  position of a sample's value
            d = data[a][full(a)[both]] - data[b][full(b)[both]]
            lo, hi = study_boot(d, gse[both])
            paired[f"{a}-{b}"] = {"diff": float(d.mean()), "ci": [lo, hi], "includes_zero": bool(lo <= 0 <= hi)}
    # every pair of the bars drawn: paired test over studies, Holm over the pairs, letters
    drawn = [n for n in PLOTTED if n in data]
    full = lambda n: np.where(kept[n], np.cumsum(kept[n]) - 1, 0)           # noqa: E731
    praw, pdiff = {}, {}
    for i, a in enumerate(drawn):
        for b in drawn[i + 1:]:
            both = kept[a] & kept[b]
            d = data[a][full(a)[both]] - data[b][full(b)[both]]
            praw[(a, b)], pdiff[(a, b)] = study_boot_p(d, gse[both]), float(d.mean())
    padj = holm(praw)
    letters = compact_letters(drawn, {frozenset(k) for k, v in padj.items() if v < ALPHA})
    for n in drawn:
        stats[n]["letters"] = letters[n]
    pairwise = {f"{a}-{b}": {"diff": pdiff[(a, b)], "p": praw[(a, b)], "p_holm": padj[(a, b)],
                             "different": bool(padj[(a, b)] < ALPHA)} for a, b in praw}
    out = {"n_test": int(len(pool)), "n_studies": int(len(sizes)), "k": kk, "chance": chance, "rates": stats, "paired": paired,
           "pairwise": pairwise,
           "intervals": f"percentile bootstrap over studies, {N_BOOT} resamples",
           "letters": f"bars sharing a letter do not differ: paired bootstrap over studies ({N_BOOT_TEST} resamples), "
                      f"Holm over the {len(praw)} pairs, alpha {ALPHA}"}
    if skipped:
        out["count_products_skipped"] = skipped
    if rc_info:
        out["recombat"] = rc_info | {"uses_test_studies": True}
    return out


def fig_study_leakage(ctx, out_dir, formats, recombat: bool = False) -> dict:
    import matplotlib.pyplot as plt
    st = leakage_stats(ctx, recombat=recombat)
    stats, chance = st["rates"], st["chance"]
    plot = [n for n in PLOTTED if n in stats]
    fig, ax = plt.subplots(figsize=(1.6 * len(plot) + 2.8, 5))
    x = np.arange(len(plot))
    means = [stats[n]["mean"] for n in plot]
    # no error bars: over studies the intervals of the single bars are wide and say little about which bars differ;
    # the letters do (the intervals are in the metrics)
    bars = ax.bar(x, means, color=[PLOTTED[n][1] for n in plot], alpha=0.85, width=0.6, edgecolor="k", linewidth=1.0)
    for b, n in zip(bars, plot):
        if n in GIVEN_STUDIES:
            b.set_hatch("//")
    for i, n in enumerate(plot):
        ax.text(i, means[i] + 0.004, f"{means[i]:.3f}", ha="center", va="bottom", fontsize=10)
        ax.text(i, means[i] + 0.018, stats[n].get("letters", ""), ha="center", va="bottom", fontsize=13, fontweight="bold")
    ax.axhline(chance, color="k", ls=":", lw=1.4)
    ax.text(1.01, chance, f"chance\n{chance:.3f}", va="center", ha="left", fontsize=9, transform=ax.get_yaxis_transform())
    ax.set_xticks(x)
    ax.set_xticklabels([PLOTTED[n][0] for n in plot], fontsize=11)
    ax.set_ylabel(f"same-study share of {st['k']} neighbours", fontsize=12)
    ax.set_title(f"TEST: {st['n_test']} samples of {st['n_studies']} studies\n(bars sharing a letter do not differ: paired "
                 f"bootstrap over studies, Holm, {ALPHA})", fontsize=10)
    ax.set_ylim(0, max(max(means), chance) + 0.05)
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    savefig(fig, out_dir, "fig_study_leakage", formats)
    return st
