"""The reComBat arm of the study-leakage figure (`figures --recombat`): a batch correction that is given the studies.

reComBat (Adamer et al. 2022; bioconda `recombat`, in the training environment only) fits, for every gene, a ridge
regression of the expression on the batch and a design of wanted variation, and takes the batch's location and scale
off (empirical Bayes). Here the batch is the study, the design is the three calls' labels (a sample without a label
has a level of its own), and the fit is over every sample of the atlas, the TEST studies among them: the method needs
the samples of a study to correct that study. So this arm, unlike the others, is told which study a TEST sample
belongs to, which is what the figure then scores, and it cannot be made for one new sample. It is a reference for what
taking every study's mean off gives, not a method on equal terms.

Input: the log2 expression the analyses use (GC bias off). Samples of a study with fewer than ``MIN_BATCH`` samples
cannot be corrected and stay as they are. The corrected values are z-scored with the reference training samples, as
the encoder input is, so that the arm is compared in the same space as the count arms.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..config import HEADS

MIN_BATCH = 2


def recombat_expression(ctx, log=None) -> tuple[np.ndarray, dict]:
    """(samples x features: the reComBat-corrected expression of every sample, z-scored; counts for the metrics).
    Raises ImportError where reComBat is not installed."""
    try:
        from reComBat import reComBat
    except ImportError as exc:
        raise ImportError("reComBat is not installed: it is part of the training environment (environment-train.yaml; "
                          "bioconda `recombat`)") from exc
    log = log or ctx.log
    L = np.asarray(ctx.logx, dtype=np.float64)
    gse = pd.Series(ctx.gse.astype(str))
    sizes = gse.map(gse.value_counts())
    fit = (sizes >= MIN_BATCH).to_numpy()
    var = L[fit].var(axis=0) > 1e-8
    cols = [f"g{j}" for j in np.where(var)[0]]
    design = pd.DataFrame({h: ctx.data.y[h][fit].astype(int).astype(str) for h in HEADS})      # "-1": no label
    rc = reComBat(parametric=True, model="ridge", verbose=False)
    corr = rc.fit_transform(pd.DataFrame(L[fit][:, var], columns=cols), gse[fit].reset_index(drop=True), X=design)
    out = L.copy()
    block = out[fit]
    block[:, var] = corr.to_numpy(dtype=np.float64)
    out[fit] = block
    ref = np.asarray(ctx.data.tr_rows)
    mu, sd = out[ref].mean(axis=0), out[ref].std(axis=0)
    out = (out - mu) / np.maximum(sd, float(ctx.cfg.sd_floor))
    info = {"samples_fitted": int(fit.sum()), "studies": int(gse[fit].nunique()), "samples_left_as_they_are": int((~fit).sum()),
            "genes": int(var.sum()), "design": list(HEADS), "min_batch": MIN_BATCH}
    log(f"  reComBat: {info['samples_fitted']} samples of {info['studies']} studies, {info['genes']} genes; "
        f"{info['samples_left_as_they_are']} samples of single-sample studies left as they are")
    return np.nan_to_num(out), info
