"""`ecoli_atlas responses`: how the genes' expression changes along an axis or between the classes of a head.

Three things are told apart for a contrast such as acid against neutral:

    axis        where a sample lies (`ecoli_atlas axes`)
    drivers     which genes the model uses to place it there (`ecoli_atlas drivers`: attribution)
    responses   how the expression of every gene changes along it (this module: the data alone, no attribution)

A gene can respond without driving (its change is large, the model does not use it) and its response can count
against the score (it goes up in the high class, and the model reads that rise as the low class).

The response of a gene is made within studies, as `drivers --within-study` makes its fold changes: in every study
with samples at two or more positions (the rank of the class or category, or a measured value), the slope of the
gene's log2 expression on the position, and then the mean of the studies, each once. So what differs between the
studies of two classes does not enter, and a study with many samples counts as one. The uncertainty is that of the
studies: they are drawn again with replacement (``response_lo``, ``response_hi``). No model is run; the bundle
gives the feature set and the preprocessing of the counts (``TrainingData.expression``).

For modules the response has a direction to respect (``modules.signed_membership``, ``modules.score_signed_modules``):
a regulator's repressed targets and an iModulon's negative-weight genes count with the opposite sign.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .data import TrainingData


def within_study_responses(data: TrainingData, position: np.ndarray, label: str = "") -> tuple[np.ndarray, list, int]:
    """(studies x features matrix of the slope of log2 expression on the position within each study, the studies'
    names, the number of samples used). ``position``: one number per sample of ``data``, NaN for a sample that is
    not used. Studies with samples at two or more positions take part."""
    gse = data.gse_codes
    v = np.asarray(position, dtype=np.float64)
    used = np.isfinite(v)
    studies = [s for s in np.unique(gse[used]) if len(np.unique(v[used & (gse == s)])) >= 2]
    if not studies:
        raise ValueError(f"{label or 'responses'}: no study has samples at two or more positions; nothing to compare within a study")
    logx = data.expression
    F, n_used = [], 0
    for s in studies:
        r = np.where(used & (gse == s))[0]
        t = v[r] - v[r].mean()
        F.append((logx[r] - logx[r].mean(0)).T @ t / float(t @ t))
        n_used += len(r)
    names = [str(x) for x in pd.Series(data.splits["gse"].to_numpy()).groupby(gse).first().reindex(studies)]
    return np.stack(F), names, n_used


def response_table(per_study: np.ndarray, names: list, ids: list, n_boot: int = 1000, seed: int = 0, key: str = "feature") -> pd.DataFrame:
    """One row per column of ``per_study`` (studies x rows), largest absolute response first.

    ``response``: the mean of the studies' values; ``response_lo`` / ``response_hi``: its 2.5% and 97.5% points when
    the studies are drawn again with replacement, ``response_sd`` its spread and ``boot_same_sign`` the share of draws
    with its sign; ``direction``: up or down; ``studies_same_sign``: the number of studies whose value has the sign of
    the mean; ``top_study`` / ``top_study_share``: the study with the largest absolute value and its part of the sum of
    the absolute values (recorded, never a filter); then ``response_<study>`` for every study."""
    from .drivers import joint_draws
    F = np.asarray(per_study, dtype=np.float64)
    J, n = F.shape
    r = F.mean(0)
    draws = np.stack([wj @ F for _, wj in joint_draws(1, J, n_boot, seed)]) if n_boot > 0 else r[None, :]
    lo, hi = np.percentile(draws, [2.5, 97.5], axis=0)
    size = np.abs(F)
    total = size.sum(0)
    out = pd.DataFrame({key: list(ids), "response": r, "response_lo": lo, "response_hi": hi,
                        "response_sd": draws.std(0, ddof=1) if len(draws) > 1 else np.zeros(n),
                        "boot_same_sign": (np.sign(draws) == np.sign(r)[None, :]).mean(0),
                        "direction": np.where(r >= 0, "up", "down"), "n_studies": J,
                        "studies_same_sign": (np.sign(F) == np.sign(r)[None, :]).sum(0),
                        "top_study": np.asarray(names, dtype=object)[size.argmax(0)],
                        "top_study_share": np.divide(size.max(0), total, out=np.zeros(n), where=total > 0)})
    for i, g in enumerate(names):
        out[f"response_{g}"] = F[i]
    out = out.iloc[np.argsort(-np.abs(r), kind="stable")].reset_index(drop=True)
    out.insert(1, "rank", np.arange(1, n + 1))
    return out


def unit_responses(per_study: np.ndarray, unit: np.ndarray, ids: list, symbols, products=None) -> tuple[np.ndarray, pd.DataFrame]:
    """(studies x units matrix of the mean response of the members, one row per unit in the order of
    ``np.unique(unit)``: ``unit_id`` (the feature id of its first gene), ``unit`` (its name), ``n_genes``, ``genes``,
    ``products``)."""
    from .drivers import unit_matrix, unit_name
    G = unit_matrix(unit)
    Fu = np.asarray(per_study, dtype=np.float64) @ G / G.sum(0)
    sym = [s if s else i for s, i in zip(symbols, ids)]
    rows = []
    for u in np.unique(unit):
        m = np.where(unit == u)[0]
        rows.append({"unit_id": ids[int(m[0])], "unit": unit_name([sym[i] for i in m]), "n_genes": len(m),
                     "genes": ",".join(sym[i] for i in m),
                     "products": "; ".join(dict.fromkeys(str(products[i]) for i in m if products is not None and products[i]))})
    return Fu, pd.DataFrame(rows)


def with_attribution(responses: pd.DataFrame, drivers: pd.DataFrame, key: str) -> pd.DataFrame:
    """``responses`` with the ``attribution`` of the same rows of a `drivers` table (and its ``joint_lo`` /
    ``joint_hi`` when it has them), and ``reading``: how the model reads the response. ``towards`` when the
    attribution is positive (the change moves the score towards the high class), ``against`` when it is negative."""
    cols = [c for c in ("attribution", "joint_lo", "joint_hi") if c in drivers.columns]
    d = drivers.drop_duplicates(key).set_index(key)[cols].rename(columns={"joint_lo": "attribution_lo", "joint_hi": "attribution_hi"})
    out = responses.join(d, on=key)
    out["reading"] = np.where(out["attribution"].isna(), "", np.where(out["attribution"] > 0, "towards", "against"))
    return out
