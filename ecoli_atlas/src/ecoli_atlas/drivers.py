"""`ecoli_atlas drivers`: which genes move a head's call.

For a head (default: phase) and a pair of its classes, low -> high, every gene gets an attribution
by integrated gradients: the head's score (the log-odds of its call; for the ordinal phase head the
phase score minus its upper threshold) is followed along the straight line from a baseline, the
mean expression profile of the low class, to each sample of the high class, and the change of the
score is shared out among the genes. The attributions of one sample add up to its score minus the
score of the baseline. They are averaged over the high-class samples with every study counting
once.

The sign of an attribution says what the gene's change does to the score, not which way the gene
changes: a ribosomal protein gene that falls in stationary phase and thereby raises the phase score
has a positive attribution. The direction of the gene is in ``direction`` (`up` / `down` in the
high class, from the log2 fold change in the data). A negative attribution is a gene whose change
pulls the score back towards the low class.

Next to the attribution, which describes the model, the table gives what the data show: the
log2 fold change of the gene between the two classes and the rank correlation of its expression
with the score.

Two things make a list of single genes from a single model unreliable, and both are dealt with here.

Seeds. Models that differ only in their seed are equally good and weigh the genes differently.
With several bundles (the ``seed_<n>`` directories of a sweep) every gene gets the mean over the
seeds, and the number of seeds in which it has the same sign and in which it is among the top genes.

Co-transcribed genes. Genes that always change together carry the same information, and a model
may put its weight on any of them. Neighbouring genes on the same strand whose expression is
correlated within studies are therefore joined into expression units (``expression_units``), a
stand-in for operons made from the atlas itself, and the attributions of a unit are added up. The
unit table is the one to read: a unit that ranks high in most seeds is a finding, whichever of
its genes a given model happened to use.

Studies. The high class is a sample of studies, and for a head with few of them (stationary phase:
about 30) the choice of studies moves the ranking more than the seed does. ``study_bootstrap``
draws the studies again and reports, per gene and unit, how often it stays among the top rows.

Within studies (``within_study_drivers``, `drivers --within-study`). In a contrast the two classes are
largely different studies, so the path from the baseline to a sample crosses every difference between
those studies (medium, strain, protocol) besides the condition, and a gene that differs for such a
reason gets attribution wherever the score is at all sensitive to it. For an axis with few studies per
category the list is then mostly study differences. Within a study those are constant: the path starts
at the study's own mean profile, and a gene's attribution is regressed on the samples' position within
the study (the rank of their class or category, or a number such as the temperature), so that only what
changes with the condition inside a study counts. Studies with two or more positions are used, each
counting once.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import torch
from scipy.stats import rankdata

from .data import TrainingData


def head_score(model, x: torch.Tensor, c: torch.Tensor, head: str) -> torch.Tensor:
    """Log-odds of the head's call, with the block encoders in the graph."""
    logits = model(x, c, sample=False, train_blocks=True)["logits"][head]
    return logits[:, 1] - logits[:, 0]


def study_balanced_weights(gse: np.ndarray) -> np.ndarray:
    """Weights that sum to 1 and give every study the same total."""
    n = pd.Series(gse).map(pd.Series(gse).value_counts()).to_numpy(dtype=float)
    return (1.0 / n) / (1.0 / n).sum()


def axis_score(weights, mean, sd):
    """Score function of an `ecoli_atlas axes` axis: its weights apply to the embedding columns
    centred on the axis's fitted samples and divided by the SD `axes` used (``read_axis``)."""
    w = torch.as_tensor(np.asarray(weights, dtype=np.float32))
    m = torch.as_tensor(np.asarray(mean, dtype=np.float32))
    s = torch.as_tensor(np.asarray(sd, dtype=np.float32))

    def score(model, x: torch.Tensor, c: torch.Tensor) -> torch.Tensor:
        z = model(x, c, sample=False, train_blocks=True)["mu"]
        return ((z - m.to(z.device)) / s.to(z.device)) @ w.to(z.device)
    return score


def read_axis(summary_path, embedding: pd.DataFrame, method: str = "ordinal") -> dict:
    """An axis written by `ecoli_atlas axes` (``axis_<name>_summary.json`` beside its
    ``axis_<name>_scores.tsv``) for the bundle whose ``embedding.tsv`` is given: its name, fitted
    categories in order, the category of every sample, and the score's weights with the mean of the
    fitted samples' embedding and the SD ``axes`` divided the columns by (the summary's ``scale``: over
    the atlas samples of the run, or over the fitted samples; a summary without it used the latter)."""
    import json
    from pathlib import Path
    p = Path(summary_path)
    if not p.name.endswith("_summary.json"):
        raise ValueError(f"{p}: give the axis_<name>_summary.json that `axes` wrote")
    summary = json.loads(p.read_text())
    scores = pd.read_csv(p.with_name(p.name.replace("_summary.json", "_scores.tsv")), sep="\t", index_col=0, keep_default_na=False)
    scores.index = scores.index.astype(str)
    if method not in summary["weights"]:
        raise ValueError(f"{p}: no {method!r} weights (has {sorted(summary['weights'])})")
    cols = summary["embedding_columns"]
    missing = [c for c in cols if c not in embedding.columns]
    if missing:
        raise ValueError(f"{p}: the axis was fitted on embedding columns {missing[:3]}... that this bundle does not have")
    fitted = scores.index[scores["role"] == "fitted"]
    Z = embedding.reindex(fitted)[cols].to_numpy(dtype=np.float64)
    if np.isnan(Z).any():
        raise ValueError(f"{p}: fitted samples of the axis are not in this bundle's embedding.tsv: was it made with another bundle?")
    holdout = set(summary.get("holdout", []))
    categories = [c for c in summary["categories"] if c not in holdout]
    fitted_rank = scores.loc[fitted, "category"].map(categories.index).to_numpy()
    fitted_gse = scores.loc[fitted, "gse"].astype(str).to_numpy()
    within = bool(summary.get("within_study", False))      # `axes --within-study` divides the columns by the same SD:
    equal = bool(summary.get("equal_studies", False))      # that of the fitted samples as they are
    scaled_on = None                                       # `axes --scale atlas`: the SD over the atlas samples of the run
    if summary.get("scale", "fitted") == "atlas":
        scaled_on = [s for s in scores.index[scores["role"] != "query"] if s in embedding.index]
        sd = embedding.loc[scaled_on, cols].to_numpy(dtype=np.float64).std(0)
    else:
        sd = Z.std(0)
    sd[sd == 0] = 1.0
    full = np.zeros(embedding.shape[1])
    m_full, sd_full = np.zeros(embedding.shape[1]), np.ones(embedding.shape[1])
    idx = [list(embedding.columns).index(c) for c in cols]
    full[idx], m_full[idx], sd_full[idx] = summary["weights"][method], Z.mean(0), sd
    return {"name": p.name[len("axis_"):-len("_summary.json")], "column": summary.get("column", ""), "categories": categories,
            "category": scores["category"].astype(str), "weights": full, "mean": m_full, "sd": sd_full, "method": method,
            "columns": cols, "fitted": list(fitted), "fitted_rank": fitted_rank, "fitted_gse": fitted_gse,
            "l2": float(summary.get("l2", 1.0)), "within_study": within, "equal_studies": equal, "scaled_on": scaled_on}


def refit_axis(axis: dict, embedding: pd.DataFrame) -> dict:
    """``axis`` (from ``read_axis``) fitted again on another embedding of the same samples (another
    seed of the sweep), the way `axes` fits it: the same fitted samples and categories, the same
    model and sample weights, and the score scaled so that the median of the first fitted category
    is 0 and of the last 1, which puts the seeds' scores, and so their attributions, on one scale."""
    from .axes import AnchorModel, OrdinalModel, cell_weights, sample_weights, study_centred, study_referenced, unit_scale
    missing = [c for c in axis["columns"] if c not in embedding.columns]
    if missing:
        raise ValueError(f"axis {axis['name']}: this embedding has no columns {missing[:3]}")
    Z = embedding.reindex(axis["fitted"])[axis["columns"]].to_numpy(dtype=np.float64)
    if np.isnan(Z).any():
        raise ValueError(f"axis {axis['name']}: fitted samples missing from this embedding")
    rank, study = np.asarray(axis["fitted_rank"]), np.asarray(axis["fitted_gse"])
    lo, hi = 0, len(axis["categories"]) - 1
    rows = np.arange(len(rank))
    within = axis.get("within_study", False)
    weights_of = cell_weights if axis.get("equal_studies", False) else sample_weights
    Z_raw, scale = Z, None
    if axis.get("scaled_on"):
        scale = embedding.reindex(axis["scaled_on"])[axis["columns"]].to_numpy(dtype=np.float64).std(0)
        scale[~(scale > 0)] = 1.0
    if within:
        Z, scale = study_centred(Z, rank, study, unit_contrast=axis.get("equal_studies", False)), (Z.std(0) if scale is None else scale)
    if axis["method"] == "ordinal":
        model = OrdinalModel(axis["l2"]).fit(Z, rank, weights_of(rank, study), scale)
    else:
        ends = np.isin(rank, (lo, hi))
        model = AnchorModel().fit(Z[ends], rank[ends] == hi, weights_of(rank[ends], study[ends]), scale)
    s = model.score(Z_raw)                       # as `axes`: the scale comes from the scores of the samples as they are
    a, b = unit_scale(study_referenced(s, rank, study, np.ones(len(rank), bool)) if within else s, rank, rows, lo, hi)
    if within:                                   # as `axes --within-study`: the last category's median, from the studies' own references
        b = (a + b) if a + b != 0 else 1.0
    idx = [list(embedding.columns).index(c) for c in axis["columns"]]
    w, m, sd = np.zeros(embedding.shape[1]), np.zeros(embedding.shape[1]), np.ones(embedding.shape[1])
    w[idx], m[idx], sd[idx] = model.w / b, model.mu, model.sd
    return axis | {"weights": w, "mean": m, "sd": sd}


def integrated_gradients(model, X: torch.Tensor, C: torch.Tensor, base: torch.Tensor, head, device,
                         steps: int = 32, chunk: int = 256) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Attribution of every feature for every row of ``X`` relative to ``base`` (midpoint rule
    over ``steps`` points of the line). ``head`` is a head name or a score function
    ``(model, x, c) -> score per row`` (``axis_score``). Returns (attributions, score of the sample,
    score of the baseline with the sample's covariates)."""
    score = head if callable(head) else (lambda m, x, c: head_score(m, x, c, head))
    model.eval()
    base = base.to(device)
    attr, s_end, s_base = [], [], []
    for i in range(0, X.shape[0], chunk):
        x, c = X[i:i + chunk].to(device), C[i:i + chunk].to(device)
        delta = x - base
        total = torch.zeros_like(x)
        for k in range(steps):
            xi = (base + (k + 0.5) / steps * delta).detach().requires_grad_(True)
            total += torch.autograd.grad(score(model, xi, c).sum(), xi)[0]
        attr.append((delta * total / steps).detach().cpu())
        with torch.no_grad():
            s_end.append(score(model, x, c).cpu())
            s_base.append(score(model, base.expand_as(x), c).cpu())
    return torch.cat(attr).numpy(), torch.cat(s_end).numpy(), torch.cat(s_base).numpy()


def spearman_columns(M: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Spearman correlation of every column of ``M`` with ``v`` (0 for a constant column)."""
    R = np.apply_along_axis(rankdata, 0, M)
    r = rankdata(v)
    R, r = R - R.mean(0), r - r.mean()
    den = np.sqrt((R ** 2).sum(0) * (r ** 2).sum())
    return np.where(den > 0, (R * r[:, None]).sum(0) / np.where(den > 0, den, 1.0), 0.0)


def default_contrasts(classes: tuple) -> list:
    """First against last class, and for more than two classes also every neighbouring pair."""
    out = [(classes[0], classes[-1])]
    if len(classes) > 2:
        out += [(classes[i], classes[i + 1]) for i in range(len(classes) - 1)]
    return out


def gene_drivers(model, data: TrainingData, head: str, low: str, high: str, device, steps: int = 32) -> tuple[pd.DataFrame, dict, np.ndarray]:
    """The driver table of one contrast (one row per model feature, strongest first), a summary, and
    the mean attribution of every high-class study (studies x model features, studies in the order
    of their codes; the table's ``attribution`` is the mean of its rows)."""
    classes = data.fit_classes[head]
    for name in (low, high):
        if name not in classes:
            raise ValueError(f"{head}: {name!r} is not one of its classes {classes}")
    y = data.y_fit[head]
    lo, hi = np.where(y == classes.index(low))[0], np.where(y == classes.index(high))[0]
    return contrast_drivers(model, data, head, lo, hi, head, low, high, device, steps)


def contrast_drivers(model, data: TrainingData, score, lo: np.ndarray, hi: np.ndarray, label: str, low: str, high: str,
                     device, steps: int = 32) -> tuple[pd.DataFrame, dict, np.ndarray]:
    """``gene_drivers`` for any score (a head name or a score function such as ``axis_score``) and
    any two groups of rows of ``data`` (``lo``: the baseline class, ``hi``: the class attributed)."""
    head = label
    gse = data.gse_codes
    if not len(lo) or not len(hi):
        raise ValueError(f"{head}: no sample of {low!r} or of {high!r}")
    score_fn = score if callable(score) else (lambda m, x, c: head_score(m, x, c, score))
    w_lo, w_hi = study_balanced_weights(gse[lo]), study_balanced_weights(gse[hi])
    X = data.X.numpy()
    base = torch.tensor(w_lo @ X[lo], dtype=torch.float32)[None, :]
    attr, s_hi, s_base = integrated_gradients(model, data.X[torch.as_tensor(hi)], data.C[torch.as_tensor(hi)], base, score_fn, device, steps)
    mean_attr = w_hi @ attr
    logx = data.expression                                                  # log2 normalised expression (not the shrunk encoder input)
    both = np.concatenate([lo, hi])
    with torch.no_grad():
        score = np.concatenate([score_fn(model, data.X[torch.as_tensor(both[i:i + 2048])].to(device),
                                         data.C[torch.as_tensor(both[i:i + 2048])].to(device)).cpu().numpy()
                                for i in range(0, len(both), 2048)])
    table = pd.DataFrame({
        "feature": data.fs.ids,
        "attribution": mean_attr,
        "share": np.abs(mean_attr) / np.abs(mean_attr).sum(),
        "same_sign": ((np.sign(attr) == np.sign(mean_attr)[None, :]) * w_hi[:, None]).sum(0),
        "log2fc": w_hi @ logx[hi] - w_lo @ logx[lo],
        "score_spearman": spearman_columns(logx[both], score),
    })
    table["direction"] = np.where(table["log2fc"] >= 0, "up", "down")
    table = table.sort_values("share", ascending=False).reset_index(drop=True)
    table.insert(1, "rank", np.arange(1, len(table) + 1))
    explained, gap = float(w_hi @ attr.sum(1)), float(w_hi @ (s_hi - s_base))
    pos = table["attribution"] > 0
    summary = {"head": head, "low": low, "high": high, "steps": steps,
               "n_samples": {low: int(len(lo)), high: int(len(hi))},
               "n_studies": {low: int(len(np.unique(gse[lo]))), high: int(len(np.unique(gse[hi])))},
               "score_gap_high_minus_baseline": gap, "sum_of_attributions": explained,
               "share_of_attribution": {f"top_{k}": float(table["share"].head(k).sum()) for k in (10, 50, 200)},
               "share_of_attribution_towards_high": float(table.loc[pos, "share"].sum()),
               "towards_high_up_vs_down": {d: float(table.loc[pos & (table["direction"] == d), "share"].sum()) for d in ("up", "down")}}
    hi_gse = gse[hi]
    per_study = np.stack([attr[hi_gse == st].mean(0) for st in np.unique(hi_gse)])
    return table, summary, per_study


def within_study_drivers(model, data: TrainingData, score, position: np.ndarray, label: str, low: str, high: str, device,
                         steps: int = 32, per: str = "class step", scale_studies: bool = False) -> tuple[pd.DataFrame, dict, np.ndarray]:
    """Drivers within studies (see the module text). ``position``: one number per sample of ``data``, NaN for a
    sample that is not used (the rank of its class or category, or a measured value); ``per`` names its unit.
    For every study with two or more positions the score (a head name or a score function) is followed from the
    study's mean encoder input to each of its samples, and a gene's value is the slope of its attribution on the
    position within the study: score units per unit of position. The values of a study add up to its slope of the
    score on the position (up to the completeness of the integrated gradients). Returns the triple of
    ``contrast_drivers``: the gene table (``attribution`` = mean over the studies, each once; ``log2fc`` = the mean
    within-study log2 change per unit of position; ``same_sign`` = share of the studies with the mean's sign),
    a summary, and the studies x features matrix of the studies' values. ``scale_studies``: a study's values are
    divided by the size of its own slope of the score, so that they add up to 1 (or -1 for a study that moves against
    the score) and every study counts the same in the mean, whatever the size of its step. The summary also has the
    studies' slopes (``study_slopes``) and, under ``_study_log2fc``, the studies x features matrix of their log2
    changes (not for the JSON report)."""
    gse = data.gse_codes
    v = np.asarray(position, dtype=np.float64)
    used = np.isfinite(v)
    studies = [s for s in np.unique(gse[used]) if len(np.unique(v[used & (gse == s)])) >= 2]
    if not studies:
        raise ValueError(f"{label}: no study has samples at two or more positions; nothing to compare within a study")
    score_fn = score if callable(score) else (lambda m, x, c: head_score(m, x, c, score))
    logx = data.expression
    A, F, slopes, gaps, n_used, e_c, s_c = [], [], [], [], 0, [], []
    for s in studies:
        r = np.where(used & (gse == s))[0]
        X, C = data.X[torch.as_tensor(r)], data.C[torch.as_tensor(r)]
        attr, s_end, s_base = integrated_gradients(model, X, C, X.mean(0, keepdim=True), score_fn, device, steps)
        t = v[r] - v[r].mean()
        d = float(t @ t)
        A.append(attr.T @ t / d)
        F.append((logx[r] - logx[r].mean(0)).T @ t / d)
        slopes.append(float((s_end - s_end.mean()) @ t / d))
        gaps.append(float(np.abs(attr.sum(1) - (s_end - s_base)).max()))
        e_c.append(logx[r] - logx[r].mean(0)); s_c.append(s_end - s_end.mean())
        n_used += len(r)
    per_study = np.stack(A)
    if scale_studies:
        size = np.abs(np.array(slopes))
        if (size < 1e-9).any():
            raise ValueError(f"{label}: a study has no slope of the score on the position, so its values cannot be put on the common scale")
        per_study = per_study / size[:, None]
    mean_attr = per_study.mean(0)
    table = pd.DataFrame({
        "feature": data.fs.ids,
        "attribution": mean_attr,
        "share": np.abs(mean_attr) / np.abs(mean_attr).sum(),
        "same_sign": (np.sign(per_study) == np.sign(mean_attr)[None, :]).mean(0),
        "log2fc": np.stack(F).mean(0),
        "score_spearman": spearman_columns(np.concatenate(e_c), np.concatenate(s_c)),      # both centred within the study
    })
    table["direction"] = np.where(table["log2fc"] >= 0, "up", "down")
    table = table.sort_values("share", ascending=False).reset_index(drop=True)
    table.insert(1, "rank", np.arange(1, len(table) + 1))
    pos = table["attribution"] > 0
    summary = {"head": label, "low": low, "high": high, "steps": steps, "within_study": True, "per": per,
               "n_samples": {"used": int(n_used)}, "n_studies": {"used": int(len(studies))},
               "studies": [str(x) for x in pd.Series(data.splits["gse"].to_numpy()).groupby(gse).first().reindex(studies)],
               "study_slopes": [float(x) for x in slopes], "studies_scaled": bool(scale_studies), "_study_log2fc": np.stack(F),
               "score_gap_high_minus_baseline": float(np.mean(slopes)), "sum_of_attributions": float(mean_attr.sum()),
               "largest_completeness_gap": float(max(gaps)),
               "share_of_attribution": {f"top_{k}": float(table["share"].head(k).sum()) for k in (10, 50, 200)},
               "share_of_attribution_towards_high": float(table.loc[pos, "share"].sum()),
               "towards_high_up_vs_down": {d: float(table.loc[pos & (table["direction"] == d), "share"].sum()) for d in ("up", "down")}}
    return table, summary, per_study


def by_study_columns(per_study: np.ndarray, names: list, log2fc: np.ndarray | None = None) -> dict:
    """Columns that tell what the studies share from what one of them has alone (``per_study``: studies x rows, each
    study on the same scale; ``log2fc`` the same shape). ``shared``: the smallest of the studies' values when all
    have the same sign, with that sign, else 0: a row is as strong as its weakest study. ``shared_rank``: 1 for the
    largest ``shared`` (empty where it is 0). ``top_study`` and ``top_study_share``: the study with the largest value
    and its part of the sum of the absolute values (1 / number of studies when all are alike, 1 when one study has it
    alone). ``studies_same_change``: the number of studies whose log2 change has the sign of the mean change. Then
    ``attribution_<study>`` and ``log2fc_<study>`` for every study."""
    P = np.asarray(per_study, dtype=np.float64)
    sign, size = np.sign(P), np.abs(P)
    agree = (sign == sign[0]).all(0) & (sign[0] != 0)
    shared = np.where(agree, sign[0] * size.min(0), 0.0)
    order = np.argsort(-np.abs(shared), kind="stable")
    rank = np.full(P.shape[1], np.nan)
    rank[order] = np.arange(1, P.shape[1] + 1)
    total = size.sum(0)
    cols = {"shared": shared, "shared_rank": np.where(shared != 0, rank, np.nan),
            "top_study": np.asarray(names, dtype=object)[size.argmax(0)],
            "top_study_share": np.divide(size.max(0), total, out=np.zeros(P.shape[1]), where=total > 0)}
    if log2fc is not None:
        F = np.asarray(log2fc, dtype=np.float64)
        cols["studies_same_change"] = (np.sign(F) == np.sign(F.mean(0))[None, :]).sum(0)
    for i, n in enumerate(names):
        cols[f"attribution_{n}"] = P[i]
        if log2fc is not None:
            cols[f"log2fc_{n}"] = F[i]
    return cols


def study_bootstrap(per_study: np.ndarray, top: int, n_boot: int = 200, seed: int = 0) -> dict:
    """Stability of the attributions when the high-class studies are drawn again with replacement
    (every study counting once, as in the attribution itself). ``per_study`` is studies x rows.
    Returns per row: ``study_sd``, the spread of the mean attribution over the draws;
    ``study_in_top``, the share of draws in which the row is among the ``top`` rows by absolute
    attribution; ``study_same_sign``, the share of draws with the sign of the full mean. The
    baseline (the low class) is held fixed, so this is the part of the uncertainty that comes from
    which high-class studies the atlas holds. The draws depend only on ``seed`` and the number of
    studies, so gene and unit tables of one contrast use the same draws."""
    J, n = per_study.shape
    rng = np.random.default_rng(seed)
    full = per_study.mean(0)
    top = min(top, n)
    boot = np.empty((n_boot, n))
    in_top = np.zeros(n)
    for b in range(n_boot):
        w = np.bincount(rng.integers(0, J, J), minlength=J) / J
        boot[b] = w @ per_study
        in_top[np.argpartition(-np.abs(boot[b]), top - 1)[:top]] += 1
    return {"study_sd": boot.std(0, ddof=1) if n_boot > 1 else np.zeros(n), "study_in_top": in_top / n_boot,
            "study_same_sign": (np.sign(boot) == np.sign(full)[None, :]).mean(0)}


def joint_draws(n_seeds: int, n_studies: int, n_boot: int, seed: int = 0):
    """The weights of ``n_boot`` joint draws: the seeds and the studies each drawn again with replacement, in one draw.
    Yields (seed weights, study weights), each adding up to 1. They depend only on the three numbers and ``seed``, so
    genes, units and modules of one contrast use the same draws."""
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        yield (np.bincount(rng.integers(0, n_seeds, n_seeds), minlength=n_seeds) / n_seeds,
               np.bincount(rng.integers(0, n_studies, n_studies), minlength=n_studies) / n_studies)


def joint_bootstrap(per_seed_study: np.ndarray, top: int, n_boot: int = 1000, seed: int = 0) -> dict:
    """The uncertainty of the attributions from the seeds and the studies together. ``per_seed_study`` is seeds x
    studies x rows (one seed: the studies alone are drawn). In every draw the seeds and the studies are both drawn
    again with replacement and the mean is taken over the drawn seeds and studies, as the reported attribution is the
    mean over all of them; a seed that reads one study unlike the others therefore counts, which neither the spread
    over the seeds (studies fixed) nor ``study_bootstrap`` (mean over the seeds first) shows. Returns per row:
    ``joint_sd``, the spread of the mean over the draws; ``joint_lo`` and ``joint_hi``, its 2.5% and 97.5% points;
    ``joint_same_sign``, the share of draws with the sign of the full mean; ``joint_in_top``, the share of draws in
    which the row is among the ``top`` rows by absolute attribution. As in ``study_bootstrap`` the baseline of a
    contrast of two classes is held fixed."""
    A = np.asarray(per_seed_study, dtype=np.float64)
    if A.ndim != 3:
        raise ValueError("joint_bootstrap takes seeds x studies x rows")
    S, J, n = A.shape
    full = A.mean((0, 1))
    top = min(top, n)
    boot = np.empty((n_boot, n))
    in_top = np.zeros(n)
    for b, (ws, wj) in enumerate(joint_draws(S, J, n_boot, seed)):
        boot[b] = np.einsum("s,sjr,j->r", ws, A, wj)
        in_top[np.argpartition(-np.abs(boot[b]), top - 1)[:top]] += 1
    lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
    return {"joint_sd": boot.std(0, ddof=1) if n_boot > 1 else np.zeros(n), "joint_lo": lo, "joint_hi": hi,
            "joint_same_sign": (np.sign(boot) == np.sign(full)[None, :]).mean(0), "joint_in_top": in_top / n_boot}


def unit_matrix(unit: np.ndarray) -> np.ndarray:
    """Features x units 0/1 matrix in the unit order of ``np.unique(unit)``; ``A @ G`` adds the
    attributions of the members of every unit."""
    _, inv = np.unique(unit, return_inverse=True)
    G = np.zeros((len(unit), inv.max() + 1))
    G[np.arange(len(unit)), inv] = 1.0
    return G


def expression_units(feat: pd.DataFrame, ids: list, logx: np.ndarray, gse: np.ndarray, min_r: float = 0.6,
                     max_gap: int = 500, min_study: int = 4) -> np.ndarray:
    """Unit number of every model feature. Two features that follow each other on the same strand of
    the same replicon, at most ``max_gap`` bp apart, are joined when their log expression has a
    Pearson correlation of at least ``min_r`` after the mean of every study has been removed
    (studies with at least ``min_study`` samples). Features without a position are units of their own."""
    cols = {"Chr", "Start", "End", "Strand"}
    unit = np.arange(len(ids))
    if not cols <= set(feat.columns):
        return unit
    pos = feat.reindex(ids)
    start, end = pd.to_numeric(pos["Start"], errors="coerce").to_numpy(), pd.to_numeric(pos["End"], errors="coerce").to_numpy()
    sizes = pd.Series(gse).map(pd.Series(gse).value_counts()).to_numpy()
    keep = sizes >= min_study
    Z = logx[keep] - pd.DataFrame(logx[keep]).groupby(gse[keep]).transform("mean").to_numpy()
    Z = Z - Z.mean(0)
    Z = Z / np.maximum(np.sqrt((Z ** 2).sum(0)), 1e-12)
    order = [i for i in np.lexsort((start, pos["Chr"].astype(str).to_numpy())) if not np.isnan(start[i])]
    for a, b in zip(order[:-1], order[1:]):
        if (pos["Chr"].iloc[a] == pos["Chr"].iloc[b] and pos["Strand"].iloc[a] == pos["Strand"].iloc[b]
                and start[b] - end[a] <= max_gap and float(Z[:, a] @ Z[:, b]) >= min_r):
            unit[b] = unit[a]
    return unit


def unit_name(symbols: list) -> str:
    """`pspABCD` for genes that share their first three letters, otherwise `first-last`, with the
    number of genes when there are more than two."""
    symbols = [s for s in symbols if s]
    if len(symbols) <= 1:
        return symbols[0] if symbols else ""
    if all(len(s) == 4 and s[:3] == symbols[0][:3] for s in symbols):
        return symbols[0][:3] + "".join(s[3] for s in symbols)
    return f"{symbols[0]}-{symbols[-1]}" + (f" ({len(symbols)})" if len(symbols) > 2 else "")


def combine_seeds(tables: list, key: str, top: int) -> pd.DataFrame:
    """One table from the tables of several seeds (same rows, any order): ``attribution`` is the mean
    over the seeds and the ranking is made from it; ``seeds_same_sign`` and ``seeds_in_top`` count
    the seeds in which a row has the sign of the mean and is among that seed's ``top`` rows."""
    first = tables[0].set_index(key)
    A = np.column_stack([t.set_index(key)["attribution"].reindex(first.index).to_numpy() for t in tables])
    R = np.column_stack([t.set_index(key)["rank"].reindex(first.index).to_numpy() for t in tables])
    out = first.drop(columns=[c for c in ("rank", "share", "attribution", "attribution_per_gene", "same_sign", "score_spearman")
                              if c in first.columns]).copy()
    mean = A.mean(1)
    out.insert(0, "attribution", mean)
    out.insert(1, "share", np.abs(mean) / np.abs(mean).sum())
    out.insert(2, "n_seeds", len(tables))
    out.insert(3, "seeds_same_sign", (np.sign(A) == np.sign(mean)[:, None]).sum(1))
    out.insert(4, "seeds_in_top", (R <= top).sum(1))
    out.insert(5, "attribution_sd", A.std(1))
    if "n_genes" in out.columns:
        out.insert(6, "attribution_per_gene", mean / out["n_genes"].to_numpy())
    for col in ("same_sign", "score_spearman"):
        if col in first.columns:
            out[col] = np.column_stack([t.set_index(key)[col].reindex(first.index).to_numpy() for t in tables]).mean(1)
    out = out.sort_values("share", ascending=False).reset_index()
    out.insert(1, "rank", np.arange(1, len(out) + 1))
    return out


def unit_table(genes: pd.DataFrame, unit: np.ndarray, ids: list) -> pd.DataFrame:
    """Attributions added up over the expression units (one row per unit, strongest first).
    ``genes`` is a driver table with ``feature``, ``attribution``, ``log2fc`` and, when present,
    ``symbol`` and ``product``; the members of a unit are listed in genome order. ``unit_id`` is the
    feature id of its first gene, ``lead_feature`` the gene with the largest attribution."""
    g = genes.set_index("feature").reindex(ids)
    g["unit"] = unit
    sym = g["symbol"] if "symbol" in g.columns else pd.Series(g.index, index=g.index)
    sym = sym.where(sym != "", pd.Series(g.index, index=g.index))
    rows = []
    for u, sub in g.groupby("unit", sort=False):
        best = sub["attribution"].abs().idxmax()
        rows.append({"unit": unit_name(list(sym[sub.index])), "n_genes": len(sub), "attribution": float(sub["attribution"].sum()),
                     "log2fc": float(sub["log2fc"].mean()), "genes": ",".join(sym[sub.index]), "unit_id": sub.index[0], "lead_feature": best,
                     "products": "; ".join(dict.fromkeys(p for p in (sub["product"] if "product" in sub.columns else []) if p))})
    out = pd.DataFrame(rows)
    out["share"] = out["attribution"].abs() / out["attribution"].abs().sum()
    out["direction"] = np.where(out["log2fc"] >= 0, "up", "down")
    out["attribution_per_gene"] = out["attribution"] / out["n_genes"]
    out = out.sort_values("share", ascending=False).reset_index(drop=True)
    out.insert(1, "rank", np.arange(1, len(out) + 1))
    return out[["unit", "rank", "n_genes", "attribution", "attribution_per_gene", "share", "direction", "log2fc", "genes", "unit_id", "lead_feature", "products"]]
