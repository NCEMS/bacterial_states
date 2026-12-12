"""The `batch_tracking` panel: how the most study-variable RegulonDB sets of LB exponential cultures follow the growth
state of each study.

The sets are the ``TOP`` RegulonDB regulons (whole: activated and repressed targets together) with the largest NES (FDR < 0.05) in the pooled batch GSEA of the module
table (`gsea_batch_modules.tsv` of the `gsea` panel, `fig_gsea_batch_regulondb`), or ``DEFAULT_SETS`` without it.
The studies are those of ``pca.lab_subsets``: exponential, untreated wild type, LB; MG1655, BW25113 and, as a third
group, the other laboratory strains (``pca.LAB_GROUPS``). One point per study: the set's mean log2 expression against the
mean log2 expression of the ribosomal proteins (``x="ribosome"``, the default; a growth-rate marker) or the study's
mean phase ordinal score (``x="phase"``: the growth-phase axis of the embedding, early exponential = 0, stationary =
1, fitted as `ecoli_atlas axes` fits an axis and scored without the sample's study; within
exponential cultures it explains less of the sets' variation than the ribosomal proteins). Panels are in the order
of the NES, and every panel spans the same number of log2 units, so the spreads compare directly. Each panel gives
the R² of one line for all studies and the residual SD around it (log2 units): how much of the between-study
variation the growth state explains, and how much scatter is left. Sets that change with the growth slowdown in LB
(RpoS, Crp, Fnr, ArcA) follow the ribosomal proteins; the flagellar sets (FlhDC, FliA), which differ between lab
stocks (on or off), do not.

`batch_tracking_regulons.tsv`: every RegulonDB regulon of the batch GSEA (its columns there: size, ES, NES, p, FDR)
with ``enriched`` (FDR < 0.05), ``shown`` (one of the ``TOP`` panels) and the line through the studies against the
same x: slope with its 95% CI, r, R², the t-test p of the slope and its Benjamini-Hochberg q over all regulons
(``q_slope``), and the residual SD. The panel's result counts the regulons, the enriched ones and those of them without
a slope (q_slope >= 0.05).

Regulons are whole: a regulator's activated and repressed targets in one set, every target's log2 expression averaged
without a sign (``modules.whole_regulons``). The GSEA ranking (the spread of each gene between studies) has no sign
either, so a set is enriched when its targets differ between studies in either direction. Most targets are shared
between regulons, so the regulons are not independent readings: `batch_clusters` groups the genes themselves.

Variation against random genes (``variation_null``; needs the feature table, `figures --features`): the SD of a set's
mean over the study means shrinks with the set's size and is larger for weakly expressed genes, so a raw SD does not
rank sets. Every whole regulon of `batch_tracking_regulons.tsv` with >= ``MIN_VAR_GENES`` genes is compared with ``N_NULL`` random sets that replace each of its expression units (neighbouring
same-strand genes that are correlated within studies, ``drivers.expression_units``: operons) by a random unit of the
same size class (1, 2, 3, 4+ of the set's genes) and decile of mean expression. Columns: ``sd`` (SD of the study
means), ``sd_ratio`` (over the median of the random sets) and ``p_sd`` / ``q_sd``; ``residual_ratio`` /
``p_residual`` / ``q_residual`` the same for the SD around the line against ``x`` (what the growth state leaves).
One-sided (above the random sets), q by Benjamini-Hochberg. On random unit-structured sets of 5-100
genes the share below p = 0.05 is 0.03-0.07.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .pca import OTHER_LAB as OTHER, lab_subsets
from .plotting import savefig

TABLE_FILE = "batch_tracking.tsv"
REGULONS_FILE = "batch_tracking_regulons.tsv"
TOP = 9
MIN_VAR_GENES = 10      # genes of a set for the comparison with random sets
N_NULL = 2000           # random sets per set
EXPR_BINS = 10          # expression deciles of the random units
DEFAULT_SETS = ("regulondb:RpoS", "regulondb:Crp", "regulondb:Fnr", "regulondb:ArcA", "regulondb:FliA")
RIBOSOME = r"^rp[lsm][A-Z]$"
GSEA_STRAINS = ("MG1655", "BW25113")       # the strains whose within-strain spreads order the panels without GSEA
COLORS = {"MG1655": "#1f77b4", "BW25113": "#d62728", OTHER: "#2ca02c"}
PHASE_AXIS = "phase:growth_phase:lag,early_exponential,mid_exponential,transition,stationary,late_stationary,long_term_stationary"
PHASE_HOLDOUT = ("lag", "late_stationary", "long_term_stationary")
PHASE_WHERE = {"treated": ["false"], "standard_rnaseq": ["true"]}
X_AXES = {"phase": "phase ordinal score, study mean\n(early exponential = 0, stationary = 1)",
          "ribosome": "ribosomal proteins, mean log2 expression\n(slower growth  <-  ->  faster growth)"}
NOT_SETS = ("strain", "strain_name", "gse", "n", "ribosome", "phase")


def _bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values (NaN kept)"""
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        v = p[ok]
        o = np.argsort(v)
        r = v[o] * len(v) / np.arange(1, len(v) + 1)
        q_ok = np.empty_like(v)
        q_ok[o] = np.minimum(1, np.minimum.accumulate(r[::-1])[::-1])
        q[ok] = q_ok
    return q


def gsea_regulons(out_dir, database: str = "RegulonDB") -> pd.DataFrame | None:
    """Every set of ``database`` in the pooled batch GSEA (`gsea_batch_modules.tsv` in ``out_dir``), by NES; None when
    the table is missing."""
    path = Path(out_dir) / "gsea_batch_modules.tsv"
    if not path.exists():
        return None
    a = pd.read_csv(path, sep="\t", keep_default_na=False)
    a = a[a["database"] == database].astype({"nes": float, "fdr": float})
    return a.sort_values("nes", ascending=False).reset_index(drop=True)


def regulon_slopes(t: pd.DataFrame, regulons: pd.DataFrame, shown=(), x: str = "ribosome") -> tuple[pd.DataFrame, dict]:
    """The table of `batch_tracking_regulons.tsv` (see the module docstring) from the per-study table ``t``
    (``study_table`` with every regulon of ``regulons``) and the GSEA rows ``regulons``; and the counts."""
    from scipy import stats
    t = t[t[x].notna()]
    xv = t[x].to_numpy(dtype=float)
    rows = []
    for term in regulons["term"]:
        r = {"term": term}
        if term in t.columns and t[term].notna().all() and len(t) > 2:
            y = t[term].to_numpy(dtype=float)
            lr = stats.linregress(xv, y)
            half = stats.t.ppf(0.975, len(y) - 2) * lr.stderr
            resid = y - (lr.intercept + lr.slope * xv)
            r.update(slope=lr.slope, slope_lo=lr.slope - half, slope_hi=lr.slope + half, r=lr.rvalue,
                     r2=lr.rvalue ** 2, p_slope=lr.pvalue, residual_sd=float(np.sqrt((resid ** 2).sum() / (len(y) - 2))))
        rows.append(r)
    out = regulons.drop(columns=[c for c in ("lead_genes",) if c in regulons]).merge(pd.DataFrame(rows), on="term",
                                                                                       how="left")
    out.insert(out.columns.get_loc("fdr") + 1, "enriched", out["fdr"] < 0.05)
    out.insert(out.columns.get_loc("enriched") + 1, "shown", out["term"].isin(set(shown)))
    out["q_slope"] = _bh(out["p_slope"].to_numpy())
    tested = out["p_slope"].notna()
    no_slope = tested & (out["q_slope"] >= 0.05)
    counts = {"x": x, "regulons": int(len(out)), "tested": int(tested.sum()),
              "with_slope": int((tested & ~no_slope).sum()), "without_slope": int(no_slope.sum()),
              "enriched": int(out["enriched"].sum()), "enriched_tested": int((out["enriched"] & tested).sum()),
              "enriched_without_slope": int((out["enriched"] & no_slope).sum()),
              "shown_without_slope": [str(n) for n in out.loc[out["shown"] & no_slope, "name"]]}
    return out, counts


def top_sets(out_dir, database: str = "RegulonDB", n: int = TOP) -> pd.DataFrame | None:
    """The ``n`` sets of ``database`` with FDR < 0.05 and the largest NES in the pooled batch GSEA
    (`gsea_batch_modules.tsv` in ``out_dir``), in that order: term, nes; None when the table is missing."""
    path = Path(out_dir) / "gsea_batch_modules.tsv"
    if not path.exists():
        return None
    a = pd.read_csv(path, sep="\t", keep_default_na=False)
    a = a[a["database"] == database].astype({"nes": float, "fdr": float})
    return a[a["fdr"] < 0.05].sort_values("nes", ascending=False).head(n)[["term", "nes"]].reset_index(drop=True)


def phase_scores(ctx) -> np.ndarray:
    """Every sample's phase ordinal score on the embedding (``PHASE_AXIS``, an `ecoli_atlas axes` fit: untreated
    standard RNA-seq, lag and the late stationary levels held out; each sample scored by a model that has not seen its
    study)."""
    from ..axes import AxisSpec, axis_scores, category_frame
    spec = AxisSpec.parse(PHASE_AXIS, holdout=PHASE_HOLDOUT)
    frame = category_frame(ctx.meta, ctx.data.splits, spec, PHASE_WHERE)
    return axis_scores(ctx.z, frame, spec, seed=ctx.seed)["scores"]["ordinal"].to_numpy()


def study_table(ctx, modules, terms) -> tuple[pd.DataFrame, dict]:
    """One row per study of ``pca.lab_subsets``: strain, strain_name (the most common one), gse, n, the mean phase
    ordinal score, and the mean log2 expression of the ribosomal proteins and of every set of ``terms``; and
    {term: set name}. The number of genes of every column is in ``attrs["n_genes"]``."""
    from ..modules import read_module_table, whole_regulons
    mod = whole_regulons(read_module_table(modules)).set_index("term")
    sym = pd.Index([str(x) for x in ctx.gene_names])
    groups = {t: np.where(sym.isin(mod.loc[t, "genes"].split(",")))[0] for t in terms if t in mod.index}
    names = {t: str(mod.loc[t, "name"]) for t in groups}
    return study_means(ctx, groups), names


def study_means(ctx, groups: dict) -> pd.DataFrame:
    """The per-study table of ``study_table`` for gene sets given as {column: feature indices}"""
    rib = np.where(pd.Index([str(x) for x in ctx.gene_names]).str.match(RIBOSOME))[0]
    phase = phase_scores(ctx)
    strain_name = ctx.column("strain_name")
    rows = []
    for strain, mask in lab_subsets(ctx).items():
        idx = np.where(mask)[0]
        for gse in pd.unique(ctx.gse[idx]):
            r = idx[ctx.gse[idx] == gse]
            rows.append({"strain": strain, "strain_name": (pd.Series(strain_name[r]).replace("", np.nan).mode().tolist() or [ctx.column("strain_group")[r[0]]])[0], "gse": gse, "n": len(r),
                         "phase": float(np.nanmean(phase[r])), "ribosome": float(ctx.logx[np.ix_(r, rib)].mean()),
                         **{k: float(ctx.logx[np.ix_(r, c)].mean()) for k, c in groups.items() if len(c)}})
    t = pd.DataFrame(rows)
    t.attrs["n_genes"] = {k: int(len(c)) for k, c in groups.items()}
    return t


def study_matrix(ctx) -> np.ndarray:
    """Studies x features: the mean log2 expression of every feature over each study's samples, in the row order of
    ``study_means``"""
    rows = []
    for strain, mask in lab_subsets(ctx).items():
        idx = np.where(mask)[0]
        for gse in pd.unique(ctx.gse[idx]):
            rows.append(ctx.logx[idx[ctx.gse[idx] == gse]].mean(0))
    return np.asarray(rows)


def feature_units(ctx, features) -> np.ndarray:
    """The expression unit of every model feature (``drivers.expression_units`` on the training samples, as `drivers`
    makes them)"""
    from ..drivers import expression_units
    from ..features import read_feature_table
    data = ctx.data
    return expression_units(read_feature_table(features), data.fs.ids, data.expression[data.tr_rows],
                            data.splits["gse"].to_numpy()[data.tr_rows])


def variation_null(M: np.ndarray, xv: np.ndarray, sets: dict, unit: np.ndarray, exclude=(), n_null: int = N_NULL,
                   bins: int = EXPR_BINS, min_genes: int = MIN_VAR_GENES, seed: int = 0) -> pd.DataFrame:
    """The comparison with random sets of the module docstring. ``M``: studies x features (``study_matrix``), ``xv``
    the x of every study, ``sets`` {key: feature indices}, ``unit`` the expression unit of every feature, ``exclude``
    features that are in no set nor random set (the ribosomal proteins of x). One row per key with >= ``min_genes``
    genes: key, genes, mean_expr, sd, sd_ratio, p_sd, q_sd, residual_sd, residual_ratio, p_residual, q_residual."""
    ok = ~np.isnan(xv)
    M, xv = M[ok], xv[ok]
    S = len(xv)
    X = np.c_[np.ones(S), xv]
    P = np.eye(S) - X @ np.linalg.pinv(X)                     # residuals from the line against x
    pool = np.setdiff1d(np.arange(M.shape[1]), np.asarray(list(exclude), dtype=int))
    expr = M.mean(0)
    edges = np.quantile(expr[pool], np.linspace(0, 1, bins + 1)[1:-1])
    uu = unit[pool]
    members = [pool[uu == u] for u in np.unique(uu)]
    ubin = np.array([np.searchsorted(edges, expr[g].mean()) for g in members])
    usize = np.array([min(len(g), 4) for g in members])
    usum = np.array([M[:, g].sum(1) for g in members])          # units x studies
    un = np.array([len(g) for g in members])
    strata = {}
    for i, key in enumerate(zip(ubin, usize)):
        strata.setdefault(key, []).append(i)
    strata = {k: np.array(v) for k, v in strata.items()}

    def stratum(b, z):
        for zz in (z, z - 1, z + 1, 1):                        # a nearby size class where a stratum is (nearly) empty
            if (b, zz) in strata and len(strata[(b, zz)]) >= 5:
                return strata[(b, zz)]
        return strata[min(strata, key=lambda k: abs(k[0] - b) + abs(k[1] - z))]

    def spread(Y):                                               # rows: sets of study means
        r = Y @ P.T
        return Y.std(1, ddof=1), np.sqrt((r ** 2).sum(1) / max(S - 2, 1))

    rng = np.random.default_rng(seed)
    rows = []
    for key, cols in sets.items():
        cols = np.setdiff1d(np.asarray(cols, dtype=int), np.asarray(list(exclude), dtype=int))
        if len(cols) < min_genes:
            continue
        sd, rsd = spread(M[:, cols].mean(1)[None, :])
        parts = pd.Series(cols).groupby(unit[cols]).apply(list)
        draws = np.stack([rng.choice(stratum(np.searchsorted(edges, expr[p].mean()), min(len(p), 4)), n_null)
                          for p in parts], 1)                    # n_null x units of the set
        nsd, nrsd = spread(usum[draws].sum(1) / un[draws].sum(1)[:, None])
        rows.append({"key": key, "genes": len(cols), "mean_expr": float(expr[cols].mean()),
                     "sd": float(sd[0]), "sd_ratio": float(sd[0] / np.median(nsd)),
                     "p_sd": float((1 + (nsd >= sd[0]).sum()) / (n_null + 1)),
                     "residual_sd": float(rsd[0]), "residual_ratio": float(rsd[0] / np.median(nrsd)),
                     "p_residual": float((1 + (nrsd >= rsd[0]).sum()) / (n_null + 1))})
    out = pd.DataFrame(rows, columns=["key", "genes", "mean_expr", "sd", "sd_ratio", "p_sd", "residual_sd",
                                      "residual_ratio", "p_residual"])
    out.insert(out.columns.get_loc("p_sd") + 1, "q_sd", _bh(out["p_sd"].to_numpy()))
    out["q_residual"] = _bh(out["p_residual"].to_numpy())
    return out


def _with_null(table: pd.DataFrame, null: pd.DataFrame | None, prefix: str) -> pd.DataFrame:
    """``table`` (column term) with the columns of ``variation_null`` as ``<prefix><column>``"""
    if null is None:
        return table
    cols = ["sd_ratio", "p_sd", "q_sd", "residual_ratio", "p_residual", "q_residual"]
    return table.merge(null.set_index("key")[cols].add_prefix(prefix), left_on="term", right_index=True, how="left")


def _null_counts(null: pd.DataFrame) -> dict:
    return {"tested": int(len(null)), "sd_above_random": int((null["q_sd"] < 0.05).sum()),
            "residual_above_random": int((null["q_residual"] < 0.05).sum()),
            "residual_above_random_sets": [str(k).split(":", 1)[-1] for k in
                                           null.sort_values("residual_ratio", ascending=False)
                                           .loc[lambda d: d["q_residual"] < 0.05, "key"]]}


def _null_inputs(ctx, features, t: pd.DataFrame, x: str):
    """(study matrix, x of every study, units, ribosomal features) for ``variation_null``, or None without features"""
    if not features:
        return None
    if "variation_null" not in ctx._cache:
        rib = np.where(pd.Index([str(g) for g in ctx.gene_names]).str.match(RIBOSOME))[0]
        ctx._cache["variation_null"] = (study_matrix(ctx), feature_units(ctx, features), rib)
    M, unit, rib = ctx._cache["variation_null"]
    return M, t[x].to_numpy(dtype=float), unit, rib


def _line(xv, y) -> dict:
    k, b = np.polyfit(xv, y, 1)
    resid = y - (k * xv + b)
    return {"slope": float(k), "intercept": float(b), "r": float(np.corrcoef(xv, y)[0, 1]),
            "r2": 1 - float(resid.var()) / float(y.var()),                       # one line for all studies
            "residual_sd": float(np.sqrt((resid ** 2).sum() / max(len(y) - 2, 1)))}   # scatter around it, log2 units


def _size(n):
    return 25 + 12 * np.asarray(n, dtype=float)


def spreads(t: pd.DataFrame, cols) -> pd.DataFrame:
    """Per set: the SD of the study means within MG1655 and within BW25113 and their sum; sorted by the sum, largest first."""
    sd = t[t["strain"].isin(GSEA_STRAINS)].groupby("strain")[list(cols)].std().T
    sd["sum"] = sd.sum(axis=1)
    return sd.sort_values("sum", ascending=False)


def plot_batch_tracking(t: pd.DataFrame, out_dir, formats, names: dict | None = None, nes: pd.DataFrame | None = None,
                        x: str = "ribosome", name: str = "fig_batch_tracking",
                        what_sets: str = "the most study-variable RegulonDB sets") -> dict:
    """The figure from the table of ``study_table`` (also `batch_tracking.tsv`): one panel per set column (every column
    but ``NOT_SETS``) against column ``x`` (``X_AXES``), in the order of ``nes`` (``top_sets``), else by ``spreads``.
    """
    import matplotlib.pyplot as plt
    names = names or {}
    cols = [c for c in t.columns if c not in NOT_SETS]
    sp = spreads(t, cols)
    nes = nes.set_index("term") if nes is not None else None
    order = [c for c in nes.index if c in cols] if nes is not None else list(sp.index)
    t = t[t[x].notna()].reset_index(drop=True)
    xv = t[x].to_numpy(dtype=float)
    span = max(t[c].max() - t[c].min() for c in order) + 1.0
    ncol = 3
    nrow = int(np.ceil(len(order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5 * ncol, 4.3 * nrow + 0.8), squeeze=False)
    axes = axes.ravel()
    groups = [g for g in COLORS if (t["strain"] == g).any()]
    result = {"x": x, "n_studies": int(len(t)), "studies": {g: int((t["strain"] == g).sum()) for g in groups},
              "y_span_log2": float(span), "sets": {}}
    xs = np.linspace(xv.min(), xv.max(), 10)
    for ax, col in zip(axes, order):
        y = t[col].to_numpy()
        fit = _line(xv, y)
        result["sets"][col] = {"name": names.get(col, col), **{k_: fit[k_] for k_ in ("r", "r2", "residual_sd")},
                               "sd_between_studies": {k_: float(v) for k_, v in sp.loc[col].items()}}
        for strain in groups:
            m = (t["strain"] == strain).to_numpy()
            ax.scatter(xv[m], y[m], s=_size(t["n"][m]), color=COLORS[strain], alpha=0.75, edgecolors="black",
                       linewidths=0.5)
        ax.plot(xs, fit["slope"] * xs + fit["intercept"], color="0.5", lw=1, ls="--")
        lo, hi = y.min(), y.max()
        ax.set_title(f"{names.get(col, col)}\nR\u00b2 = {fit['r2']:.2f};  residual SD = {fit['residual_sd']:.2f} log2",
                     fontsize=11)
        mid = (lo + hi) / 2
        ax.set_ylim(mid - span / 2, mid + span / 2)
        ax.set_ylabel("mean log2 expression", fontsize=10)
        ax.set_xlabel(X_AXES[x], fontsize=9.5)
    for ax in axes[len(order):]:
        ax.axis("off")
    strains = [plt.scatter([], [], s=_size(3), color=COLORS[g], alpha=0.75, edgecolors="black", linewidths=0.5, label=g)
               for g in groups]
    nmax = int(t["n"].max())
    counts = [plt.scatter([], [], s=_size(n), color="0.6", alpha=0.75, edgecolors="black", linewidths=0.5,
                          label=f"{n} sample{'s' if n > 1 else ''}") for n in sorted({n for n in (1, 3, 8, nmax) if n <= nmax})]
    fig.legend(handles=strains + counts, loc="lower center", ncol=len(strains) + len(counts), fontsize=10, frameon=False,
               bbox_to_anchor=(0.5, 0.0), title="strain; samples in the study (point size)", title_fontsize=10)
    what = "the phase ordinal score" if x == "phase" else "the ribosomal proteins"
    fig.suptitle(f"{len(t)} LB 'exponential' studies of lab strains, one point each; {what_sets} "
                 f"against {what}\n(one line for all studies; every panel spans {span:.0f} log2 units)", fontsize=13)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    savefig(fig, out_dir, name, formats)
    return result


def fig_batch_tracking(ctx, out_dir, formats, modules=None, x: str = "ribosome", features=None) -> dict:
    """Writes `fig_batch_tracking` and `batch_tracking.tsv`; needs the module table (``modules``). Run after the `gsea`
    panel to take its top RegulonDB sets. With ``features`` (the counting feature table) the regulons are also compared
    with random sets (``variation_null``)."""
    if not modules:
        return {"skipped": "needs the module table (figures --modules, from `ecoli_atlas download modules`)"}
    found = top_sets(out_dir)
    terms = list(found["term"]) if found is not None else list(DEFAULT_SETS)
    regs = gsea_regulons(out_dir)
    every = list(dict.fromkeys(terms + (list(regs["term"]) if regs is not None else [])))
    t_all, names = study_table(ctx, modules, every)
    t = t_all[[c for c in t_all.columns if c in NOT_SETS or c in terms]].copy()
    t.attrs = dict(t_all.attrs)
    if len(t) < 3:
        return {"skipped": f"{len(t)} studies in the lab-strain subsets"}
    t.to_csv(f"{out_dir}/{TABLE_FILE}", sep="\t", index=False, float_format="%.4f")
    res = plot_batch_tracking(t, out_dir, formats, names, found, x=x)
    sets = (found if found is not None else pd.DataFrame({"term": terms})).assign(name=lambda d: d["term"].map(names))
    fit = pd.DataFrame({k: {c: v[c] for c in ("r", "r2", "residual_sd")} for k, v in res["sets"].items()}).T
    sets.merge(fit, left_on="term", right_index=True).to_csv(f"{out_dir}/batch_tracking_sets.tsv", sep="\t", index=False,
                                                              float_format="%.4f")
    out = res | {"from_gsea": found is not None}
    if regs is not None:
        table, counts = regulon_slopes(t_all, regs, shown=terms, x=x)
        inputs = _null_inputs(ctx, features, t_all, x)
        if inputs is not None:
            M, xv, unit, rib = inputs
            from ..modules import read_module_table, whole_regulons
            mod = whole_regulons(read_module_table(modules)).set_index("term")
            sym = pd.Index([str(g) for g in ctx.gene_names])
            sets = {r: np.where(sym.isin(str(mod.loc[r, "genes"]).split(",")))[0] for r in regs["term"] if r in mod.index}
            null = variation_null(M, xv, sets, unit, exclude=rib)
            table = _with_null(table, null, "")
            counts["random_sets"] = _null_counts(null)
        table.to_csv(f"{out_dir}/{REGULONS_FILE}", sep="\t", index=False, float_format="%.4g")
        out["regulons"] = counts
    return out
