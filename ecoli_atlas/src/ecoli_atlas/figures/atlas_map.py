"""Static two-dimensional maps of the whole atlas embedding: UMAP (`atlas_umap`) and PC1 against PC2 (`atlas_pca`).
The same six panels on both: split, the three calls' labels, the phase score and the largest studies. Every sample of
the bundle's tables is drawn (training pool, TEST and projected-only). The UMAP is the one of `ecoli_atlas neighbors
--umap` (``compare.umap_fit``: all embedding columns, cosine, 30 neighbours, min_dist 0.3, seed 77), so its layout is
that of the neighbours example's map."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..config import HEADS
from .plotting import savefig, tab20_pairs
from .split_balance import TITLES

COORDS_FILE = "atlas_map.tsv"
UMAP_SEED = 77
N_STUDIES = 10          # studies coloured in the study panel, by size
SPLIT_NAMES = {1: "training pool", 3: "TEST", 0: "projected only"}
GREY = "0.82"


def _coords(ctx) -> pd.DataFrame:
    """UMAP and PCA coordinates of every sample, made once per context and written to ``COORDS_FILE``."""
    if "atlas_map" not in ctx._cache:
        from sklearn.decomposition import PCA
        from ..compare import umap_fit
        z = np.asarray(ctx.z, dtype=np.float64)
        pca = PCA(n_components=2).fit(z)
        pc = pca.transform(z)
        xy = umap_fit(z, UMAP_SEED).embedding_
        df = pd.DataFrame({"umap1": xy[:, 0], "umap2": xy[:, 1], "pc1": pc[:, 0], "pc2": pc[:, 1]},
                          index=pd.Index(ctx.ids, name="sample"))
        df["gse"] = ctx.gse
        df["split"] = [SPLIT_NAMES.get(int(s), str(s)) for s in ctx.split]
        for h in HEADS:
            if h in ctx.scores:
                df[f"{h}_label"] = ctx.labels(h)
                df[f"{h}_score"] = np.asarray(ctx.scores[h], dtype=float)
        ctx._cache["atlas_map"] = (df, [float(v) for v in pca.explained_variance_ratio_])
    return ctx._cache["atlas_map"]


def _scatter_groups(ax, x, y, groups: np.ndarray, order: list, colors: dict, title: str, other: str = "no label"):
    """Grey for samples outside ``order`` (drawn first), then each group in ``order``."""
    rest = ~np.isin(groups, order)
    if rest.any():
        ax.scatter(x[rest], y[rest], s=2, c=GREY, lw=0, rasterized=True, label=f"{other} ({int(rest.sum())})")
    for g in order:
        m = groups == g
        if m.any():
            ax.scatter(x[m], y[m], s=3, color=colors[g], lw=0, rasterized=True, label=f"{g} ({int(m.sum())})")
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=7, markerscale=3, loc="best", frameon=False)


def _draw(df: pd.DataFrame, xcol: str, ycol: str, xlabel: str, ylabel: str, suptitle: str, out_dir, name: str, formats):
    import matplotlib.pyplot as plt
    x, y = df[xcol].to_numpy(), df[ycol].to_numpy()
    fig, axes = plt.subplots(2, 3, figsize=(16, 10.5))
    ax = axes.flat
    # the training pool first, so that the few TEST and projected samples stay visible on top of it
    splits = [s for s in ("training pool", "projected only", "TEST") if (df["split"] == s).any()]
    _scatter_groups(ax[0], x, y, df["split"].to_numpy(), splits,
                    dict(zip(SPLIT_NAMES.values(), ("tab:blue", "tab:red", "tab:orange"))), "split")
    for a, h in zip(ax[1:4], ("phase", "medium", "lab_strain")):
        if f"{h}_label" not in df:
            a.set_visible(False)
            continue
        dark, _ = tab20_pairs(HEADS[h])
        _scatter_groups(a, x, y, df[f"{h}_label"].fillna("").to_numpy(), list(HEADS[h]), dark, TITLES[h])
    if "phase_score" in df:
        s = df["phase_score"].to_numpy()
        order = np.argsort(np.abs(s))           # the most decided samples on top
        lim = float(np.nanpercentile(np.abs(s), 98))
        sc = ax[4].scatter(x[order], y[order], s=2, c=s[order], cmap="coolwarm", vmin=-lim, vmax=lim, lw=0, rasterized=True)
        cb = fig.colorbar(sc, ax=ax[4], fraction=0.046, pad=0.02)
        cb.set_label(f"phase score (log-odds of {HEADS['phase'][-1]})", fontsize=8)
        cb.ax.tick_params(labelsize=8)
        ax[4].set_title("phase score (every sample)", fontsize=11)
    top = df["gse"].value_counts().head(N_STUDIES).index.tolist()
    cmap = plt.get_cmap("tab10")
    _scatter_groups(ax[5], x, y, df["gse"].to_numpy(), top, {g: cmap(i % 10) for i, g in enumerate(top)},
                    f"the {N_STUDIES} largest studies", other="other studies")
    for a in ax:
        a.set_xticks([]); a.set_yticks([])
        a.set_xlabel(xlabel, fontsize=9); a.set_ylabel(ylabel, fontsize=9)
    fig.suptitle(suptitle, fontsize=13)
    fig.tight_layout()
    savefig(fig, out_dir, name, formats)


def fig_atlas_umap(ctx, out_dir, formats) -> dict:
    """UMAP of the whole atlas embedding (``fig_atlas_umap``); writes the coordinates (``atlas_map.tsv``)."""
    df, var = _coords(ctx)
    df.to_csv(f"{out_dir}/{COORDS_FILE}", sep="\t", float_format="%.5g")
    _draw(df, "umap1", "umap2", "UMAP 1", "UMAP 2", f"Atlas embedding, UMAP ({len(df)} samples, {df['gse'].nunique()} studies)",
          out_dir, "fig_atlas_umap", formats)
    return {"n_samples": int(len(df)), "n_studies": int(df["gse"].nunique()), "umap_seed": UMAP_SEED}


def fig_atlas_pca(ctx, out_dir, formats) -> dict:
    """PC1 against PC2 of the whole atlas embedding (``fig_atlas_pca``); writes the coordinates (``atlas_map.tsv``)."""
    df, var = _coords(ctx)
    df.to_csv(f"{out_dir}/{COORDS_FILE}", sep="\t", float_format="%.5g")
    _draw(df, "pc1", "pc2", f"PC1 ({var[0]:.1%} of variance)", f"PC2 ({var[1]:.1%})",
          f"Atlas embedding, PC1 against PC2 ({len(df)} samples, {df['gse'].nunique()} studies)", out_dir, "fig_atlas_pca", formats)
    return {"n_samples": int(len(df)), "explained_variance": {"pc1": var[0], "pc2": var[1]}}
