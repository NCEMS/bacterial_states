"""How alike are the single carbon sources? The choice of the compounds the axis of this example is fitted on rests
on it.

Every compound a study states (the quote behind the `carbon_source` label in metadata_v2_evidence.tsv, read with the
keywords of COMPOUNDS) is set against the glucose cultures of the same study: exponential cultures in defined minimal
medium, untreated, wild-type or reference genotype, standard RNA-seq, as the axis is fitted (a mutant among the glucose
cultures changes the difference more than the carbon source does). A contrast needs two or more cultures on each side. Two
profiles are made for every contrast:

  embedding    mean of the compound's samples minus mean of the study's glucose samples, in the embedding columns
               divided by their SD over the atlas; one per seed of the bundle
  expression   the same difference in log2(counts per million + 1) of the mRNA features with at least MIN_CPM counts
               per million in the samples of the contrast (the data alone, no model)

Written to the folder of the example's outputs (prefix colinearity_):

  colinearity_contrasts.tsv              every contrast: compound, class, study, samples on both sides, its cosine with
                                         the two fitted axes (mean over the seeds), and its length in the embedding
  colinearity_embedding.tsv / _expression.tsv   compound x compound: cosine of the embedding differences (mean over the
                                         seeds), correlation of the expression differences; the mean over pairs of
                                         contrasts from different studies (two contrasts of one study share its
                                         glucose cultures), empty where there is no such pair
  colinearity_by_contrast_embedding.tsv / _expression.tsv   the same between single contrasts
  colinearity_fig_compounds, colinearity_fig_contrasts      heat maps of the two (left: embedding, right: expression),
                                         the rows ordered by similarity (average-linkage clustering of the mean of the
                                         two matrices, leaves in the best order) and labelled in the colour of their
                                         group (fitted as poor = carbon_common.CORE_POOR, or only scored); colinearity_groups.tsv lists them
  colinearity_summary.json               mean similarity within and between the classes, and of every class with the axes

    python scripts/carbon_colinearity.py --data ../../atlas_data --models ../../outputs/models --atlas atlas"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from carbon_common import CLASS_NAME, CORE_POOR, compounds

MIN_CPM, MIN_SAMPLES = 5.0, 2


def unit(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.where(n == 0, 1.0, n)


def by_similarity(*matrices):
    """The order of the rows that puts alike rows side by side: average-linkage clustering of 1 - the mean of the
    similarity matrices given (the embedding and the expression one; a missing value counts as the matrix's mean), with
    the leaves ordered so that neighbours are as alike as the tree allows."""
    from scipy.cluster.hierarchy import leaves_list, linkage, optimal_leaf_ordering
    from scipy.spatial.distance import squareform
    S = np.mean([np.where(np.isnan(M), np.nanmean(M), M) for M in matrices], axis=0)
    D = 1.0 - (S + S.T) / 2
    np.fill_diagonal(D, 0.0)
    d = squareform(np.clip(D, 0, None), checks=False)
    return list(leaves_list(optimal_leaf_ordering(linkage(d, "average"), d)))


GROUP_COLOUR = {"fitted as poor": "#d62728", "only scored": "0.25"}


def group_of(compound: str) -> str:
    return "fitted as poor" if compound in CORE_POOR else "only scored"


def heat(ax, M, labels, groups, title, vmin=-1, vmax=1):
    import matplotlib
    cmap = matplotlib.colormaps["RdBu_r"].copy()
    cmap.set_bad("0.85")
    im = ax.imshow(np.ma.masked_invalid(M), vmin=vmin, vmax=vmax, cmap=cmap)
    ax.set_xticks(range(len(labels)), labels, rotation=90, fontsize=7)
    ax.set_yticks(range(len(labels)), labels, fontsize=7)
    for tick, g in list(zip(ax.get_xticklabels(), groups)) + list(zip(ax.get_yticklabels(), groups)):
        tick.set_color(GROUP_COLOUR[g])               # the group of this example: glycerol, poor, near glucose
    if len(labels) <= 20:
        for i in range(len(labels)):
            for j in range(len(labels)):
                if np.isnan(M[i, j]):
                    continue
                ax.text(j, i, f"{M[i, j]:.1f}".replace("0.", ".").replace("-.", "-."), ha="center", va="center", fontsize=5.5,
                        color="w" if abs(M[i, j]) > 0.6 else "k")
    ax.set_title(title, fontsize=10)
    return im


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True); ap.add_argument("--models", required=True); ap.add_argument("--atlas", default="atlas")
    a = ap.parse_args()
    D, M, OUT = Path(a.data), Path(a.models), Path(a.atlas)
    from ecoli_atlas.axes import load_embedding
    from ecoli_atlas.drivers import read_axis

    meta = pd.read_csv(D / "metadata_v2.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("GSM")
    ev = pd.read_csv(D / "metadata_v2_evidence.tsv", sep="\t", dtype=str, keep_default_na=False)
    emb, _, _ = load_embedding(M)
    keep = ((meta["medium_class"] == "defined_minimal") & meta["growth_phase"].isin(["early_exponential", "mid_exponential"])
            & (meta["treated"] == "false") & (meta["standard_rnaseq"] == "true") & meta["genotype_class"].isin(["wild_type", "reference"])
            & meta.index.isin(emb.index))
    m = meta[keep & meta["carbon_source"].isin(["glucose", *CLASS_NAME])].copy()
    m["compound"] = compounds(m, ev)
    unnamed = m[m["compound"] == ""]
    if len(unnamed):
        print(f"{len(unnamed)} samples whose compound is not read from the record: " + "; ".join(sorted(set(unnamed["GSE"]))), file=sys.stderr)

    contrasts = []                                              # (compound, class, study, compound samples, glucose samples)
    for g, d in m[m["compound"] != ""].groupby("GSE", sort=True):
        glc = list(d.index[d["compound"] == "glucose"])
        for (cls, comp), x in d[d["compound"] != "glucose"].groupby(["carbon_source", "compound"]):
            if len(glc) >= MIN_SAMPLES and len(x) >= MIN_SAMPLES:
                contrasts.append((comp, cls, g, list(x.index), glc))
    if len(contrasts) < 3:
        raise SystemExit("fewer than three contrasts with glucose cultures in the same study")
    contrasts.sort(key=lambda c: (c[0], c[2]))                    # the tables by compound and study; the figures by similarity
    labels = [f"{c[0]} · {c[2]}" for c in contrasts]

    # --- embedding: one difference per contrast and seed; the axes fitted on every seed's own embedding are the bundle's
    seeds = sorted((d for d in M.glob("seed_*") if (d / "embedding.tsv").exists()), key=lambda d: int(d.name.split("_")[1])) or [M]
    cos_seed, len_seed, axis_cos = [], [], {n: [] for n in ("quality",)}
    axes = {n: read_axis(OUT / f"axis_{n}_summary.json", emb) for n in axis_cos if (OUT / f"axis_{n}_summary.json").exists()}
    for sd in seeds:
        e = pd.read_csv(sd / "embedding.tsv", sep="\t", index_col=0)
        e.index = e.index.astype(str)
        Z = e / e.std(0)
        V = np.array([Z.loc[c[3]].mean(0).to_numpy() - Z.loc[c[4]].mean(0).to_numpy() for c in contrasts])
        cos_seed.append(unit(V) @ unit(V).T)
        len_seed.append(np.linalg.norm(V, axis=1))
    if axes:                                                    # the axes are those of the bundle's own embedding
        Z = emb / emb.std(0)
        V = np.array([Z.loc[c[3]].mean(0).to_numpy() - Z.loc[c[4]].mean(0).to_numpy() for c in contrasts])
        for n, ax in axes.items():
            w = np.asarray(ax["weights"]) / np.asarray(ax["sd"]) * emb.std(0).to_numpy()      # the direction in the columns of Z
            axis_cos[n] = unit(V) @ unit(w)
    E_emb = np.mean(cos_seed, axis=0)

    # --- expression: log2(cpm + 1) of the mRNA features, read for the samples of the contrasts only
    need = sorted({s for c in contrasts for s in c[3] + c[4]})
    head = pd.read_csv(D / "atlas_v2_counts.tsv", sep="\t", nrows=0).columns
    counts = pd.read_csv(D / "atlas_v2_counts.tsv", sep="\t", index_col=0, usecols=[head[0]] + [c for c in head if c in set(need)])
    counts = counts[counts.index.str.startswith("CDS_")]
    cpm = counts / counts.sum(0) * 1e6
    logx = np.log2(cpm + 1)
    X = []
    for c in contrasts:
        d = logx[c[3]].mean(1) - logx[c[4]].mean(1)
        X.append(d.where(cpm[c[3] + c[4]].mean(1) >= MIN_CPM))
    X = pd.DataFrame(X, index=labels)
    E_expr = X.T.corr().to_numpy()

    table = pd.DataFrame({"contrast": labels, "compound": [c[0] for c in contrasts], "class": [CLASS_NAME[c[1]] for c in contrasts], "group": [group_of(c[0]) for c in contrasts],
                          "study": [c[2] for c in contrasts], "n_compound": [len(c[3]) for c in contrasts], "n_glucose": [len(c[4]) for c in contrasts],
                          "embedding_length": np.mean(len_seed, axis=0)})
    for n in axes:
        table[f"cosine_with_{n}_axis"] = axis_cos[n]
    table.to_csv(OUT / "colinearity_contrasts.tsv", sep="\t", index=False, float_format="%.3f")
    pd.DataFrame(E_emb, index=labels, columns=labels).to_csv(OUT / "colinearity_by_contrast_embedding.tsv", sep="\t", float_format="%.3f")
    pd.DataFrame(E_expr, index=labels, columns=labels).to_csv(OUT / "colinearity_by_contrast_expression.tsv", sep="\t", float_format="%.3f")

    # --- compounds: the mean of a compound's contrasts over its studies (unit length each, so that every study counts the same)
    comp = list(dict.fromkeys(c[0] for c in contrasts))
    cls_of = {c[0]: c[1] for c in contrasts}
    rows = {k: [i for i, c in enumerate(contrasts) if c[0] == k] for k in comp}
    # two contrasts of one study share its glucose cultures, which alone makes them alike: only pairs of contrasts from
    # different studies count (NaN where two compounds are never in different studies)
    study_of = np.array([c[2] for c in contrasts])

    def between(E):
        C = np.full((len(comp), len(comp)), np.nan)
        for i, p in enumerate(comp):
            for j, q in enumerate(comp):
                block = E[np.ix_(rows[p], rows[q])]
                ok = study_of[rows[p]][:, None] != study_of[rows[q]][None, :]
                if ok.any():
                    C[i, j] = block[ok].mean()
        return C
    C_emb, C_expr = between(E_emb), between(E_expr)
    clabels = [f"{k} ({len(rows[k])})" for k in comp]
    pd.DataFrame(C_emb, index=comp, columns=comp).to_csv(OUT / "colinearity_embedding.tsv", sep="\t", float_format="%.3f")
    pd.DataFrame(C_expr, index=comp, columns=comp).to_csv(OUT / "colinearity_expression.tsv", sep="\t", float_format="%.3f")

    # --- summary: within and between the classes (between contrasts of different studies only), and each class with the axes
    cls = np.array([c[1] for c in contrasts]); study = np.array([c[2] for c in contrasts])
    other_study = study[:, None] != study[None, :]
    summary = {"contrasts": len(contrasts), "compounds": len(comp), "studies": int(len(set(study))), "seeds": len(seeds), "between_studies_only": True}
    for name, E in (("embedding_cosine", E_emb), ("expression_correlation", E_expr)):
        s = {}
        for i, p in enumerate(CLASS_NAME):
            for q in list(CLASS_NAME)[i:]:
                pick = (cls[:, None] == p) & (cls[None, :] == q) & other_study
                if pick.any():
                    s[f"{CLASS_NAME[p]} ~ {CLASS_NAME[q]}"] = {"mean": float(E[pick].mean()), "pairs": int(pick.sum() // (2 if p == q else 1))}
        summary[name] = s
    summary["cosine_with_axes"] = {CLASS_NAME[p]: {n: float(np.mean(axis_cos[n][cls == p])) for n in axes} for p in CLASS_NAME if (cls == p).any()}
    (OUT / "colinearity_summary.json").write_text(json.dumps(summary, indent=1))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for stem, (Ea, Eb, labs, groups, size) in {"colinearity_fig_compounds": (C_emb, C_expr, clabels, [group_of(k) for k in comp], 5.6),
                                               "colinearity_fig_contrasts": (E_emb, E_expr, labels, [group_of(c[0]) for c in contrasts], 8.5)}.items():
        o = by_similarity(Ea, Eb)                     # one order for both panels
        Ea, Eb, labs, groups = Ea[np.ix_(o, o)], Eb[np.ix_(o, o)], [labs[i] for i in o], [groups[i] for i in o]
        fig, axs = plt.subplots(1, 2, figsize=(2 * size + 1.2, size + 0.9))
        heat(axs[0], Ea, labs, groups, "embedding: cosine of the differences from glucose")
        im = heat(axs[1], Eb, labs, groups, "expression: correlation of the log2 changes from glucose")
        axs[1].set_yticklabels([])                  # the rows are those of the left panel
        fig.colorbar(im, ax=axs, shrink=0.6, pad=0.02)
        from matplotlib.lines import Line2D
        fig.legend(handles=[Line2D([], [], marker="s", ls="", color=c, label=g) for g, c in GROUP_COLOUR.items()],
                   loc="upper center", bbox_to_anchor=(0.45, 0.94), ncol=3, frameon=False, fontsize=9,
                   title="rows ordered by similarity; label colour: what the compound is in this example")
        fig.suptitle("Carbon sources against the glucose cultures of their own study" + (" (compound: number of studies; pairs of different studies only, grey: none)"
                     if "compounds" in stem else " (one row per compound and study)"), fontsize=11)
        for ext in ("pdf", "png"):
            fig.savefig(OUT / f"{stem}.{ext}", dpi=170, bbox_inches="tight")
        plt.close(fig)
    pd.Series({k: group_of(k) for k in comp}).rename("group").rename_axis("compound").to_csv(OUT / "colinearity_groups.tsv", sep="\t")
    print(json.dumps(summary, indent=1), file=sys.stderr)
    print(table.to_string(index=False, float_format="%.2f"), file=sys.stderr)
