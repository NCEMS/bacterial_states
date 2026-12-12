"""The `batch_clusters` panel: the genes that differ most between the LB exponential studies, grouped by how they vary
together.

Regulons share most of their targets, so a figure of regulons shows the same variation several times. Here the genes
group themselves and the databases only name the groups.

The studies and their means are those of `batch_tracking` (``pca.lab_subsets``; ``batch_tracking.study_matrix``).
Features: mean log2 expression over the studies >= ``MIN_MEAN``, no ribosomal proteins (they are the growth marker),
and not more than ``MAX_ONE_STUDY`` of their spread in one study (a gene one study lacks or induces is no shared
variation). Each feature's study means have the line against the ribosomal proteins taken off (one line for all
studies), and the ``TOP`` features with the largest SD of what is left are clustered: average linkage on 1 - r, cut at
r = 1 - ``CUT``; clusters of >= ``MIN_CLUSTER`` genes are kept. Clusters whose means correlate at |r| >= 1 -
``GROUP_CUT`` (average linkage on 1 - |r|) form one group: one process seen in several gene sets, or its mirror image.

Per cluster (`batch_clusters.tsv`; SDs of the cluster's mean log2 expression, in log2 units):
  sd_between_studies    SD of the study means around the growth line
  replicate_sd          SD of the samples around their study mean (studies with 2+ samples), around one within-study
                        line against the samples' own ribosomal mean; ``replicate_sd_raw`` without that line.
                        "Replicate" is every sample of a study and strain group, so a study's time points count
  study_sd              the between-study SD with the replicate noise that the study means carry taken off
  study_over_replicate  study_sd / replicate_sd: about 1 = the cluster differs between cultures of one study as much as
                        between studies; several-fold = a property of the study (stock, protocol, library)
  slope_between, slope_within   the two growth lines; r_growth: the cluster's study means against the ribosomal proteins
  median_length         of the cluster's features (clusters of short RNAs follow the library preparation)
No test: nearly every gene set differs between studies more than between replicates, so the table gives sizes.

Names (`batch_cluster_overlap.tsv`; ``DATABASES``: RegulonDB whole regulons and iModulons of the module table): a set
names a cluster when they share >= ``OVERLAP_MIN_GENES`` genes, the overlap is at least ``OVERLAP_CLUSTER_SHARE`` of
the cluster or ``OVERLAP_SET_SHARE`` of the set's genes among the features used, and the hypergeometric q (Benjamini-
Hochberg over every cluster x set pair of the database with >= 2 shared genes) is below ``OVERLAP_Q``. The table has
every pair with >= 2 shared genes, with ``names`` marking those that pass; a cluster without a passing set is
"unnamed" in that database. `batch_cluster_genes.tsv`: the clustered features with their cluster and group and the
values of the heat map (one column per study: the study mean after the growth line, log2 relative to the mean study);
`batch_cluster_correlations.tsv`: r of the cluster means, the matrix beside the heat map.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .batch_tracking import RIBOSOME, _bh
from .pca import lab_subsets
from .plotting import savefig

MIN_MEAN = float(np.log2(20 + 1))     # mean log2 expression of a feature over the studies
MAX_ONE_STUDY = 0.5                   # share of a feature's sum of squares that one study may hold
TOP = 400                             # features clustered: the largest SD after the growth line
CUT = 0.59                            # the tree is cut at 1 - r = CUT (r 0.41). On the LB studies of 2026-12-12 the
                                      # tree has four merges at r 0.49 and one at 0.40, none from 0.418 to 0.401
MIN_CLUSTER = 5
GROUP_CUT = 0.5                       # clusters with |r| of their means >= 1 - GROUP_CUT are one group
DATABASES = {"RegulonDB": "regulondb:", "iModulon": "imodulon:"}
OVERLAP_MIN_GENES = 3
OVERLAP_CLUSTER_SHARE = 0.2
OVERLAP_SET_SHARE = 0.5
OVERLAP_Q = 0.01
MAX_NAMES = 3                         # names per database in the figure
MAX_EXAMPLES = 3                      # genes named in a cluster's label
TABLE_FILE = "batch_clusters.tsv"


def sample_rows(ctx) -> tuple[np.ndarray, np.ndarray, list]:
    """(row of every sample of ``pca.lab_subsets``, its study index, a label of every study: strain name, study,
    samples), studies in the order of ``batch_tracking.study_means``"""
    rows, sidx, labels = [], [], []
    strain_name = ctx.column("strain_name")
    for strain, mask in lab_subsets(ctx).items():
        idx = np.where(mask)[0]
        for gse in pd.unique(ctx.gse[idx]):
            r = idx[ctx.gse[idx] == gse]
            rows.extend(r); sidx.extend([len(labels)] * len(r))
            name = (pd.Series(strain_name[r]).replace("", np.nan).mode().tolist() or [strain])[0]
            labels.append(f"{name} {gse} ({len(r)})")
    return np.asarray(rows, dtype=int), np.asarray(sidx, dtype=int), labels


def growth_residuals(S: np.ndarray, growth: np.ndarray, exclude: np.ndarray, min_mean: float = MIN_MEAN,
                     max_one_study: float = MAX_ONE_STUDY) -> tuple[np.ndarray, np.ndarray, int]:
    """``S``: studies x features (study means), ``growth``: the growth marker of every study, ``exclude``: features
    left out (boolean). Returns (the features' study means centred and with the line against ``growth`` taken off,
    features x studies; the indices of the features used; the number left out for one study's share)."""
    X = S.T - S.mean(0)[:, None]
    ss = X ** 2
    tot = ss.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        dom = np.where(tot > 0, ss.max(1) / tot, 1.0)
    ok = (S.mean(0) >= min_mean) & ~exclude & (tot > 0)
    g = growth - growth.mean()
    R = X - np.outer(X @ g / (g @ g), g)
    return R, np.where(ok & (dom <= max_one_study))[0], int((ok & (dom > max_one_study)).sum())


def gene_clusters(R: np.ndarray, idx: np.ndarray, top: int = TOP, cut: float = CUT, min_cluster: int = MIN_CLUSTER) -> dict:
    """{cluster number: feature indices}, clusters numbered from 1 by size: the ``top`` features of ``idx`` by the SD
    of their rows of ``R``, average linkage on 1 - r, cut at ``cut``, clusters of >= ``min_cluster`` kept."""
    from scipy.cluster.hierarchy import fcluster, linkage
    sel = idx[np.argsort(-R[idx].std(1, ddof=2), kind="stable")[:top]]
    if len(sel) < 3:
        return {}
    cl = fcluster(linkage(R[sel], "average", metric="correlation"), cut, "distance")
    groups = [sel[cl == c] for c in np.unique(cl)]
    groups = sorted((g for g in groups if len(g) >= min_cluster), key=lambda g: (-len(g), int(g.min())))
    return {i + 1: np.sort(g) for i, g in enumerate(groups)}


def cluster_groups(means: np.ndarray, cut: float = GROUP_CUT) -> np.ndarray:
    """Group number (from 1) of every cluster: average linkage on 1 - |r| of the cluster means (clusters x studies)"""
    from scipy.cluster.hierarchy import fcluster, linkage
    if len(means) < 2:
        return np.ones(len(means), dtype=int)
    C = np.corrcoef(means)
    d = 1 - np.abs(C[np.triu_indices(len(means), 1)])
    raw = fcluster(linkage(np.clip(d, 0, None), "average"), cut, "distance")
    first = {}
    for g in raw:                                      # numbered in the order of the clusters
        first.setdefault(g, len(first) + 1)
    return np.array([first[g] for g in raw])


def spread(y: np.ndarray, sidx: np.ndarray, growth_s: np.ndarray) -> dict:
    """The SDs of the module docstring for one value per sample ``y`` (``sidx``: study of every sample, ``growth_s``:
    the growth marker of every sample)."""
    n = np.bincount(sidx)
    ym, gm = np.bincount(sidx, y) / n, np.bincount(sidx, growth_s) / n
    g = gm - gm.mean()
    slope_b = (ym - ym.mean()) @ g / (g @ g)
    between = float(np.sqrt((((ym - ym.mean()) - slope_b * g) ** 2).sum() / max(len(ym) - 2, 1)))
    out = {"sd_between_studies": between, "replicate_sd_raw": np.nan, "replicate_sd": np.nan, "study_sd": np.nan,
           "study_over_replicate": np.nan, "slope_between": float(slope_b), "slope_within": np.nan,
           "r_growth": float(np.corrcoef(ym, gm)[0, 1])}
    rep = n[sidx] >= 2
    dfw = int(rep.sum() - (n >= 2).sum())
    if dfw >= 3:
        yw, gw = (y - ym[sidx])[rep], (growth_s - gm[sidx])[rep]
        slope_w = yw @ gw / (gw @ gw) if (gw @ gw) > 0 else 0.0
        within = float(np.sqrt(((yw - slope_w * gw) ** 2).sum() / (dfw - 1)))
        study = float(np.sqrt(max(between ** 2 - within ** 2 * np.mean(1 / n), 0.0)))
        out.update(replicate_sd_raw=float(np.sqrt((yw ** 2).sum() / dfw)), replicate_sd=within, study_sd=study,
                   study_over_replicate=study / within if within > 0 else np.nan, slope_within=float(slope_w))
    return out


def database_sets(modules, gene_names, used: np.ndarray, databases: dict = DATABASES) -> dict:
    """{database: {set name: feature indices among ``used``}} from the module table; RegulonDB as whole regulons"""
    from ..modules import read_module_table, whole_regulons
    raw = read_module_table(modules) if not isinstance(modules, pd.DataFrame) else modules
    sym = pd.Index([str(g) for g in gene_names])
    inside = np.zeros(len(sym), dtype=bool)
    inside[used] = True
    out = {}
    for db, prefix in databases.items():
        t = whole_regulons(raw) if prefix == "regulondb:" else raw
        t = t[t["term"].astype(str).str.startswith(prefix)]
        sets = {}
        for term, name, genes in zip(t["term"], t["name"], t["genes"]):
            cols = np.where(sym.isin(str(genes).split(",")) & inside)[0]
            if len(cols):
                sets[str(name) if str(name) else str(term).split(":", 1)[1]] = cols
        out[db] = sets
    return out


def overlaps(clusters: dict, sets: dict, n_universe: int, min_genes: int = OVERLAP_MIN_GENES,
             cluster_share: float = OVERLAP_CLUSTER_SHARE, set_share: float = OVERLAP_SET_SHARE,
             q_max: float = OVERLAP_Q) -> pd.DataFrame:
    """Every cluster x set pair of one database with >= 2 shared genes: cluster, set, shared, cluster_genes, set_genes,
    share_of_cluster, share_of_set, p (hypergeometric, ``n_universe`` features), q (Benjamini-Hochberg over the pairs)
    and ``names`` (the rule of the module docstring). Sorted by cluster, then p."""
    from scipy.stats import hypergeom
    rows = []
    for c, cols in clusters.items():
        cs = set(int(i) for i in cols)
        for name, scols in sets.items():
            k = len(cs.intersection(int(i) for i in scols))
            if k >= 2:
                rows.append({"cluster": c, "set": name, "shared": k, "cluster_genes": len(cs), "set_genes": len(scols),
                             "share_of_cluster": k / len(cs), "share_of_set": k / len(scols),
                             "p": float(hypergeom.sf(k - 1, n_universe, len(scols), len(cs)))})
    t = pd.DataFrame(rows, columns=["cluster", "set", "shared", "cluster_genes", "set_genes", "share_of_cluster",
                                    "share_of_set", "p"])
    t["q"] = _bh(t["p"].to_numpy()) if len(t) else []
    t["names"] = ((t["shared"] >= min_genes) & (t["q"] < q_max)
                  & ((t["share_of_cluster"] >= cluster_share) | (t["share_of_set"] >= set_share)))
    return t.sort_values(["cluster", "p"], kind="stable").reset_index(drop=True)


def cluster_names(ov: pd.DataFrame, cluster: int, k: int = MAX_NAMES) -> list:
    """The sets that name ``cluster`` in an ``overlaps`` table, most significant first: "name shared/cluster genes" """
    t = ov[(ov["cluster"] == cluster) & ov["names"]].head(k)
    return [f"{r.set} {r.shared}/{r.cluster_genes}" for r in t.itertuples()]


Y_GENE = r"^y[a-z]{2}[A-Z]\d*$"         # a gene without a name of its own
NAMED_FEATURE = r"^[A-Za-z]+_b\d{4}_"   # a feature id of an annotated gene (locus tag); Rfam hits have none


def example_genes(R: np.ndarray, cols: np.ndarray, feature, sym, k: int = MAX_EXAMPLES) -> np.ndarray:
    """The ``k`` features of a cluster to show by name: those that differ most between the studies (SD of their rows
    of ``R``), annotated genes with a name of their own first (no y-genes, no Rfam hits); the others only where the
    cluster has fewer than ``k`` of those."""
    import re
    order = cols[np.argsort(-R[cols].std(1), kind="stable")]
    known = np.array([bool(re.match(NAMED_FEATURE, str(feature[i]))) and not re.match(Y_GENE, str(sym[i])) for i in order],
                     dtype=bool)
    return np.concatenate([order[known], order[~known]])[:k]


def plot_batch_clusters(R, clusters, groups, labels, study_labels, out_dir, formats, Cm, name="fig_batch_clusters"):
    """The heat map (features by cluster and group x studies, both ordered by average linkage) with the correlation
    of the cluster means beside it."""
    import matplotlib.pyplot as plt
    from scipy.cluster.hierarchy import leaves_list, linkage
    order = [c for g in sorted(set(groups.values())) for c in clusters if groups[c] == g]
    inner = lambda cols: cols[leaves_list(linkage(R[cols], "average", metric="correlation"))] if len(cols) > 2 else cols
    rows = np.concatenate([inner(clusters[c]) for c in order])
    st = leaves_list(linkage(R[rows].T, "average", metric="correlation")) if R.shape[1] > 2 else np.arange(R.shape[1])
    lim = float(np.ceil(np.percentile(np.abs(R[rows]), 98)))
    fig = plt.figure(figsize=(21, max(8.0, 0.034 * len(rows) + 3.5)))
    gs = fig.add_gridspec(1, 3, width_ratios=[2.0, 1.9, 1.1], wspace=0.05)      # the middle column holds the labels
    ax = fig.add_subplot(gs[0])
    im = ax.imshow(R[rows][:, st], aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest")
    pos, last = 0, None
    for c in order:
        k = len(clusters[c])
        ax.axhline(pos - 0.5, color="black", lw=1.6 if groups[c] != last and pos else 0.5)
        ax.text(len(st) + 0.4, pos + k / 2 - 0.5, labels[c], va="center", fontsize=7.5)
        pos, last = pos + k, groups[c]
    ax.set_xticks(range(len(st)))
    ax.set_xticklabels([study_labels[i] for i in st], rotation=90, fontsize=6.5)
    ax.set_yticks([])
    ax.set_title(f"{len(rows)} genes in {len(order)} clusters (heavy lines: groups of clusters that vary together)\n"
                 "study means after the line against the ribosomal proteins", fontsize=10)
    cb = fig.colorbar(im, ax=ax, shrink=0.25, location="left", pad=0.04)
    cb.set_label("log2, relative to the mean study", fontsize=9)
    cb.ax.tick_params(labelsize=8, width=0.8, length=3)
    ax.tick_params(axis="x", width=0.8, length=3)
    ax2 = fig.add_subplot(gs[2])
    o = [list(clusters).index(c) for c in order]
    im2 = ax2.imshow(Cm[np.ix_(o, o)], cmap="PuOr_r", vmin=-1, vmax=1)
    ticks = [f"G{groups[c]} c{c}" for c in order]
    ax2.set_xticks(range(len(order))); ax2.set_xticklabels(ticks, rotation=90, fontsize=7)
    ax2.set_yticks(range(len(order))); ax2.set_yticklabels(ticks, fontsize=7)
    ax2.set_title("correlation of the cluster means\nacross the studies", fontsize=10)
    cb2 = fig.colorbar(im2, ax=ax2, shrink=0.35, location="bottom", pad=0.12)
    cb2.set_label("r", fontsize=9)
    cb2.ax.tick_params(labelsize=8, width=0.8, length=3)
    ax2.tick_params(width=0.8, length=3)
    savefig(fig, out_dir, name, formats)


def fig_batch_clusters(ctx, out_dir, formats, modules=None) -> dict:
    """Writes `fig_batch_clusters`, `batch_clusters.tsv`, `batch_cluster_genes.tsv`, `batch_cluster_correlations.tsv`
    and, with the module table (``modules``), `batch_cluster_overlap.tsv` and the clusters' names."""
    rows, sidx, study_labels = sample_rows(ctx)
    if len(study_labels) < 6:
        return {"skipped": f"{len(study_labels)} studies in the lab-strain subsets"}
    L = np.asarray(ctx.logx[rows], dtype=float)
    n = np.bincount(sidx)
    S = np.stack([L[sidx == k].mean(0) for k in range(len(n))])               # studies x features
    sym = np.asarray([str(g) for g in ctx.gene_names], dtype=object)
    rib = pd.Series(sym).str.match(RIBOSOME).to_numpy()
    growth_s = L[:, rib].mean(1)
    growth = np.bincount(sidx, growth_s) / n
    R, idx, n_one = growth_residuals(S, growth, rib)
    clusters = gene_clusters(R, idx)
    if not clusters:
        return {"skipped": "no cluster of the between-study variation"}
    means = np.array([R[cols].mean(0) for cols in clusters.values()])
    groups = dict(zip(clusters, cluster_groups(means).tolist()))
    Cm = np.corrcoef(means) if len(means) > 1 else np.ones((1, 1))
    lengths = np.asarray(ctx.data.fs.lengths, dtype=float) if len(ctx.data.fs.lengths) == len(sym) else None
    ov = {}
    if modules:
        ov = {db: overlaps(clusters, sets, len(idx)).assign(database=db)
              for db, sets in database_sets(modules, sym, idx).items()}
        pd.concat(ov.values(), ignore_index=True)[["database", "cluster", "set", "shared", "cluster_genes", "set_genes",
                                                   "share_of_cluster", "share_of_set", "p", "q", "names"]] \
            .to_csv(f"{out_dir}/batch_cluster_overlap.tsv", sep="\t", index=False, float_format="%.4g")
    table, labels = [], {}
    feature = np.asarray(ctx.data.fs.ids, dtype=object)
    for c, cols in clusters.items():
        names = {db: cluster_names(o, c) for db, o in ov.items()}
        m = R[cols].mean(0)
        row = {"cluster": c, "group": f"G{groups[c]}", "genes": len(cols),
               **{db: "; ".join(v) for db, v in names.items()}, **spread(L[:, cols].mean(1), sidx, growth_s),
               "median_length": float(np.median(lengths[cols])) if lengths is not None else np.nan,
               "largest_study_share": float((m ** 2).max() / (m ** 2).sum()),
               "gene_list": ",".join(sorted(sym[cols]))}
        table.append(row)
        top = [str(x) for x in sym[example_genes(R, cols, feature, sym)]]
        first = ", ".join(top[:-1]) + (f", and {top[-1]}" if len(top) > 2 else f" and {top[-1]}" if len(top) > 1 else top[0])
        # every naming set with the number of its genes that are in the cluster: "FliA (40)"
        count = lambda n: "{} ({})".format(n.rsplit(" ", 1)[0], n.rsplit(" ", 1)[1].split("/")[0])
        named = "   ".join(f"{db}: {', '.join(count(n) for n in v) if v else 'unnamed'}" for db, v in names.items())
        # two lines where the cluster is tall enough for them
        labels[c] = (f"G{groups[c]} c{c}: {len(cols)} genes, including {first}"
                     + (f"{chr(10) if len(cols) >= 10 else '   '}{named}" if named else ""))
    table = pd.DataFrame(table)
    table.to_csv(f"{out_dir}/{TABLE_FILE}", sep="\t", index=False, float_format="%.4g")
    keys = [f"G{groups[c]}:c{c}" for c in clusters]
    pd.DataFrame(Cm, index=keys, columns=keys).to_csv(f"{out_dir}/batch_cluster_correlations.tsv", sep="\t", float_format="%.3f")
    member = {int(i): c for c, cols in clusters.items() for i in cols}
    genes = pd.DataFrame({"feature": feature[list(member)], "gene": sym[list(member)], "cluster": list(member.values()),
                          "group": [f"G{groups[c]}" for c in member.values()],
                          "sd_after_growth": R[list(member)].std(1, ddof=2)})
    # ... with the values of the heat map: one column per study
    values = pd.DataFrame(R[list(member)], columns=study_labels)
    pd.concat([genes, values], axis=1).sort_values(["group", "cluster", "gene"]) \
        .to_csv(f"{out_dir}/batch_cluster_genes.tsv", sep="\t", index=False, float_format="%.4f")
    plot_batch_clusters(R, clusters, groups, labels, study_labels, out_dir, formats, Cm)
    X = S.T - S.mean(0)[:, None]
    out = {"n_studies": int(len(n)), "n_samples": int(len(rows)), "features_used": int(len(idx)),
           "left_out_one_study": n_one, "clustered": int(min(TOP, len(idx))),
           "clusters": int(len(clusters)), "genes_in_clusters": int(sum(len(v) for v in clusters.values())),
           "groups": int(len(set(groups.values()))),
           "growth_share": float(1 - (R[idx] ** 2).sum() / (X[idx] ** 2).sum()),
           "study_over_replicate": {f"c{r.cluster}": None if pd.isna(r.study_over_replicate) else float(r.study_over_replicate)
                                    for r in table.itertuples()}}
    for db in ov:
        out[f"named_{db}"] = int((table[db] != "").sum())
    return out
