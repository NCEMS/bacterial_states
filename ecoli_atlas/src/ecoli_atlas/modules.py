"""Curated gene modules (regulons, iModulons, pathways) scored with the attributions of `ecoli_atlas drivers`.

Module tables have the columns of the gene-set tables of ``gsea`` (``term``, ``namespace``, ``name``, ``genes`` as
comma-separated gene symbols or locus tags), so one table serves both `drivers --modules` and `--gsea --gene-sets`.
``build_module_table`` makes one from the sources that `ecoli_atlas download modules` fetches (``download.MODULE_SOURCES``):

  regulondb:<regulator>+ / -   RegulonDB regulon (gene-level TRN of SBRG/precise1k) split by the direction of the
                               regulation: the genes a regulator activates (``+``, "(activated)") and those it represses
                               (``-``, "(repressed)"); links of unknown or dual effect are left out (sigma factors: activated).
                               ``category`` marks a regulator with known effects in one direction only: "activator
                               only", "repressor only" or "sigma factor" (empty when it has sets in both directions)
  imodulon:<name>              PRECISE-1K iModulon: the ``imodulon_size`` genes with the largest |weight|
  kegg:<pathway or module>     KEGG pathway or module of E. coli K-12 (global overview maps left out)

Any other table of the same columns works too (an EcoCyc export, a lab's own gene lists).

Scoring (``score_modules``). A module's ``net`` is the sum of its members' attributions, averaged over the seeds and
the high-class studies: its part of the score gap between the two classes (the attributions of a sample add up to its
score minus the baseline's). It is compared with random modules of the same size that respect co-transcription: a
null draw is a random order of the expression units, whose genes are taken in that order up to the module's size
(one draw gives a null value for every size). ``z_net`` and the two-sided empirical ``p_net`` follow; ``fdr_net`` is
Benjamini-Hochberg within a source (``source_of``: regulondb, imodulon, kegg_pathway, kegg_module and, with the GO
terms, go_biological_process, go_molecular_function, go_cellular_component: KEGG's two kinds of sets and the three
GO ontologies are ranked, tested and drawn apart). The null is a little anti-conservative (genes correlate beyond units) and
heavy-tailed (a few genes carry large attributions): read ``z_net`` with ``boot_in_top`` (the share of study draws in
which the module stays among the top modules of its source) rather than ``fdr_net`` alone.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

MODULES_FILE = "modules.tsv"
RESULT_COLUMNS = ["term", "source", "namespace", "name", "size", "weighted", "net", "share_gap", "gross", "coherence", "z_net", "p_net",
                  "fdr_net", "seeds_same_sign", "boot_same_sign", "boot_in_top", "joint_lo", "joint_hi", "joint_same_sign",
                  "joint_in_top", "z_lo", "z_hi", "top_study", "top_study_share", "mean_log2fc", "frac_same_dir", "lead_genes"]


# ------------------------------------------------------------------------------------------------------- building

def _feature_maps(features: pd.DataFrame) -> tuple[dict, dict]:
    """locus tag -> symbol and lower-case symbol -> symbol, from a counting feature table (Symbol, Locus_Tag)."""
    sym = features["Symbol"].astype(str)
    lt = features["Locus_Tag"].astype(str) if "Locus_Tag" in features.columns else pd.Series("", index=features.index)
    by_locus = {l: s for l, s in zip(lt, sym) if l and s}
    return by_locus, {s.lower(): s for s in sym if s}


def kegg_categories(kegg_dir) -> dict:
    """KEGG classes from the BRITE hierarchies ``brite_pathways.keg`` (br08901) and ``brite_modules.keg`` (ko00002):
    map number ("00010") or module ("M00001") -> (class A, class B), e.g. ("Metabolism", "Carbohydrate metabolism").
    Empty when the files are absent (a module table built before they were downloaded)."""
    out = {}
    for fname, leaf in (("brite_pathways.keg", "C"), ("brite_modules.keg", "D")):
        path = Path(kegg_dir) / fname
        if not path.exists():
            continue
        a = b = ""
        for line in open(path, encoding="utf-8"):
            tag, rest = line[:1], line[1:].strip()
            if tag == "A":
                a, b = re.sub(r"<[^>]+>", "", rest), ""
            elif tag == "B":
                b = rest
            elif tag == leaf and rest:
                out[rest.split()[0]] = (a, b)
    return out


def build_module_table(source_dir, features: pd.DataFrame, sources=("precise1k", "kegg")) -> tuple[pd.DataFrame, dict]:
    """The module table (term, namespace, name, n_genes, genes as symbols) from the files that
    ``download.download_module_sources`` wrote under ``source_dir``; members are mapped to the symbols of the counting
    feature table by locus tag (b-number), else by symbol. Returns (table, per source: modules, listed members, matched)."""
    src = Path(source_dir)
    by_locus, by_sym = _feature_maps(features)
    rows, stats = [], defaultdict(lambda: [0, 0, 0])

    def add(source, namespace, term, name, members, category="", negative=(), weights=None):
        listed = list(dict.fromkeys(m for m in members if m))
        symbol = {m: (by_locus.get(m) or by_sym.get(m.lower())) for m in listed}
        genes = list(dict.fromkeys(g for g in symbol.values() if g))
        neg = list(dict.fromkeys(g for g in (by_locus.get(m) or by_sym.get(m.lower()) for m in negative if m) if g in genes))
        w = {}
        for m in listed:                                 # the weight of a gene: that of its first listed member
            if weights is not None and symbol[m] and symbol[m] not in w:
                w[symbol[m]] = float(weights[m])
        st = stats[source]
        st[0] += 1; st[1] += len(listed); st[2] += len(genes)
        if genes:
            rows.append({"term": term, "namespace": namespace, "name": name, "category": category, "n_genes": len(genes),
                         "genes": ",".join(genes), "genes_negative": ",".join(neg),
                         "gene_weights": ",".join(f"{w[g]:.4g}" for g in genes) if w else ""})

    if "precise1k" in sources:
        trn = pd.read_csv(src / "precise1k" / "TRN.csv")
        trn = trn[trn["source"].isin(["RegulonDB_TF", "RegulonDB_sigma"])]
        for reg, sub in trn.groupby("regulator"):
            # one set per direction of the regulation: the genes the regulator activates and those it represses; links
            # of unknown or dual effect ("?") are left out, and no set holds a whole regulon of mixed directions
            kind = "sigma_regulon" if (sub["source"] == "RegulonDB_sigma").all() else "tf_regulon"
            ids = [b if isinstance(b, str) and b else g for b, g in zip(sub["gene_id"], sub["gene_name"])]
            eff = sub["effect"].fillna("?").to_numpy()
            both = "+" in eff and "-" in eff
            for e, tag, only in (("+", "activated", "activator only"), ("-", "repressed", "repressor only")):
                part = [i for i, x in zip(ids, eff) if x == e]
                if part:                                 # category: empty for a regulator with sets in both directions
                    cat = "sigma factor" if kind == "sigma_regulon" else ("" if both else only)
                    add("regulondb", f"regulondb_{kind}_{tag}", f"regulondb:{reg}{e}", f"{reg} ({tag})", part, cat)
        M = pd.read_csv(src / "precise1k" / "M.csv", index_col=0)
        tab = pd.read_csv(src / "precise1k" / "imodulon_table.csv", index_col=0)
        for im in M.columns:
            if im not in tab.index or not int(tab.loc[im, "imodulon_size"] or 0):
                continue
            top = M[im].abs().sort_values(ascending=False).index[: int(tab.loc[im, "imodulon_size"])]
            cat = tab.loc[im, "system_category"]
            add("imodulon", f"imodulon_{str(cat).lower().replace(' ', '_') if isinstance(cat, str) else 'other'}",
                f"imodulon:{im}", im, [str(b) for b in top], negative=[str(b) for b in top if M.loc[b, im] < 0],
                weights={str(b): M.loc[b, im] for b in top})
    if "kegg" in sources:
        kd = src / "kegg"
        category = kegg_categories(kd)
        names = {}
        for fname in ("list_pathway_eco.txt", "list_module.txt"):
            for line in open(kd / fname, encoding="utf-8"):
                k, _, v = line.rstrip("\n").partition("\t")
                names[k.split(":")[-1]] = v.replace(" - Escherichia coli K-12 MG1655", "")
        for fname, kind in (("link_pathway_eco.txt", "pathway"), ("link_module_eco.txt", "module")):
            sets = defaultdict(list)
            for line in open(kd / fname, encoding="utf-8"):
                g, _, p = line.rstrip("\n").partition("\t")
                sets[p.split(":")[-1]].append(g.split(":")[-1])
            for p, gs in sets.items():
                if kind == "pathway" and re.match(r"eco01[12]\d\d", p):
                    continue                                   # global and overview maps
                key = p[3:] if kind == "pathway" else p.split("_")[-1]          # eco00010 -> 00010, eco_M00001 -> M00001
                add("kegg", f"kegg_{kind}", f"kegg:{p}", names.get(p, names.get(p.replace("eco_", ""), p)), gs,
                    category.get(key, ("", ""))[1])
    # genes_negative: the members of an iModulon with a negative gene weight (they go down when its activity goes up);
    # gene_weights: the iModulon's weight of every gene of `genes`, in that order (signed; empty for the other sources)
    table = pd.DataFrame(rows, columns=["term", "namespace", "name", "category", "n_genes", "genes", "genes_negative", "gene_weights"])
    return table, {k: {"modules": v[0], "members_listed": v[1], "members_matched": v[2]} for k, v in stats.items()}


def write_module_table(table: pd.DataFrame, path, header_lines=()) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        for line in header_lines:
            fh.write(f"# {line}\n")
        table.to_csv(fh, sep="\t", index=False, quoting=csv.QUOTE_MINIMAL)


def read_module_table(path) -> pd.DataFrame:
    """A module table (or any gene-set table: term, [namespace], [name], genes)."""
    t = pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False)
    missing = {"term", "genes"} - set(t.columns)
    if missing:
        raise ValueError(f"{path}: module table lacks the column(s) {sorted(missing)}")
    for col in ("namespace", "name"):
        if col not in t.columns:
            t[col] = "modules" if col == "namespace" else t["term"]
    return t


GO_NAMESPACES = ("biological_process", "molecular_function", "cellular_component")
SPLIT_SOURCES = ("kegg_pathway", "kegg_module")


def source_of(namespace) -> str:
    """The group a module is ranked, tested and drawn with, from its namespace: the database (the part before the
    first ``_``: regulondb, imodulon), and for the databases with kinds of sets that overlap each other the kind:
    ``kegg_pathway`` and ``kegg_module`` apart, and the three GO ontologies as ``go_biological_process``,
    ``go_molecular_function`` and ``go_cellular_component``."""
    ns = str(namespace or "")
    if ns in GO_NAMESPACES:
        return f"go_{ns}"
    return ns if ns in SPLIT_SOURCES else ns.split("_")[0]


def go_module_table() -> pd.DataFrame:
    """The GO terms shipped with the package (``reference/go_gene_sets_ecocyc.tsv.gz``) as a module table."""
    from .gsea import gene_sets_path
    return read_module_table(gene_sets_path())


def read_module_tables(path=None, go: bool = False) -> pd.DataFrame:
    """The module table ``path`` and, with ``go``, the package's GO terms after it (either alone as well)."""
    tables = ([read_module_table(path)] if path else []) + ([go_module_table()] if go else [])
    if not tables:
        raise ValueError("no module table: give --modules TSV, --go, or both")
    return tables[0] if len(tables) == 1 else pd.concat(tables, ignore_index=True).fillna("")


def whole_regulons(table: pd.DataFrame) -> pd.DataFrame:
    """The module table with each regulator's RegulonDB sets by direction (``regulondb:<regulator>+`` / ``-``) merged
    into one set of all its targets, ``regulondb:<regulator>`` (name: the regulator; no category);
    every other row unchanged. For rankings without a sign (e.g. between-study variability), where the direction of
    regulation says nothing."""
    terms = table["term"].astype(str)
    directed = terms.str.match(r"^regulondb:.+[+-]$")
    rows = []
    for reg, sub in table[directed].groupby(terms[directed].str[:-1], sort=False):
        genes = list(dict.fromkeys(g for gs in sub["genes"] for g in str(gs).split(",") if g))
        ns = str(sub["namespace"].iloc[0]).removesuffix("_activated").removesuffix("_repressed")
        rows.append({"term": reg, "namespace": ns, "name": reg.split(":", 1)[1], "category": "", "size": str(len(genes)),
                     "genes": ",".join(genes)})
    cols = list(dict.fromkeys([*table.columns, "category", "size"]))
    return pd.concat([pd.DataFrame(rows), table[~directed]], ignore_index=True).reindex(columns=cols).fillna("")


def member_weights(genes, weights, idx: dict) -> dict:
    """{feature row: weight} of one module's members that are model features: the absolute gene weights of the table's
    ``gene_weights`` (parallel to ``genes``) divided by their mean, so that the weights of a module average 1 and its
    weighted sums stay on the scale of the unweighted ones; signed with the weight's sign. {} when the row has none."""
    g = [x.strip().lower() for x in str(genes).split(",")]
    w = [x for x in str(weights).split(",") if x.strip()]
    if not w or len(w) != len(g):
        return {}
    out = {}
    for name, value in zip(g, w):
        if name in idx and idx[name] not in out:
            out[idx[name]] = float(value)
    mean = float(np.mean(np.abs(list(out.values())))) if out else 0.0
    return {i: v / mean for i, v in out.items()} if mean > 0 else {}


def membership(table: pd.DataFrame, symbols, locus_tags, min_size: int = 3, max_size: int = 500, weighted: bool = True) -> tuple[pd.DataFrame, np.ndarray]:
    """(modules kept, features x modules matrix): members matched to the model features by lower-case symbol or locus
    tag; modules with ``min_size``..``max_size`` model features are kept. A member counts 1, or with ``weighted`` and a
    ``gene_weights`` column (iModulons) its absolute gene weight over the module's mean (``member_weights``); the kept
    table says which (``weighted``)."""
    idx = {}
    for i, (s, l) in enumerate(zip(symbols, locus_tags)):
        for key in (str(s).strip().lower(), str(l).strip().lower()):
            if key and key not in idx:
                idx[key] = i
    cols, keep, wts = [], [], []
    gw = table["gene_weights"] if weighted and "gene_weights" in table.columns else pd.Series("", index=table.index)
    for k, (genes, w) in enumerate(zip(table["genes"], gw)):
        m = sorted({idx[g.strip().lower()] for g in str(genes).split(",") if g.strip().lower() in idx})
        if min_size <= len(m) <= max_size:
            cols.append(m); keep.append(k); wts.append(member_weights(genes, w, idx))
    G = np.zeros((len(symbols), len(cols)), dtype=np.float32)
    for j, (m, w) in enumerate(zip(cols, wts)):
        G[m, j] = [abs(w[i]) for i in m] if w else 1.0
    kept = table.iloc[keep].reset_index(drop=True)
    kept["weighted"] = [bool(w) for w in wts]
    return kept, G


def signed_membership(table: pd.DataFrame, symbols, locus_tags, min_size: int = 3, max_size: int = 500, weighted: bool = True) -> tuple[pd.DataFrame, np.ndarray]:
    """(modules kept, features x modules matrix of +1 / -1 / 0) for values that have a direction, such as the genes'
    change in expression: a member counts +1 when it goes up with the module's activity and -1 when it goes down.

      RegulonDB   one set per regulator, ``regulondb:<regulator>``: its activated targets +1, its repressed targets -1
                  (a target listed in both directions is left out)
      iModulons   +1, and -1 for the members with a negative gene weight (the table's ``genes_negative`` column; a
                  table without it gives +1 for every member); with ``weighted`` and a ``gene_weights`` column the
                  member's gene weight over the module's mean absolute weight in place of +1 / -1 (``member_weights``),
                  so that the score is the change of the genes projected on the iModulon
      other sets  +1 for every member (pathways have no direction)

    So the signed sum of the members' changes is positive when the regulator or the iModulon is more active. Modules
    with ``min_size``..``max_size`` model features are kept; the table gets ``n_plus`` and ``n_minus``."""
    idx = {}
    for i, (s, l) in enumerate(zip(symbols, locus_tags)):
        for key in (str(s).strip().lower(), str(l).strip().lower()):
            if key and key not in idx:
                idx[key] = i

    def rows_of(genes) -> set:
        return {idx[g.strip().lower()] for g in str(genes).split(",") if g.strip().lower() in idx}

    terms = table["term"].astype(str)
    directed = terms.str.match(r"^regulondb:.+[+-]$")
    sets = []
    for reg, sub in table[directed].groupby(terms[directed].str[:-1], sort=False):
        plus, minus = set(), set()
        for t, g in zip(sub["term"], sub["genes"]):
            (plus if str(t).endswith("+") else minus).update(rows_of(g))
        ns = str(sub["namespace"].iloc[0]).removesuffix("_activated").removesuffix("_repressed")
        sets.append((reg, ns, reg.split(":", 1)[1], plus - minus, minus - plus))
    negative = table["genes_negative"] if "genes_negative" in table.columns else pd.Series("", index=table.index)
    gw = table["gene_weights"] if weighted and "gene_weights" in table.columns else pd.Series("", index=table.index)
    sets = [(*x, {}) for x in sets]
    for t, ns, name, g, neg, w in zip(terms[~directed], table.loc[~directed, "namespace"], table.loc[~directed, "name"],
                                      table.loc[~directed, "genes"], negative[~directed], gw[~directed]):
        members = rows_of(g)
        wt = member_weights(g, w, idx)
        minus = {i for i in members if wt[i] < 0} if wt else rows_of(neg) & members
        sets.append((t, ns, name, members - minus, minus, wt))
    sets = [x for x in sets if min_size <= len(x[3]) + len(x[4]) <= max_size]
    S = np.zeros((len(symbols), len(sets)), dtype=np.float32)
    for j, (_, _, _, plus, minus, wt) in enumerate(sets):
        for i in plus:
            S[i, j] = abs(wt[i]) if wt else 1.0
        for i in minus:
            S[i, j] = -abs(wt[i]) if wt else -1.0
    kept = pd.DataFrame({"term": [x[0] for x in sets], "namespace": [x[1] for x in sets], "name": [x[2] for x in sets],
                         "n_plus": [len(x[3]) for x in sets], "n_minus": [len(x[4]) for x in sets], "weighted": [bool(x[5]) for x in sets]})
    return kept, S


SIGNED_COLUMNS = ["term", "source", "namespace", "name", "size", "weighted", "n_plus", "n_minus", "response", "response_lo", "response_hi",
                  "response_plus", "response_minus", "z", "z_lo", "z_hi", "p", "fdr", "boot_same_sign", "frac_consistent",
                  "top_study", "top_study_share", "lead_genes"]


def score_signed_modules(values: np.ndarray, unit: np.ndarray, modules: pd.DataFrame, S: np.ndarray, symbols,
                         n_null: int = 10000, n_boot: int = 1000, seed: int = 0, study_names=None) -> pd.DataFrame:
    """Modules scored with a value per gene that has a direction (``values``: studies x features, e.g. the genes'
    log2 change within each study; ``S`` from ``signed_membership``).

    ``response``: the mean over the members of sign x value (mean over the studies, each once): positive when the
    activated targets or positive-weight genes go up and the repressed or negative-weight ones go down. For a module
    with gene weights (``weighted``; iModulons) the members count by their weight (mean absolute weight 1), so that
    it is the genes' change projected on the iModulon; its random sets carry the same weights.
    ``response_plus`` / ``response_minus``: the plain mean change of the +1 and of the -1 members. ``z`` and the
    two-sided ``p`` compare ``response`` with random sets of the same numbers of +1 and -1 members, drawn as whole
    expression units (``unit``); ``fdr`` is Benjamini-Hochberg within a source. ``response_lo`` / ``response_hi`` /
    ``z_lo`` / ``z_hi``: the 2.5% and 97.5% points when the studies are drawn again with replacement (the random
    sets held fixed), ``boot_same_sign`` the share of draws with the sign of ``response``. ``frac_consistent``: the
    share of members whose sign x value has the sign of ``response``. ``top_study_share``: the largest study's part
    of the summed absolute values of the studies. Sorted by |z| within each source."""
    from .drivers import joint_draws
    F = np.asarray(values, dtype=np.float64)
    r = F.mean(0)
    K = S.shape[1]
    Sd = S.astype(np.float64)
    n_plus, n_minus = (Sd > 0).sum(0).astype(int), (Sd < 0).sum(0).astype(int)
    size = n_plus + n_minus
    resp = (r @ Sd) / np.maximum(size, 1)
    uniq, inv = np.unique(unit, return_inverse=True)
    members = [np.where(inv == u)[0] for u in range(len(uniq))]
    rng = np.random.default_rng(seed)
    # a random order of the units: its first genes take the module's positive weights, the next ones its negative
    # weights (+1 and -1 without weights), in an order of the weights drawn once per module
    W = _null_weights(Sd, np.random.default_rng(seed + 1))          # modules x largest module
    nn = np.empty((n_null, K))
    for d in range(n_null):
        order = np.concatenate([members[u] for u in rng.permutation(len(uniq))])
        nn[d] = (W @ r[order[:W.shape[1]]]) / np.maximum(size, 1)
    mu, sd = nn.mean(0), nn.std(0)
    sd = np.where(sd > 0, sd, 1.0)
    out = modules[["term", "namespace", "name"]].copy()
    out.insert(1, "source", out["namespace"].map(source_of))
    out["size"], out["n_plus"], out["n_minus"] = size, n_plus, n_minus
    out["weighted"] = modules["weighted"].to_numpy() if "weighted" in modules.columns else False
    out["response"] = resp
    with np.errstate(invalid="ignore", divide="ignore"):
        out["response_plus"] = np.where(n_plus > 0, (r @ (Sd > 0)) / np.maximum(n_plus, 1), np.nan)
        out["response_minus"] = np.where(n_minus > 0, (r @ (Sd < 0)) / np.maximum(n_minus, 1), np.nan)
    out["z"] = (resp - mu) / sd
    out["p"] = (1 + (np.abs(nn - mu) >= np.abs(resp - mu)[None, :]).sum(0)) / (n_null + 1)
    out["fdr"] = np.nan
    for _, ix in out.groupby("source").groups.items():
        out.loc[ix, "fdr"] = _bh(out.loc[ix, "p"].to_numpy())
    V = (F @ Sd) / np.maximum(size, 1)                              # studies x modules
    J = V.shape[0]
    draws = np.stack([wj @ V for _, wj in joint_draws(1, J, n_boot, seed)]) if n_boot > 0 else resp[None, :]
    out["response_lo"], out["response_hi"] = np.percentile(draws, [2.5, 97.5], axis=0)
    out["z_lo"], out["z_hi"] = (out["response_lo"] - mu) / sd, (out["response_hi"] - mu) / sd
    out["boot_same_sign"] = (np.sign(draws) == np.sign(resp)[None, :]).mean(0)
    signed = r[:, None] * np.sign(Sd)
    out["frac_consistent"] = ((np.sign(signed) == np.sign(resp)[None, :]) & (Sd != 0)).sum(0) / np.maximum(size, 1)
    total = np.abs(V).sum(0)
    out["top_study_share"] = np.divide(np.abs(V).max(0), total, out=np.zeros(K), where=total > 0)
    out["top_study"] = (np.asarray([str(x) for x in study_names], dtype=object)[np.abs(V).argmax(0)]
                        if study_names is not None and len(study_names) == J else "")
    sym = np.asarray(symbols, dtype=object)
    lead = []
    for k in range(K):
        m = np.where(Sd[:, k] != 0)[0]
        m = m[np.argsort(-np.abs(r[m]))][:6]
        lead.append(",".join(f"{sym[i]}{'[-]' if Sd[i, k] < 0 else ''}({r[i]:+.2f})" for i in m))
    out["lead_genes"] = lead
    out = out.iloc[np.lexsort((-np.abs(out["z"].to_numpy()), out["source"].to_numpy()))].reset_index(drop=True)
    return out[SIGNED_COLUMNS]


# -------------------------------------------------------------------------------------------------------- scoring

def _null_weights(M: np.ndarray, rng) -> np.ndarray:
    """For the random sets of every module (columns of ``M``: features x modules, 0 for non-members): modules x largest
    module size, a row holding the module's positive member weights and then its negative ones, each in an order drawn
    once, zeros after. Applied to the first genes of a random order it gives a random set with the module's weights."""
    cols = []
    for k in range(M.shape[1]):
        v = M[:, k]
        cols.append(np.concatenate([rng.permutation(v[v > 0]), rng.permutation(v[v < 0])]))
    W = np.zeros((M.shape[1], max((len(c) for c in cols), default=0)))
    for k, c in enumerate(cols):
        W[k, :len(c)] = c
    return W


def _bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float); n = len(p)
    if not n:
        return p
    o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1.0)
    return out


def score_modules(attr: np.ndarray, unit: np.ndarray, modules: pd.DataFrame, G: np.ndarray, symbols, log2fc=None,
                  n_null: int = 10000, top_k: int = 25, n_boot: int = 200, seed: int = 0, n_joint: int = 1000,
                  study_names=None) -> pd.DataFrame:
    """Scores of the modules (rows of ``modules``, columns of ``G``) for one contrast.

    A module's ``net`` is the sum of its members' attributions, each times its weight in ``G`` (1, or for an iModulon
    with gene weights its absolute weight over the module's mean: ``weighted``); the random sets it is compared with
    carry the same weights.
    ``attr``: seeds x high-class studies x features (the per-study mean attributions of `drivers`); ``unit``: the
    expression unit of every feature (``drivers.expression_units``); ``log2fc``: the data's fold change per feature.
    ``n_joint``: draws of the seeds and the studies together (``drivers.joint_draws``; 0: none) for ``joint_lo`` /
    ``joint_hi`` (2.5% and 97.5% points of ``net``; ``z_lo`` / ``z_hi``: the same on the scale of ``z_net``), ``joint_same_sign`` and ``joint_in_top`` (among the ``top_k``
    modules of its source by |z|, the null fixed). ``top_study_share``: the largest study's part of the summed absolute
    net values of the studies (seed mean), ``top_study`` its name from ``study_names``; recorded, never a filter.
    Returns RESULT_COLUMNS, sorted by |z_net| within each source."""
    A = np.asarray(attr, dtype=np.float64)
    a = A.mean((0, 1))
    per_study = A.mean(0)
    G = np.asarray(G, dtype=np.float64)
    K = G.shape[1]
    size = (G > 0).sum(0).astype(int)
    net, gross = a @ G, np.abs(a) @ G
    # null: random orders of the expression units; a module's random set is the first genes of the order, as many as it
    # has members, with the module's weights (in an order drawn once per module)
    uniq, inv = np.unique(unit, return_inverse=True)
    members = [np.where(inv == u)[0] for u in range(len(uniq))]
    rng = np.random.default_rng(seed)
    W = _null_weights(G, np.random.default_rng(seed + 1))
    nn = np.empty((n_null, K))
    for d in range(n_null):
        order = np.concatenate([members[u] for u in rng.permutation(len(uniq))])
        nn[d] = W @ a[order[:W.shape[1]]]
    mu, sd = nn.mean(0), nn.std(0)
    sd = np.where(sd > 0, sd, 1.0)
    z = (net - mu) / sd
    p = (1 + (np.abs(nn - mu) >= np.abs(net - mu)[None, :]).sum(0)) / (n_null + 1)
    out = modules[["term", "namespace", "name"]].copy()
    out.insert(1, "source", out["namespace"].map(source_of))
    out["size"] = size
    out["weighted"] = modules["weighted"].to_numpy() if "weighted" in modules.columns else False
    out["net"], out["share_gap"], out["gross"] = net, net / (a.sum() if a.sum() else 1.0), gross
    out["coherence"] = np.abs(net) / np.maximum(gross, 1e-12)
    out["z_net"], out["p_net"] = z, p
    out["fdr_net"] = np.nan
    for _, ix in out.groupby("source").groups.items():
        out.loc[ix, "fdr_net"] = _bh(out.loc[ix, "p_net"].to_numpy())
    out["seeds_same_sign"] = (np.sign(A.mean(1) @ G) == np.sign(net)[None, :]).sum(0) if A.shape[0] > 1 else np.nan
    # study bootstrap with the null fixed (the draws of drivers.study_bootstrap)
    J = per_study.shape[0]
    brng = np.random.default_rng(0)
    same, intop = np.zeros(K), np.zeros(K)
    src_arr = out["source"].to_numpy()
    groups = {sv: np.where(src_arr == sv)[0] for sv in np.unique(src_arr)}
    for _ in range(n_boot):
        w = np.bincount(brng.integers(0, J, J), minlength=J) / J
        nb = (w @ per_study) @ G
        zb = (nb - mu) / sd
        same += np.sign(nb) == np.sign(net)
        for ix in groups.values():
            t = min(top_k, len(ix))
            intop[ix[np.argpartition(-np.abs(zb[ix]), t - 1)[:t]]] += 1
    out["boot_same_sign"], out["boot_in_top"] = same / n_boot, intop / n_boot
    out["joint_lo"] = out["joint_hi"] = out["joint_same_sign"] = out["joint_in_top"] = out["z_lo"] = out["z_hi"] = np.nan
    if n_joint > 0:                 # the seeds and the studies drawn again together
        from .drivers import joint_draws
        AG = A @ G                                                  # seeds x studies x modules
        draws, intop = np.empty((n_joint, K)), np.zeros(K)
        for b, (ws, wj) in enumerate(joint_draws(A.shape[0], J, n_joint, seed)):
            draws[b] = np.einsum("s,sjk,j->k", ws, AG, wj)
            zb = (draws[b] - mu) / sd
            for ix in groups.values():
                t = min(top_k, len(ix))
                intop[ix[np.argpartition(-np.abs(zb[ix]), t - 1)[:t]]] += 1
        out["joint_lo"], out["joint_hi"] = np.percentile(draws, [2.5, 97.5], axis=0)
        out["z_lo"], out["z_hi"] = (out["joint_lo"] - mu) / sd, (out["joint_hi"] - mu) / sd    # the same range on the scale of z_net
        out["joint_same_sign"], out["joint_in_top"] = (np.sign(draws) == np.sign(net)[None, :]).mean(0), intop / n_joint
    PG = np.abs(per_study @ G)                                      # studies x modules
    total = PG.sum(0)
    out["top_study_share"] = np.divide(PG.max(0), total, out=np.zeros(K), where=total > 0)
    out["top_study"] = (np.asarray([str(x) for x in study_names], dtype=object)[PG.argmax(0)]
                        if study_names is not None and len(study_names) == J else "")
    if log2fc is not None:
        f = np.nan_to_num(np.asarray(log2fc, dtype=float))
        out["mean_log2fc"] = (f @ G) / np.maximum(size, 1)
        out["frac_same_dir"] = ((np.sign(f)[:, None] == np.sign(out["mean_log2fc"].to_numpy())[None, :]) * (G > 0)).sum(0) / np.maximum(size, 1)
    else:
        out["mean_log2fc"] = out["frac_same_dir"] = np.nan
    sym = np.asarray(symbols, dtype=object)
    lead = []
    for k in range(K):
        m = np.where(G[:, k] > 0)[0]
        m = m[np.argsort(-np.abs(a[m]))][:6]
        lead.append(",".join(f"{sym[i]}({a[i]:+.3f})" for i in m))
    out["lead_genes"] = lead
    out = out.iloc[np.lexsort((-np.abs(out["z_net"].to_numpy()), out["source"].to_numpy()))].reset_index(drop=True)
    return out[RESULT_COLUMNS]


def summary(table: pd.DataFrame, n: int = 5) -> dict:
    """Per source: modules scored, |z| >= 3, and the top ``n`` by |z_net| that hold in 3 of 4 study draws."""
    out = {}
    for ns, sub in table.groupby("source"):
        robust = sub[sub["boot_in_top"] >= 0.75]
        out[ns] = {"modules": int(len(sub)), "abs_z_ge_3": int((sub["z_net"].abs() >= 3).sum()),
                   "top": [f"{r.name} ({r.z_net:+.1f})" for r in robust.head(n).itertuples()]}
    return out
