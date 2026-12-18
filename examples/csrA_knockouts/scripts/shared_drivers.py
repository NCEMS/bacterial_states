"""What the three studies share and what one has alone, among the drivers of the csrA axis and in the counts.

Reads the driver tables of `ecoli_atlas drivers --within-study --by-study --prefix drivers_by_study_` and, when they are
there, the DESeq2 results of every study (deseq_<study>.deseq.tsv), all in one folder. Writes into it:

  shared_units.tsv           expression units with the same sign of attribution in every study, by `shared` (the
                             smallest of the studies' values)
  shared_units_one_study.tsv units with 80% or more of their size from one study, by that study's value
  shared_genes_deseq.tsv     every gene with its DESeq2 change in every study, the number of studies in which it
                             changes (two-fold, padj < 0.05, same direction: `deseq_studies`; -1: in opposite
                             directions) and its driver columns
  shared_drivers_by_deseq.tsv the attribution by `deseq_studies`: genes, share of all attribution, genes among the top 100

    python scripts/shared_drivers.py ATLAS_DIR [DESEQ_DIR]"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

NAME = "axis_csrA_within_study"
LABELS = {3: "all three studies", 2: "two studies", 1: "one study", 0: "no study", -1: "opposite directions"}

if __name__ == "__main__":
    out = Path(sys.argv[1])
    units = pd.read_csv(out / f"drivers_by_study_units_{NAME}.tsv", sep="\t")
    genes = pd.read_csv(out / f"drivers_by_study_{NAME}.tsv", sep="\t")
    studies = [c[len("attribution_"):] for c in units.columns if c.startswith("attribution_") and c not in ("attribution_sd", "attribution_per_gene")]
    cols = ["unit", "rank", "shared_rank", "shared", "attribution", "top_study", "top_study_share", "studies_same_change", "seeds_same_sign"] \
        + [f"{k}_{g}" for g in studies for k in ("attribution", "log2fc")] + ["genes"]
    shared = units[units["shared"] != 0].sort_values("shared_rank")[cols]
    shared.to_csv(out / "shared_units.tsv", sep="\t", index=False, float_format="%.4g")
    one = units[units["top_study_share"] >= 0.8].copy()
    one["value"] = [r[f"attribution_{r['top_study']}"] for _, r in one.iterrows()]
    one = one.reindex(one["value"].abs().sort_values(ascending=False).index)[cols]
    one.to_csv(out / "shared_units_one_study.tsv", sep="\t", index=False, float_format="%.4g")
    top = units.head(100)
    print(f"{len(units)} units: {len(shared)} with the same sign in every study ({(top['shared'] != 0).sum()} of the top 100), "
          f"{len(one)} with 80% or more from one study ({(top['top_study_share'] >= 0.8).sum()} of the top 100: "
          + ", ".join(f"{g} {n}" for g, n in top.loc[top['top_study_share'] >= 0.8, 'top_study'].value_counts().items()) + ")", file=sys.stderr)
    print(shared.head(15)[["unit", "rank", "shared_rank", "shared"] + [f"log2fc_{g}" for g in studies]].to_string(index=False, float_format="%.3f"),
          file=sys.stderr)

    deseq = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    if deseq is None or not all((deseq / f"deseq_{g}.deseq.tsv").exists() for g in studies):
        print("no DESeq2 results (bash run.sh deseq in the ecoli_ingest environment): shared_genes_deseq.tsv not made", file=sys.stderr)
        sys.exit(0)
    g = genes.set_index("feature")
    sign = pd.DataFrame(index=g.index)
    for s in studies:
        r = pd.read_csv(deseq / f"deseq_{s}.deseq.tsv", sep="\t").set_index("feature").reindex(g.index)
        g[f"deseq_log2fc_{s}"], g[f"deseq_padj_{s}"] = r["log2FoldChange"], r["padj"]
        sign[s] = np.sign(r["log2FoldChange"]).where((r["padj"] < 0.05) & (r["log2FoldChange"].abs() >= 1), 0).fillna(0)
    up, down = (sign > 0).sum(axis=1), (sign < 0).sum(axis=1)
    g["deseq_studies"] = np.where((up > 0) & (down > 0), -1, np.maximum(up, down))
    g["deseq_direction"] = np.where(g["deseq_studies"] < 1, "", np.where(up >= down, "up", "down"))
    g.reset_index().to_csv(out / "shared_genes_deseq.tsv", sep="\t", index=False, float_format="%.4g")
    t = g.groupby("deseq_studies").agg(genes=("share", "size"), attribution_share=("share", "sum"))
    t["top_100_genes"] = g[g["rank"] <= 100].groupby("deseq_studies").size()
    with_shared = g[g["shared"] != 0]
    t["top_100_by_shared"] = with_shared[with_shared["shared_rank"] <= 100].groupby("deseq_studies").size()
    t = t.fillna(0).astype({"top_100_genes": int, "top_100_by_shared": int})
    t.insert(0, "changes_in", [LABELS[i] for i in t.index])
    t.sort_index(ascending=False).to_csv(out / "shared_drivers_by_deseq.tsv", sep="\t", index=False, float_format="%.3f")
    print(t.sort_index(ascending=False).to_string(index=False, float_format="%.3f"), file=sys.stderr)
    both = g[g["deseq_studies"] == len(studies)]
    print(f"{len(both)} genes change in every study: {(both['shared'] != 0).mean():.0%} have the same sign of attribution in every study, "
          f"{(both['attribution'] > 0).mean():.0%} move the score towards the mutant", file=sys.stderr)
