"""The acid axis fitted between studies and within studies, side by side: tables in the output directory.

  axis_by_study.tsv     per study and fit: samples, the acid samples' mean score minus the neutral samples' (every
                        sample scored by a fit without its study), the share of acid-neutral pairs in the right order
                        and the number of seeds in which the acid samples are higher
  axis_agreement.tsv    how alike the two fits are: the cosine of their directions in the embedding (weights of the
                        fit on all eight studies, in raw embedding columns) and the correlation of their scores
  drivers_compared.tsv  every expression unit with its rank, attribution, `shared` and top study in both fits
  modules_compared.tsv  every module with its z and FDR in both fits

    python scripts/compare_fits.py AXES_DIR DRIVERS_DIR OUT_DIR"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FITS = ("between", "within")
NAME = "axis_acid_within_study"

if __name__ == "__main__":
    axes, drivers, out = (Path(p) for p in sys.argv[1:4])
    out.mkdir(parents=True, exist_ok=True)
    rows, scores, weights = [], {}, {}
    for fit in FITS:
        s = pd.read_csv(axes / fit / "axis_acid_scores.tsv", sep="\t", index_col=0, keep_default_na=False, dtype={0: str})
        s["ordinal"] = pd.to_numeric(s["ordinal"], errors="coerce")
        seeds = pd.read_csv(axes / fit / "axis_acid_seed_scores.tsv", sep="\t", index_col=0, dtype={0: str})
        summary = json.loads((axes / fit / "axis_acid_summary.json").read_text())
        scores[fit] = s["ordinal"]
        weights[fit] = (np.array(summary["weights"]["ordinal"]), summary["embedding_columns"], s.index[s["role"] == "fitted"],
                        bool(summary.get("within_study")), bool(summary.get("equal_studies")), s)
        for g, d in s[s["category"] != ""].groupby("gse"):
            a, n = d.index[d["category"] == "acid"], d.index[d["category"] == "neutral"]
            pairs = d.loc[a, "ordinal"].to_numpy()[:, None] > d.loc[n, "ordinal"].to_numpy()[None, :]
            diff = seeds.loc[a].mean() - seeds.loc[n].mean()
            rows.append({"study": g, "fit": fit, "n_acid": len(a), "n_neutral": len(n),
                         "acid_minus_neutral": d.loc[a, "ordinal"].mean() - d.loc[n, "ordinal"].mean(),
                         "pairs_in_order": pairs.mean(), "seeds": len(diff), "seeds_acid_higher": int((diff > 0).sum())})
    by_study = pd.DataFrame(rows).pivot(index="study", columns="fit")
    by_study.columns = [f"{a}_{b}" for a, b in by_study.columns]
    by_study = by_study[[f"{c}_{f}" for c in ("acid_minus_neutral", "pairs_in_order", "seeds_acid_higher") for f in FITS]
                        + ["n_acid_between", "n_neutral_between"]].rename(columns={"n_acid_between": "n_acid", "n_neutral_between": "n_neutral"})
    by_study.to_csv(out / "axis_by_study.tsv", sep="\t", float_format="%.3f")
    print(by_study.round(2).to_string(), file=sys.stderr)

    # the directions of the two fits in raw embedding columns: the weights apply to columns divided by an SD
    from ecoli_atlas.axes import load_embedding
    from ecoli_atlas.drivers import read_axis
    models = sys.argv[4] if len(sys.argv) > 4 else "../../outputs/models"
    emb, _, _ = load_embedding(models)
    raw = {}
    for fit in FITS:
        ax = read_axis(axes / fit / "axis_acid_summary.json", emb)
        raw[fit] = np.asarray(ax["weights"]) / ax["sd"]
    full = {fit: pd.Series(emb.to_numpy() @ raw[fit], index=emb.index) for fit in FITS}
    cat = weights["between"][5]["category"]
    lab = cat.index[cat != ""]
    gse = weights["between"][5].loc[lab, "gse"]
    centred = {fit: full[fit][lab] - full[fit][lab].groupby(gse).transform("mean") for fit in FITS}
    agree = {"cosine_of_directions": float(raw["between"] @ raw["within"] / np.linalg.norm(raw["between"]) / np.linalg.norm(raw["within"])),
             "score_correlation_all_atlas_samples": float(np.corrcoef(full["between"], full["within"])[0, 1]),
             "score_correlation_fitted_samples_within_study": float(np.corrcoef(centred["between"], centred["within"])[0, 1])}
    pd.Series(agree).rename("value").to_csv(out / "axis_agreement.tsv", sep="\t", float_format="%.3f")
    print(pd.Series(agree).round(3).to_string(), file=sys.stderr)

    if not all((drivers / fit / f"units_{NAME}.tsv").exists() for fit in FITS):
        print("no driver tables yet (bash run.sh drivers): drivers_compared.tsv not made", file=sys.stderr)
        sys.exit(0)
    u = {fit: pd.read_csv(drivers / fit / f"units_{NAME}.tsv", sep="\t").set_index("unit_id") for fit in FITS}
    keep = ["rank", "attribution", "seeds_same_sign", "shared", "shared_rank", "top_study", "top_study_share"]
    t = u["between"][["unit", "genes", "direction", "log2fc", "studies_same_change"]].join(
        u["between"][keep].add_suffix("_between")).join(u["within"][keep].add_suffix("_within"))
    att = [c for c in u["between"].columns if c.startswith("attribution_GSE")]
    for fit in FITS:
        t[f"studies_same_sign_{fit}"] = (np.sign(u[fit][att]).eq(np.sign(u[fit]["attribution"]), axis=0)).sum(axis=1)
    t = t.sort_values("rank_between")
    t.to_csv(out / "drivers_compared.tsv", sep="\t", float_format="%.4g")
    rho = t[["attribution_between", "attribution_within"]].corr(method="spearman").iloc[0, 1]
    print(f"{len(t)} units: rank correlation of the attributions between the fits {rho:.2f}; "
          + "; ".join(f"top {k}: {len(set(t.index[t.rank_between <= k]) & set(t.index[t.rank_within <= k]))} shared" for k in (25, 100))
          + f"; same sign in every study: between {int((t.shared_between != 0).sum())}, within {int((t.shared_within != 0).sum())}", file=sys.stderr)
    show = ["unit", "direction", "log2fc", "studies_same_change", "rank_between", "rank_within", "studies_same_sign_between", "studies_same_sign_within"]
    print(t[show].head(20).round(2).to_string(index=False), file=sys.stderr)
    if all((drivers / fit / f"modules_{NAME}.tsv").exists() for fit in FITS):
        m = {fit: pd.read_csv(drivers / fit / f"modules_{NAME}.tsv", sep="\t").drop_duplicates("term").set_index("term") for fit in FITS}
        mm = m["between"][["source", "name", "size", "mean_log2fc"]].join(m["between"][["z_net", "fdr_net"]].add_suffix("_between")).join(
            m["within"][["z_net", "fdr_net"]].add_suffix("_within"))
        mm.to_csv(out / "modules_compared.tsv", sep="\t", float_format="%.4g")
        print(f"modules at FDR 0.05: between {(mm.fdr_net_between < 0.05).sum()}, within {(mm.fdr_net_within < 0.05).sum()}, "
              f"both {((mm.fdr_net_between < 0.05) & (mm.fdr_net_within < 0.05)).sum()}; correlation of z {mm[['z_net_between', 'z_net_within']].corr().iloc[0, 1]:.2f}", file=sys.stderr)
        print(mm.reindex(mm[["z_net_between", "z_net_within"]].abs().max(axis=1).sort_values(ascending=False).index).head(14).round(3).to_string(index=False), file=sys.stderr)
