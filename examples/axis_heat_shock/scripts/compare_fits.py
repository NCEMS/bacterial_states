"""The heat-shock axis fitted between studies (the result of this example) checked against the same axis fitted within
studies: tables in the output directory.

  compare_axis_by_study.tsv  per study and fit: samples, the heated samples' median score minus the control samples' (every
                        sample scored by a fit without its study), the share of heat-control pairs in the right order
                        and the number of seeds in which the heated samples are higher
  compare_axis_agreement.tsv  how alike the two fits are: the cosine of their directions in the embedding (weights of the
                        fit on all the studies, in raw embedding columns) and the correlation of their scores

    python scripts/compare_fits.py ATLAS_DIR OUT_DIR [MODELS]"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FITS = ("between", "within")
PRE = {"between": "", "within": "within_study_"}        # the within-study fit was written with `axes --prefix axis_within_study_`

if __name__ == "__main__":
    axes, out = (Path(p) for p in sys.argv[1:3])
    out.mkdir(parents=True, exist_ok=True)
    rows, scores, weights = [], {}, {}
    for fit in FITS:
        s = pd.read_csv(axes / f"axis_{PRE[fit]}heat_scores.tsv", sep="\t", index_col=0, keep_default_na=False, dtype={0: str})
        s["ordinal"] = pd.to_numeric(s["ordinal"], errors="coerce")
        seeds = pd.read_csv(axes / f"axis_{PRE[fit]}heat_seed_scores.tsv", sep="\t", index_col=0, dtype={0: str})
        summary = json.loads((axes / f"axis_{PRE[fit]}heat_summary.json").read_text())
        scores[fit] = s["ordinal"]
        weights[fit] = (np.array(summary["weights"]["ordinal"]), summary["embedding_columns"], s.index[s["role"] == "fitted"],
                        bool(summary.get("within_study")), bool(summary.get("equal_studies")), s)
        for g, d in s[s["category"] != ""].groupby("gse"):
            a, n = d.index[d["category"] == "heat"], d.index[d["category"] == "control"]
            pairs = d.loc[a, "ordinal"].to_numpy()[:, None] > d.loc[n, "ordinal"].to_numpy()[None, :]
            diff = seeds.loc[a].median() - seeds.loc[n].median()
            rows.append({"study": g, "fit": fit, "n_heat": len(a), "n_control": len(n),
                         "heat_minus_control": d.loc[a, "ordinal"].median() - d.loc[n, "ordinal"].median(),      # medians: the axis is scaled on them
                         "pairs_in_order": pairs.mean(), "seeds": len(diff), "seeds_heat_higher": int((diff > 0).sum())})
    by_study = pd.DataFrame(rows).pivot(index="study", columns="fit")
    by_study.columns = [f"{a}_{b}" for a, b in by_study.columns]
    by_study = by_study[[f"{c}_{f}" for c in ("heat_minus_control", "pairs_in_order", "seeds_heat_higher") for f in FITS]
                        + ["n_heat_between", "n_control_between"]].rename(columns={"n_heat_between": "n_heat", "n_control_between": "n_control"})
    by_study.to_csv(out / "compare_axis_by_study.tsv", sep="\t", float_format="%.3f")
    print(by_study.round(2).to_string(), file=sys.stderr)

    # the directions of the two fits in raw embedding columns: the weights apply to columns divided by an SD
    from ecoli_atlas.axes import load_embedding
    from ecoli_atlas.drivers import read_axis
    models = sys.argv[3] if len(sys.argv) > 3 else "../../outputs/models"
    emb, _, _ = load_embedding(models)
    raw = {}
    for fit in FITS:
        ax = read_axis(axes / f"axis_{PRE[fit]}heat_summary.json", emb)
        raw[fit] = np.asarray(ax["weights"]) / ax["sd"]
    full = {fit: pd.Series(emb.to_numpy() @ raw[fit], index=emb.index) for fit in FITS}
    cat = weights["between"][5]["category"]
    lab = cat.index[cat != ""]
    gse = weights["between"][5].loc[lab, "gse"]
    centred = {fit: full[fit][lab] - full[fit][lab].groupby(gse).transform("mean") for fit in FITS}
    agree = {"cosine_of_directions": float(raw["between"] @ raw["within"] / np.linalg.norm(raw["between"]) / np.linalg.norm(raw["within"])),
             "score_correlation_all_atlas_samples": float(np.corrcoef(full["between"], full["within"])[0, 1]),
             "score_correlation_fitted_samples_within_study": float(np.corrcoef(centred["between"], centred["within"])[0, 1])}
    pd.Series(agree).rename("value").to_csv(out / "compare_axis_agreement.tsv", sep="\t", float_format="%.3f")
    print(pd.Series(agree).round(3).to_string(), file=sys.stderr)
