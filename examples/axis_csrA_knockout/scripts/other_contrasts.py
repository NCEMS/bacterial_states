"""Is the csrA direction specific to csrA? axis_csrA_other_contrasts.tsv in the `axes` output directory.

Every other mutant of the atlas that has untreated reference samples of its own study under the same conditions
(strain, medium, growth phase, carbon source, oxygen, temperature, culture mode; two or more samples on each side) is
put on the csrA axis the same way as the csrA mutants: the mean of the mutant minus the mean of its reference, in units
of the csrA effect (`shift`), and the cosine between that difference and the axis (`cosine`, in the standardised
embedding columns the axis was fitted on). The axis is the one fitted on all three csrA studies; the three csrA
contrasts themselves are listed with the axis fitted without their study.

    python scripts/other_contrasts.py MODELS_DIR METADATA_TSV AXES_DIR SAMPLES_CSV"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from ecoli_atlas.axes import load_embedding
from ecoli_atlas.drivers import read_axis, refit_axis

CELL = ["GSE", "strain_name", "base_medium", "growth_phase", "carbon_source", "oxygen", "growth_temperature", "culture_mode"]

if __name__ == "__main__":
    models, meta_path, out, sheet = sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4]
    emb, _, _ = load_embedding(models)
    axis = read_axis(out / "axis_csrA_summary.json", emb)
    Z = emb.to_numpy(dtype=np.float64) / axis["sd"]              # standardised columns (the centre plays no part in a difference)
    Z = pd.DataFrame(Z, index=emb.index)
    w = np.asarray(axis["weights"])
    unit = lambda v: v / np.linalg.norm(v)
    m = pd.read_csv(meta_path, sep="\t", dtype=str, keep_default_na=False).set_index("GSM").reindex(emb.index)
    s = pd.read_csv(sheet, dtype=str, keep_default_na=False).set_index("sample")
    csr_studies = sorted(set(s["study"]))

    rows = []
    pool = m[(m["standard_rnaseq"] == "true") & (m["treated"] == "false") & ~m["GSE"].isin(csr_studies)]
    for key, x in pool.groupby(CELL):
        ref = x.index[x["perturbed_genes"] == ""]
        if len(ref) < 2:
            continue
        for genes, y in x[x["perturbed_genes"] != ""].groupby(["perturbed_genes", "genotype_class"]):
            if len(y) < 2:
                continue
            d = (Z.loc[y.index].mean() - Z.loc[ref].mean()).to_numpy()
            rows.append({"study": key[0], "perturbed_genes": genes[0], "genotype_class": genes[1], "strain": key[1], "medium": key[2],
                         "growth_phase": key[3], "n_reference": len(ref), "n_mutant": len(y), "shift": d @ w, "cosine": unit(d) @ unit(w),
                         "length": np.linalg.norm(d)})
    others = pd.DataFrame(rows)

    fitted = pd.Series(axis["fitted_gse"], index=axis["fitted"])
    own = []
    for g in csr_studies:                                        # each csrA study against the axis fitted without it
        keep = (fitted != g).to_numpy()
        part = axis | {"fitted": list(fitted.index[keep]), "fitted_rank": np.asarray(axis["fitted_rank"])[keep], "fitted_gse": fitted.to_numpy()[keep]}
        a = refit_axis(part, emb)
        x = s[(s["study"] == g) & (s["csrA"] != "")]
        Zg = emb.loc[x.index].to_numpy(dtype=np.float64) / a["sd"]
        d = Zg[(x["csrA"] == "csrA_mutant").to_numpy()].mean(0) - Zg[(x["csrA"] == "wild_type").to_numpy()].mean(0)
        dw = (Z.loc[x.index[x["csrA"] == "csrA_mutant"]].mean() - Z.loc[x.index[x["csrA"] == "wild_type"]].mean()).to_numpy()
        own.append({"study": g, "perturbed_genes": "csrA", "genotype_class": "csrA (axis fitted without the study)", "strain": x["strain"].iloc[0],
                    "medium": x["medium"].iloc[0], "growth_phase": "", "n_reference": int((x["csrA"] == "wild_type").sum()),
                    "n_mutant": int((x["csrA"] == "csrA_mutant").sum()), "shift": d @ a["weights"],
                    "cosine": unit(d) @ unit(np.asarray(a["weights"])), "length": np.linalg.norm(dw)})
    own = pd.DataFrame(own)
    for col in ("cosine", "shift"):
        own[f"share_of_others_at_least_{col}"] = [float((others[col] >= v).mean()) for v in own[col]]
    table = pd.concat([own, others.sort_values("cosine", ascending=False)], ignore_index=True)
    table.to_csv(out / "axis_csrA_other_contrasts.tsv", sep="\t", index=False, float_format="%.3f")
    q = others["cosine"].quantile([0.05, 0.25, 0.5, 0.75, 0.95])
    print(f"{len(others)} other mutant-against-reference contrasts in {others['study'].nunique()} studies; cosine with the csrA axis: "
          + ", ".join(f"{int(100 * k)}% {v:.2f}" for k, v in q.items())
          + f"; beyond +-0.6: {100 * (others['cosine'].abs() > 0.6).mean():.0f}%", file=sys.stderr)
    print(own.to_string(index=False, float_format="%.2f"), file=sys.stderr)
    print(others.sort_values("cosine", ascending=False).head(12).to_string(index=False, float_format="%.2f"), file=sys.stderr)
