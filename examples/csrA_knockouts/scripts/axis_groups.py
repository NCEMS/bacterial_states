"""The csrA axis by genotype: axis_csrA_groups.tsv, axis_csrA_by_study.tsv and axis_fig_axis_csrA_groups in the folder of the
`axes` output.

Every sample of samples.csv with its out-of-study score on the csrA axis (the axis that scores a study was fitted on the
other two studies), as one row of dots per genotype and one panel per study. The two groups the axis was fitted on are
filled; the other genotypes and the rifampicin samples were only scored. The axis is one direction for all samples, and
the studies lie at different places on it (strain, medium), so the table gives the score as it is (`ordinal_*`: 0 and 1
are the medians of the wild-type and the mutant samples the axis was fitted on), the score minus the mean of the study's
own wild type (`relative_*`), and that on the study's own scale (`own_scale_*`: divided by the mean of the study's own
csrA mutants, so that its wild type is 0 and its mutant 1). The figure is drawn on the study's own scale, which makes
the other genotypes readable as parts of that study's csrA effect.

    python scripts/axis_groups.py ATLAS_DIR SAMPLES_CSV"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

COLORS = {"wild_type": "#4477AA", "csrA_mutant": "#EE6677", "": "#888888"}

if __name__ == "__main__":
    out, sheet = Path(sys.argv[1]), sys.argv[2]
    scores = pd.read_csv(out / "axis_csrA_scores.tsv", sep="\t", index_col=0, dtype={0: str})
    s = pd.read_csv(sheet, dtype=str, keep_default_na=False).set_index("sample")
    cols = [c for c in ("ordinal", "anchor", "ordinal_seed_median", "ordinal_seed_min", "ordinal_seed_max") if c in scores]
    s = s.join(scores[cols])
    # relative to the study's own wild type, and on the study's own scale: its wild type 0 and its own csrA mutants 1
    s["relative"] = s["ordinal"] - s["study"].map(s[s["csrA"] == "wild_type"].groupby("study")["ordinal"].mean())
    own = s[s["csrA"] == "csrA_mutant"].groupby("study")["relative"].mean()
    s["own_scale"] = s["relative"] / s["study"].map(own)
    groups = (s.groupby(["study", "genotype", "csrA"], sort=False)
               .agg(n=("ordinal", "size"), ordinal_mean=("ordinal", "mean"), ordinal_min=("ordinal", "min"),
                    ordinal_max=("ordinal", "max"), relative_mean=("relative", "mean"), own_scale_mean=("own_scale", "mean"), own_scale_min=("own_scale", "min"),
                    own_scale_max=("own_scale", "max"), anchor_mean=("anchor", "mean")).reset_index())
    groups.to_csv(out / "axis_csrA_groups.tsv", sep="\t", index=False, float_format="%.3f")
    print(groups.to_string(index=False, float_format="%.2f"), file=sys.stderr)

    # mutant minus wild type within each study, for the bundle and for every seed
    seed_file = out / "axis_csrA_seed_scores.tsv"
    per_seed = pd.read_csv(seed_file, sep="\t", index_col=0, dtype={0: str}) if seed_file.exists() else pd.DataFrame(index=scores.index)
    rows = []
    for g, d in s[s["csrA"] != ""].groupby("study", sort=False):
        mut, wt = d.index[d["csrA"] == "csrA_mutant"], d.index[d["csrA"] == "wild_type"]
        diff = per_seed.loc[mut].mean() - per_seed.loc[wt].mean()
        rows.append({"study": g, "n_wild_type": len(wt), "n_csrA_mutant": len(mut),
                     "difference": scores.loc[mut, "ordinal"].mean() - scores.loc[wt, "ordinal"].mean(),
                     "seeds": len(diff), "seeds_mutant_higher": int((diff > 0).sum()),
                     "seed_median": diff.median(), "seed_min": diff.min(), "seed_max": diff.max()})
    within = pd.DataFrame(rows)
    within.to_csv(out / "axis_csrA_by_study.tsv", sep="\t", index=False, float_format="%.3f")
    print(within.to_string(index=False, float_format="%.2f"), file=sys.stderr)

    studies = list(dict.fromkeys(s["study"]))
    n = [s.loc[s["study"] == g, "genotype"].nunique() for g in studies]
    fig, axs = plt.subplots(len(studies), 1, figsize=(6.5, 0.27 * sum(n) + 0.9 * len(studies) + 0.6), sharex=True,
                            gridspec_kw={"height_ratios": [k + 1.5 for k in n]})
    for ax, g in zip(axs, studies):
        d = s[s["study"] == g]
        order = list(dict.fromkeys(d["genotype"]))
        for y, name in enumerate(order):
            r = d[d["genotype"] == name]
            fitted = r["csrA"].iloc[0]
            ax.scatter(r["own_scale"], [y] * len(r), s=34, zorder=3, edgecolor=COLORS[fitted], linewidth=1.2,
                       facecolor=COLORS[fitted] if fitted else "white")
        ax.axvline(0, color="0.8", lw=0.8, zorder=1)
        ax.axvline(1, color="0.8", lw=0.8, zorder=1)
        ax.set_yticks(range(len(order)), order, fontsize=8)
        ax.set_ylim(len(order) - 0.4, -0.6)
        ax.set_title(f"{g} ({d['strain'].iloc[0]})", fontsize=9, loc="left")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="x", labelsize=8)
    axs[-1].set_xlabel("csrA axis, fitted on the other two studies,\non the study's own scale (0 = its wild type, 1 = its csrA mutant)", fontsize=8.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(out / f"axis_fig_axis_csrA_groups.{ext}", dpi=200)
