"""Every carbon source on the quality axis: overview_fig_quality_by_compound and overview_quality_by_compound.tsv.

The axis is fitted on glucose cultures (1) against cultures on the poor sources of carbon_common.CORE_POOR (0); every
other compound is only scored. One row per compound, every exponential culture of a wild-type or reference strain in
defined minimal medium at its score (scored by a fit without its study), the median as a bar; rows from the highest to
the lowest median. The table has, per compound: samples, studies, median, quartiles, and whether it was fitted.

    python scripts/overview.py ATLAS_DIR"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from carbon_common import CORE_POOR

if __name__ == "__main__":
    out = Path(sys.argv[1])
    m = pd.read_csv(out / "axis_metadata_carbon.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("GSM")
    s = pd.read_csv(out / "axis_quality_scores.tsv", sep="\t", index_col=0, keep_default_na=False, dtype={0: str})
    s.index = s.index.astype(str)
    t = m.reindex(s.index).assign(score=pd.to_numeric(s["ordinal"], errors="coerce"))
    keep = ((t["medium_class"] == "defined_minimal") & t["growth_phase"].isin(["early_exponential", "mid_exponential"]) & (t["treated"] == "false")
            & (t["standard_rnaseq"] == "true") & t["genotype_class"].isin(["wild_type", "reference"]) & t["score"].notna())
    t = t[keep].copy()
    t["compound"] = np.where(t["carbon_compound"] != "", t["carbon_compound"], np.where(t["carbon_source"] == "mixed", "mixture", "not stated"))
    role = lambda c: "fitted: glucose" if c == "glucose" else ("fitted: poor" if c in CORE_POOR else "only scored")
    tab = t.groupby("compound")["score"].agg(samples="size", median="median", q25=lambda v: v.quantile(0.25), q75=lambda v: v.quantile(0.75))
    tab["studies"] = t.groupby("compound")["GSE"].nunique()
    tab["role"] = [role(c) for c in tab.index]
    tab = tab.sort_values("median", ascending=False)[["role", "samples", "studies", "median", "q25", "q75"]]
    tab.to_csv(out / "overview_quality_by_compound.tsv", sep="\t", float_format="%.3f")
    print(tab.round(2).to_string(), file=sys.stderr)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colour = {"fitted: glucose": "#1f77b4", "fitted: poor": "#d62728", "only scored": "0.35"}
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(8.6, 0.33 * len(tab) + 1.9))
    for y, (c, r) in enumerate(tab.iterrows()):
        v = t.loc[t["compound"] == c, "score"].to_numpy()
        ax.scatter(v, y + rng.uniform(-0.18, 0.18, len(v)), s=10 if len(v) > 60 else 22, color=colour[r["role"]], alpha=0.45 if len(v) > 60 else 0.85, lw=0, zorder=3)
        ax.plot([r["median"]] * 2, [y - 0.32, y + 0.32], color="k", lw=1.6, zorder=4)
    for x in (0, 1):
        ax.axvline(x, color="0.75", lw=0.8, zorder=1)
    ax.set_yticks(range(len(tab)), [f"{c}  ({int(r.samples)} in {int(r.studies)})" for c, r in tab.iterrows()], fontsize=9)
    for tick, (_, r) in zip(ax.get_yticklabels(), tab.iterrows()):
        tick.set_color(colour[r["role"]])
    ax.set_ylim(len(tab) - 0.5, -0.5)
    ax.set_xlabel("carbon-source quality score\n(0: median of the fitted poor sources, 1: median of the glucose cultures)", fontsize=10)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in colour.items()], fontsize=8.5, frameon=False,
              loc="upper left", bbox_to_anchor=(1.01, 1.0))
    ax.set_title("Every stated carbon source on the quality axis\n(wild-type and reference strains, minimal medium, exponential;\nsamples in studies; every culture scored by a fit without its study)", fontsize=9.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(out / f"overview_fig_quality_by_compound.{ext}", dpi=170)
