"""Overview pictures of the heat-shock axis (the fit over the four studies, axis_heat_* in the same folder). Written to the output directory:

  overview_fig_heat_axis_by_study   one row per matched pair (`heat_pair` of scripts/heat_levels.py) with its temperatures: every
                           control and heated sample at its score (scored by a fit without its study), the two medians
                           joined by an arrow. The scores are on one scale for all studies (0 and 1: the medians of the
                           control and the heated samples).
  overview_fig_heat_score_by_time   the heated samples of the studies that state the length of the exposure: score against minutes
  overview_heat_scores.tsv  the samples of the pictures: study, pair, level, temperature, minutes, score

    python scripts/overview.py ATLAS_DIR OUT_DIR METADATA_HEAT_TSV"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

LEVELS = ("control", "heat")


def temperature_label(d: pd.DataFrame) -> str:
    def value(level):
        v = sorted(set(d.loc[(d["level"] == level) & (d["temperature"] != ""), "temperature"]))
        return ", ".join(v) if v else "?"
    mins = sorted(set(pd.to_numeric(d.loc[d["level"] == "heat", "minutes"], errors="coerce").dropna().astype(int)))
    time = f", {mins[0]} min" if len(mins) == 1 else (f", {mins[0]} to {mins[-1]} min" if mins else ", time not given")
    return f"{value('control')} to {value('heat')} °C{time}"


if __name__ == "__main__":
    axes, out = Path(sys.argv[1]), Path(sys.argv[2])
    meta = pd.read_csv(sys.argv[3], sep="\t", dtype=str, keep_default_na=False).set_index("GSM")
    import matplotlib.pyplot as plt
    from ecoli_atlas.figures.plotting import BLUE, RED, apply_style, savefig
    apply_style()
    out.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(axes / "axis_heat_scores.tsv", sep="\t", index_col=0, keep_default_na=False, dtype={0: str})
    s["ordinal"] = pd.to_numeric(s["ordinal"], errors="coerce")
    t = s.loc[s["category"] != "", ["gse", "category"]].rename(columns={"category": "level"})
    t["pair"], t["temperature"], t["minutes"] = (meta[c].reindex(t.index) for c in ("heat_pair", "heat_temperature", "heat_minutes"))
    t["score"] = s["ordinal"].reindex(t.index)
    t.rename_axis("sample").to_csv(out / "overview_heat_scores.tsv", sep="\t", float_format="%.4g")
    colour = dict(zip(LEVELS, (BLUE, RED)))
    step = t.groupby(["gse", "pair", "level"])["score"].median().unstack()
    step = (step["heat"] - step["control"]).rename("step").reset_index()
    step["study_step"] = step.groupby("gse")["step"].transform("mean")
    step = step.sort_values(["study_step", "gse", "step"]).reset_index(drop=True)
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(9.5, 0.6 * len(step) + 2.2))
    for y, p in enumerate(step["pair"]):
        med = {}
        for lev, dy in zip(LEVELS, (-0.16, 0.16)):
            v = t.loc[(t["pair"] == p) & (t["level"] == lev), "score"].to_numpy()
            ax.scatter(v, y + dy + rng.uniform(-0.07, 0.07, len(v)), s=24, color=colour[lev], alpha=0.7, lw=0, zorder=3, label=lev if y == 0 else None)
            med[lev] = float(np.median(v))
            ax.plot([med[lev]] * 2, [y + dy - 0.17, y + dy + 0.17], color=colour[lev], lw=2.6, zorder=4)
        ax.annotate("", xy=(med["heat"], y + 0.16), xytext=(med["control"], y - 0.16), zorder=2,
                    arrowprops=dict(arrowstyle="-|>", color="0.25", lw=1.2, shrinkA=0, shrinkB=0))
    for x in (0, 1):
        ax.axvline(x, color="0.6", lw=0.8, zorder=1)
    for y in range(1, len(step)):
        if step["gse"][y] != step["gse"][y - 1]:
            ax.axhline(y - 0.5, color="0.75", lw=0.8, zorder=0)
    ax.set_ylim(-0.5, len(step) - 0.5)
    ax.set_yticks(range(len(step)))
    ax.set_yticklabels([f"{p.replace(':', '  ')}\n{temperature_label(t[t['pair'] == p])}" for p in step["pair"]], fontsize=9.5)
    ax.set_xlabel("heat-shock score, all studies on one scale\n(0 and 1: medians of the control and the heated samples)", fontsize=11)
    ax.tick_params(labelsize=10)
    ax.legend(fontsize=10, loc="lower right", frameon=False, markerscale=1.4, handletextpad=0.2)
    fig.suptitle("Heat-shock axis: every matched pair, scored by a fit without its study\n(short bars and arrow: the medians; ?: not given in the record)", fontsize=12)
    fig.tight_layout()
    savefig(fig, out, "overview_fig_heat_axis_by_study", ("pdf", "png"))
    # score against the length of the exposure, where the record states it (the controls of a pair at 0 minutes)
    h = t.copy()
    h["min"] = pd.to_numeric(h["minutes"], errors="coerce")
    timed = [p for p in step["pair"] if h.loc[(h["pair"] == p) & (h["level"] == "heat"), "min"].notna().all()]
    if timed:
        fig, ax = plt.subplots(figsize=(7.5, 5.2))
        for p, c in zip(timed, plt.get_cmap("tab10").colors):
            d = h[h["pair"] == p]
            d = d.assign(min=d["min"].where(d["level"] == "heat", 0.0)).sort_values("min")
            m = d.groupby("min")["score"].median()
            ax.plot(m.index, m.values, color=c, lw=1.2, zorder=2)
            ax.scatter(d["min"], d["score"], s=34, color=c, zorder=3, label=p.replace(":", "  "))
        ax.axhline(0, color="0.6", lw=0.8, zorder=1)
        ax.axhline(1, color="0.6", lw=0.8, zorder=1)
        ax.set_xlabel("minutes at the high temperature (controls at 0)", fontsize=11)
        ax.set_ylabel("heat-shock score", fontsize=11)
        ax.tick_params(labelsize=10)
        ax.legend(fontsize=9, frameon=False)
        ax.set_title("Score against the length of the exposure (line: medians)", fontsize=12)
        fig.tight_layout()
        savefig(fig, out, "overview_fig_heat_score_by_time", ("pdf", "png"))
        r = h[(h["level"] == "heat") & h["min"].notna()]
        print(f"rank correlation of the score with the minutes of exposure over {len(r)} heated samples: {r['score'].corr(r['min'], method='spearman'):.2f}", file=sys.stderr)
    print(f"{out}/fig_heat_axis_by_study, fig_heat_score_by_time (pdf, png); heat_scores.tsv", file=sys.stderr)
