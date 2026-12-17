"""Figure of `ecoli_atlas drivers`: the genes with the largest attributions of one contrast."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .plotting import GREY, savefig


UP, DOWN = "#b2182b", "#2166ac"


def fig_drivers(table: pd.DataFrame, head: str, low: str, high: str, out_dir, formats, top: int = 25,
                label: str = "symbol", name: str = "drivers", stem: str | None = None) -> None:
    """The genes whose change moves the score most towards the high class. Left: those that are
    higher in the high class; right: those that are lower. Bars are the attribution; the number
    beside a bar is the log2 fold change in the data. With several seeds the bar is the mean. The line
    is the 2.5% to 97.5% range of the attribution when the seeds and the studies are drawn again
    together (``joint_lo``, ``joint_hi``), and a bar whose range holds 0 is drawn pale. Without those
    columns the line is the standard deviation over the seeds and a row that is among the top rows in
    fewer than three of four seeds is pale."""
    import matplotlib.pyplot as plt
    pos = table[table["attribution"] > 0]
    parts = [(pos[pos["direction"] == "up"].head(top), f"higher in {high}", UP),
             (pos[pos["direction"] == "down"].head(top), f"lower in {high}", DOWN)]
    n = max(len(p[0]) for p in parts)
    fig, axes = plt.subplots(1, 2, figsize=(14, max(4.0, 0.34 * n + 1.8)))
    joint = {"joint_lo", "joint_hi"} <= set(table.columns)
    shown = pd.concat([p[0] for p in parts])
    xmax = float(pos["attribution"].max()) if len(pos) else 1.0
    if joint and len(shown):                                       # room for the whole range of every row drawn
        xmax = max(xmax, float(shown["joint_hi"].max()))
    xmin = min(0.0, float(shown["joint_lo"].min())) if joint and len(shown) else 0.0
    for ax, (sub, title, color) in zip(axes, parts):
        names = sub[label] if label in sub.columns else sub["feature"]
        if "feature" in sub.columns:
            names = names.where(names != "", sub["feature"])
        y = np.arange(len(sub))[::-1]
        if joint:                                                   # pale: the range of the seed and study draws holds 0
            solid = ~((sub["joint_lo"] <= 0) & (sub["joint_hi"] >= 0)).to_numpy()
        else:
            solid = np.ones(len(sub), bool) if "seeds_in_top" not in sub.columns else (sub["seeds_in_top"] >= 0.75 * sub["n_seeds"]).to_numpy()
        ax.barh(y, sub["attribution"], color=color, height=0.75, alpha=None)
        for bar, ok in zip(ax.patches[-len(sub):] if len(sub) else [], solid):
            bar.set_alpha(1.0 if ok else 0.35)
        end = sub["attribution"].to_numpy(dtype=float)
        if joint:
            lo_, hi_ = sub["joint_lo"].to_numpy(dtype=float), sub["joint_hi"].to_numpy(dtype=float)
            ax.hlines(y, lo_, hi_, color="black", lw=0.8)
            end = np.maximum(end, hi_)
        elif "attribution_sd" in sub.columns:
            ax.errorbar(sub["attribution"], y, xerr=sub["attribution_sd"], fmt="none", ecolor="black", elinewidth=0.8)
            end = end + sub["attribution_sd"].to_numpy(dtype=float)
        for yi, a, fc in zip(y, end, sub["log2fc"]):               # the fold change beyond the end of the line
            ax.text(a + 0.01 * xmax, yi, f"{fc:+.1f}", va="center", fontsize=9, color=GREY)
        ax.set_yticks(y)
        ax.set_yticklabels(names, fontsize=11, style="italic")
        ax.set_xlim(xmin, 1.15 * xmax)
        if xmin < 0:
            ax.axvline(0, color=GREY, lw=0.8)
        ax.xaxis.set_major_locator(plt.MaxNLocator(5))
        ax.set_title(title, fontsize=14)
        ax.set_xlabel(f"attribution to the {head} score ({low} → {high})", fontsize=12)
        ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, out_dir, f"fig_{name}_{stem}" if stem else f"fig_{name}_{head}_{low}_to_{high}", formats)
