"""Figure of `ecoli_atlas drivers`: the genes with the largest attributions of one contrast."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .plotting import GREY, change_colours, range_bars, savefig


UP, DOWN = "#b2182b", "#2166ac"
CHANGE_LIMIT = 3.0          # log2 fold change at which a bar has the full colour


def fig_drivers(table: pd.DataFrame, head: str, low: str, high: str, out_dir, formats, top: int = 25,
                label: str = "symbol", name: str = "drivers", stem: str | None = None, file: str | None = None) -> None:
    """The genes whose change moves the score most towards the high class. Left: those that are
    higher in the high class; right: those that are lower. Bars are the attribution, coloured by the
    change in the data (red: higher in the high class, blue: lower; the deeper the larger the log2 fold
    change, full colour at ``CHANGE_LIMIT``); the number beside a bar is that fold change. With several
    seeds the bar is the mean. The capped line is the 2.5% to 97.5% range of the attribution when the
    seeds and the studies are drawn again together (``joint_lo``, ``joint_hi``); without those columns
    it is the standard deviation over the seeds. Whether a range holds 0 is read off the line."""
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
        colours, mappable = change_colours(sub["log2fc"], CHANGE_LIMIT)
        ax.barh(y, sub["attribution"], color=colours if len(sub) else color, height=0.75, edgecolor="0.35", linewidth=0.4)
        end = sub["attribution"].to_numpy(dtype=float)
        if joint:
            lo_, hi_ = sub["joint_lo"].to_numpy(dtype=float), sub["joint_hi"].to_numpy(dtype=float)
            range_bars(ax, y, lo_, hi_)
            end = np.maximum(end, hi_)
        elif "attribution_sd" in sub.columns:
            ax.errorbar(sub["attribution"], y, xerr=sub["attribution_sd"], fmt="none", ecolor="black", elinewidth=0.8, capsize=2.5)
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
    fig.tight_layout()
    bar = fig.colorbar(mappable, ax=list(axes), shrink=0.5, pad=0.02, extend="both")
    bar.set_label(f"log2 change in the data, {low} → {high}", fontsize=10)
    savefig(fig, out_dir, file or (f"{name}_{stem}" if stem else f"{name}_{head}_{low}_to_{high}"), formats)      # file: the whole file stem
