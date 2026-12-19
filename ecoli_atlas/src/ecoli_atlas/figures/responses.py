"""Figures of `ecoli_atlas responses`: the genes' change in expression along an axis, and that change beside the
drivers' attribution."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .plotting import GREY, range_bars, savefig

UP, DOWN = "#b2182b", "#2166ac"
SOURCE_COLOURS = {"regulondb": "#1b7837", "imodulon": "#762a83", "kegg": "#d95f02", "kegg_pathway": "#d95f02", "kegg_module": "#a6761d",
                  "go_biological_process": "#1f78b4", "go_molecular_function": "#6baed6", "go_cellular_component": "#08519c"}


def fig_responses(table: pd.DataFrame, title: str, high: str, out_dir, name: str, formats, top: int = 25, label: str = "symbol",
                  per: str = "class step") -> None:
    """The rows with the largest response in each direction. Left: higher in ``high``; right: lower. Bar: the
    response (log2 change per ``per`` within studies, mean of the studies); line: its 2.5% to 97.5% range when the
    studies are drawn again, with a cap at both ends. No row is left out for it."""
    import matplotlib.pyplot as plt
    parts = [(table[table["response"] > 0].sort_values("response", ascending=False).head(top), f"higher in {high}", UP),
             (table[table["response"] < 0].sort_values("response").head(top), f"lower in {high}", DOWN)]
    n = max(1, max(len(p[0]) for p in parts))
    fig, axes = plt.subplots(1, 2, figsize=(14, max(4.0, 0.34 * n + 2.0)))
    for ax, (sub, panel, color) in zip(axes, parts):
        names = sub[label].astype(str) if label in sub.columns else sub.iloc[:, 0].astype(str)
        if "feature" in sub.columns:
            names = names.where(names != "", sub["feature"])
        y = np.arange(len(sub))[::-1]
        ax.barh(y, sub["response"], color=color, height=0.75)
        range_bars(ax, y, sub["response_lo"].to_numpy(dtype=float), sub["response_hi"].to_numpy(dtype=float))
        ax.axvline(0, color=GREY, lw=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels(names, fontsize=11, style="italic")
        ax.set_ylim(-0.6, len(sub) - 0.4)
        ax.set_title(panel, fontsize=14)
        ax.set_xlabel(f"log2 change per {per}, within studies", fontsize=12)
        ax.xaxis.set_major_locator(plt.MaxNLocator(6))
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"{title}\nline: 2.5% to 97.5% of the study draws", fontsize=12)
    fig.tight_layout()
    savefig(fig, out_dir, name, formats)


def _spread_labels(ax, xs, ys, texts, colours, fontsize: float = 8.5) -> None:
    """Labels beside their points, pushed apart along y within the left and the right half so that they do not lie on
    top of each other; a thin line joins a moved label to its point."""
    y0, y1 = ax.get_ylim()
    x0, x1 = ax.get_xlim()
    gap = (y1 - y0) * 0.032
    for right in (False, True):
        idx = [i for i in range(len(xs)) if (xs[i] >= 0) == right]
        idx.sort(key=lambda i: ys[i])
        placed = []
        for i in idx:
            y = ys[i] if not placed else max(ys[i], placed[-1] + gap)
            placed.append(y)
        if not placed:
            continue
        shift = float(np.mean(np.array(placed) - np.array([ys[i] for i in idx])))       # the stack centred on its points
        shift = max(shift, placed[-1] - (y1 - gap))                                    # and inside the axes
        shift = min(shift, placed[0] - (y0 + gap))
        for i, y in zip(idx, placed):
            y -= shift
            dx = (x1 - x0) * 0.015 * (1 if right else -1)
            ax.annotate(texts[i], xy=(xs[i], ys[i]), xytext=(xs[i] + dx, y), fontsize=fontsize, color=colours[i], style="italic",
                        ha="left" if right else "right", va="center",
                        arrowprops={"arrowstyle": "-", "color": "0.6", "lw": 0.4, "shrinkA": 0, "shrinkB": 1})


def fig_response_vs_attribution(table: pd.DataFrame, title: str, high: str, low: str, out_dir, name: str, formats, n_label: int = 14,
                                label: str = "symbol", per: str = "class step") -> None:
    """Every gene (or unit) at its response (x: log2 change within studies) and the attribution of that change to the
    score (y). Above 0 the change moves the score towards ``high``, below 0 towards ``low``: the four corners are
    named. The ``n_label`` rows with the largest attribution and the ``n_label`` with the largest response are
    labelled, red when the change counts towards ``high`` and blue when it counts against."""
    import matplotlib.pyplot as plt
    t = table.dropna(subset=["attribution"])
    if not len(t):
        return
    x, y = t["response"].to_numpy(dtype=float), t["attribution"].to_numpy(dtype=float)
    names = (t[label] if label in t.columns else t.iloc[:, 0]).astype(str).to_numpy()
    if "feature" in t.columns:
        names = np.where(names == "", t["feature"].astype(str).to_numpy(), names)
    fig, ax = plt.subplots(figsize=(10.5, 8.5))
    ax.scatter(x, y, s=5, color="0.75", linewidths=0, zorder=1, rasterized=True)
    pick = list(dict.fromkeys([*np.argsort(-np.abs(y))[:n_label], *np.argsort(-np.abs(x))[:n_label]]))
    colours = [UP if y[i] > 0 else DOWN for i in pick]
    ax.scatter(x[pick], y[pick], s=18, color=colours, linewidths=0, zorder=3)
    ax.axhline(0, color=GREY, lw=0.8, zorder=2)
    ax.axvline(0, color=GREY, lw=0.8, zorder=2)
    ax.set_xlim(min(x.min(), -0.2 * x.max()) * 1.2, max(x.max(), -0.2 * x.min()) * 1.2)       # 0 inside, the corners readable
    ax.set_ylim(min(y.min(), -0.2 * y.max()) * 1.25, max(y.max(), -0.2 * y.min()) * 1.25)
    _spread_labels(ax, x[pick], y[pick], [names[i] for i in pick], colours)
    corner = {"fontsize": 10, "color": "0.25", "transform": ax.transAxes}
    ax.text(0.99, 0.99, f"higher in {high}\ncounts towards {high}", ha="right", va="top", **corner)
    ax.text(0.99, 0.01, f"higher in {high}\ncounts towards {low}", ha="right", va="bottom", **corner)
    ax.text(0.01, 0.99, f"lower in {high}\ncounts towards {high}", ha="left", va="top", **corner)
    ax.text(0.01, 0.01, f"lower in {high}\ncounts towards {low}", ha="left", va="bottom", **corner)
    ax.set_xlabel(f"response: log2 change per {per}, within studies", fontsize=12)
    ax.set_ylabel(f"attribution of the change to the score ({low} → {high})", fontsize=12)
    ax.set_title(title, fontsize=13)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    savefig(fig, out_dir, name, formats)


def fig_module_response_vs_attribution(table: pd.DataFrame, title: str, high: str, low: str, out_dir, name: str, formats,
                                       n_label: int = 12) -> None:
    """Every module at the z of its response (x: positive when its activated targets or positive-weight genes go up
    and its repressed or negative-weight ones go down in ``high``) and the z of its attribution (y: positive when it
    moves the score towards ``high`` more than random sets do), coloured by source; the modules furthest out on
    either axis are named."""
    import matplotlib.pyplot as plt
    t = table.dropna(subset=["z", "z_net"])
    if not len(t):
        return
    x, y = t["z"].to_numpy(dtype=float), t["z_net"].to_numpy(dtype=float)
    src = t["source"].astype(str).to_numpy()
    fig, ax = plt.subplots(figsize=(10.5, 8.5))
    for s in sorted(set(src)):
        m = src == s
        ax.scatter(x[m], y[m], s=14, color=SOURCE_COLOURS.get(s, "0.4"), alpha=0.6, linewidths=0, label=s, zorder=2)
    ax.axhline(0, color=GREY, lw=0.8, zorder=1)
    ax.axvline(0, color=GREY, lw=0.8, zorder=1)
    ax.set_xlim(min(x.min(), -0.2 * x.max()) * 1.2, max(x.max(), -0.2 * x.min()) * 1.2)
    ax.set_ylim(min(y.min(), -0.2 * y.max()) * 1.25, max(y.max(), -0.2 * y.min()) * 1.25)
    pick = list(dict.fromkeys([*np.argsort(-np.abs(y))[:n_label], *np.argsort(-np.abs(x))[:n_label]]))
    _spread_labels(ax, x[pick], y[pick], [str(t["name"].iloc[i])[:38] for i in pick], [SOURCE_COLOURS.get(src[i], "0.3") for i in pick])
    corner = {"fontsize": 10, "color": "0.25", "transform": ax.transAxes}
    ax.text(0.99, 0.99, f"more active in {high}\ncounts towards {high}", ha="right", va="top", **corner)
    ax.text(0.99, 0.01, f"more active in {high}\ncounts towards {low}", ha="right", va="bottom", **corner)
    ax.text(0.01, 0.99, f"less active in {high}\ncounts towards {high}", ha="left", va="top", **corner)
    ax.text(0.01, 0.01, f"less active in {high}\ncounts towards {low}", ha="left", va="bottom", **corner)
    ax.set_xlabel("z of the module's response (activated targets up, repressed targets down)", fontsize=12)
    ax.set_ylabel(f"z of the module's attribution ({low} → {high})", fontsize=12)
    ax.set_title(title, fontsize=13)
    ax.legend(frameon=False, fontsize=10, loc="center right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    savefig(fig, out_dir, name, formats)
