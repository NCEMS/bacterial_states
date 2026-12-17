"""Figures of `drivers --modules`: the curated modules that move a score most, one figure per source (regulons,
iModulons, pathways, ...)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..gsea import database_of
from .plotting import GREY, savefig

UP, DOWN = "#b2182b", "#2166ac"


def fig_modules(table: pd.DataFrame, title: str, high: str, low: str, out_dir, name: str, formats, top: int = 20,
                namespaces=None, value: str = "z_net", colours: str | None = None, xlabel: str = "z of the module's attribution",
                draws: str = "seed and study draws") -> None:
    """One figure per source (``namespaces`` restricts them), ``<name>_<source>``: the ``top`` modules of the source by
    |z_net|, bar = z_net, red when the module moves the score more towards ``high`` than random sets of its size do
    (z_net > 0), blue less (towards ``low``; the raw ``net`` is positive for most modules, since the attributions add
    up to the score difference). The line on a bar is the 2.5% to 97.5% range of the module's attribution when the
    seeds and the studies are drawn again together, on the scale of z (``z_lo``, ``z_hi``; the random sets held
    fixed); a bar whose range holds 0 is drawn pale. No module is left out. ``value`` names the column of the bars
    (``z`` for `ecoli_atlas responses`), ``colours`` what red and blue mean there, ``xlabel`` and ``draws`` the texts."""
    import matplotlib.pyplot as plt
    for ns in [x for x in (namespaces or sorted(table["source"].unique())) if (table["source"] == x).any()]:
        sub = table[table["source"] == ns].head(top)
        fig, ax = plt.subplots(figsize=(11.0, 0.3 * max(len(sub), 1) + 2.2))
        y = np.arange(len(sub))[::-1]
        bars = ax.barh(y, sub[value], color=[UP if v > 0 else DOWN for v in sub[value]], height=0.75)
        if {"z_lo", "z_hi"} <= set(sub.columns) and sub["z_lo"].notna().all():
            ax.hlines(y, sub["z_lo"], sub["z_hi"], color="black", lw=0.8)
            for bar, lo_, hi_ in zip(bars, sub["z_lo"], sub["z_hi"]):          # pale: the range holds 0
                bar.set_alpha(0.35 if lo_ <= 0 <= hi_ else 1.0)
        ax.set_yticks(y)
        ax.set_yticklabels([f"{database_of(ns_)}:{n} ({s})" for ns_, n, s in zip(sub["namespace"], sub["name"], sub["size"])], fontsize=9)
        ax.set_ylim(-0.6, len(sub) - 0.4)
        ax.axvline(0, color=GREY, lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="both", width=0.8, length=3)
        ax.tick_params(axis="x", labelsize=9)
        for side in ("left", "bottom"):
            ax.spines[side].set_linewidth(0.8)
        ax.set_xlabel(xlabel, fontsize=10)
        ax.set_title(f"{title}: {ns}\nz against random sets of the same size; {colours or f'red: towards {high}, blue: towards {low}'};\n"
                     f"line: 2.5% to 97.5% of the {draws}; pale: the line holds 0", fontsize=10.5)
        fig.tight_layout()
        savefig(fig, out_dir, f"{name}_{ns}", formats)
