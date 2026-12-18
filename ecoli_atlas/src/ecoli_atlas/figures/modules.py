"""Figures of `drivers --modules`: the curated modules that move a score most, one figure per source (regulons,
iModulons, pathways, ...)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..gsea import database_of
from .plotting import GREY, change_colours, range_bars, savefig

UP, DOWN = "#b2182b", "#2166ac"
CHANGE_LIMIT = 2.0          # mean log2 fold change of a module's members at which its bar has the full colour


def fig_modules(table: pd.DataFrame, title: str, high: str, low: str, out_dir, name: str, formats, top: int = 20,
                namespaces=None, value: str = "z_net", colours: str | None = None, xlabel: str = "z of the module's attribution",
                draws: str = "seed and study draws") -> None:
    """One figure per source (``namespaces`` restricts them), ``<name>_<source>``: the ``top`` modules of the source by
    |z_net|, bar = z_net: to the right when the module moves the score more towards ``high`` than random sets of its
    size do, to the left less (towards ``low``; the raw ``net`` is positive for most modules, since the attributions add
    up to the score difference). The colour of a bar is the change of the module's members in the data
    (``mean_log2fc``: red higher in ``high``, blue lower, the deeper the larger, full colour at ``CHANGE_LIMIT``), so a
    bar to the right in blue is a module whose fall moves the score towards ``high``. The capped line is the 2.5% to
    97.5% range of the module's attribution when the seeds and the studies are drawn again together, on the scale of z
    (``z_lo``, ``z_hi``; the random sets held fixed); whether it holds 0 is read off the line. No module is left out.
    ``value`` names the column of the bars (``z`` for `ecoli_atlas responses`, where the bar is itself the change and is
    coloured by its sign), ``colours`` what red and blue mean there, ``xlabel`` and ``draws`` the texts."""
    import matplotlib.pyplot as plt
    for ns in [x for x in (namespaces or sorted(table["source"].unique())) if (table["source"] == x).any()]:
        sub = table[table["source"] == ns].head(top)
        fig, ax = plt.subplots(figsize=(11.0, 0.3 * max(len(sub), 1) + 2.2))
        y = np.arange(len(sub))[::-1]
        by_change = colours is None and "mean_log2fc" in sub.columns and sub["mean_log2fc"].notna().any()
        mappable = None
        if by_change:                                   # the members' change in the data
            bar_colours, mappable = change_colours(sub["mean_log2fc"], CHANGE_LIMIT)
        else:                                           # the bar is itself the change: its sign
            bar_colours = [UP if v > 0 else DOWN for v in sub[value]]
        ax.barh(y, sub[value], color=bar_colours, height=0.75, edgecolor="0.35", linewidth=0.4)
        if {"z_lo", "z_hi"} <= set(sub.columns) and sub["z_lo"].notna().all():
            range_bars(ax, y, sub["z_lo"].to_numpy(dtype=float), sub["z_hi"].to_numpy(dtype=float))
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
        what = colours or (f"right: towards {high}, left: towards {low}; colour: the members' change in the data" if by_change
                           else f"red: towards {high}, blue: towards {low}")
        ax.set_title(f"{title}: {ns}\nz against random sets of the same size; {what};\nline: 2.5% to 97.5% of the {draws}", fontsize=10.5)
        fig.tight_layout()
        if mappable is not None:
            bar = fig.colorbar(mappable, ax=ax, shrink=0.6, pad=0.02, extend="both")
            bar.set_label(f"mean log2 change of the members, {low} → {high}", fontsize=9)
        savefig(fig, out_dir, f"{name}_{ns}", formats)
