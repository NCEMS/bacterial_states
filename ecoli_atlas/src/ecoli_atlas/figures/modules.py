"""Figure of `drivers --modules`: the curated modules that move a score most, per source (regulons, iModulons,
pathways, ...)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..gsea import database_of
from .plotting import GREY, savefig

UP, DOWN = "#b2182b", "#2166ac"


def fig_modules(table: pd.DataFrame, title: str, high: str, low: str, out_dir, name: str, formats, top: int = 10,
                namespaces=None) -> None:
    """One panel per source (``namespaces`` restricts them), one below the other on the same x axis (the range of all
    bars drawn, so that the sources can be compared): the ``top`` modules by |z_net|, bar = z_net, red when the module
    moves the score more towards ``high`` than random sets of its size do (z_net > 0), blue less (towards ``low``; the
    raw ``net`` is positive for nearly every module, since the attributions add up to the score difference); drawn pale
    when it is among the top modules in fewer than 3 of 4 study draws."""
    import matplotlib.pyplot as plt
    nss = [ns for ns in (namespaces or sorted(table["source"].unique())) if (table["source"] == ns).any()]
    if not nss:
        return
    subs = [table[table["source"] == ns].head(top) for ns in nss]
    rows = [max(len(s), 1) for s in subs]
    fig, axes = plt.subplots(len(nss), 1, figsize=(11.0, 0.3 * sum(rows) + 0.75 * len(nss) + 1.5), squeeze=False, sharex=True,
                             gridspec_kw={"height_ratios": rows})
    z = np.concatenate([s["z_net"].to_numpy(dtype=float) for s in subs] + [np.zeros(1)])
    lo, hi = float(np.nanmin(z)), float(np.nanmax(z))
    pad = 0.04 * ((hi - lo) or 1.0)
    for ax, ns, sub in zip(axes[:, 0], nss, subs):
        y = np.arange(len(sub))[::-1]
        bars = ax.barh(y, sub["z_net"], color=[UP if v > 0 else DOWN for v in sub["z_net"]], height=0.75)
        for bar, b in zip(bars, sub["boot_in_top"]):
            bar.set_alpha(1.0 if b >= 0.75 else 0.35)
        ax.set_yticks(y)
        ax.set_yticklabels([f"{database_of(ns_)}:{n} ({s})" for ns_, n, s in zip(sub["namespace"], sub["name"], sub["size"])], fontsize=9)
        ax.set_ylim(-0.6, len(sub) - 0.4)
        ax.axvline(0, color=GREY, lw=0.8)
        ax.set_title(ns, fontsize=11, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="both", width=0.8, length=3)
        for side in ("left", "bottom"):
            ax.spines[side].set_linewidth(0.8)
    axes[-1, 0].set_xlim(lo - pad, hi + pad)
    axes[-1, 0].set_xlabel("z of the module's attribution", fontsize=10)
    axes[-1, 0].tick_params(axis="x", labelsize=9)
    fig.suptitle(f"{title}\nz against random sets of the same size; red: towards {high}, blue: towards {low};\n"
                 "pale: not stable over study draws", fontsize=10.5)
    fig.tight_layout()
    savefig(fig, out_dir, name, formats)
