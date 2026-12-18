"""atlas/figures_fig_atlas_vs_single_study: the tables of scripts/compare.py as one figure. A column per condition, a row per
measure; one point per held-out study (for a single-study source: the mean over the other studies), the line is the
mean over the held-out studies, written above the panel. Every panel has the same axis, 0 to 1.

    python scripts/fig_value_added.py [--tables atlas] [--out atlas]"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conditions as cn

ap = argparse.ArgumentParser(); ap.add_argument("--tables", default="atlas"); ap.add_argument("--out", default="atlas")
a = ap.parse_args()
T, OUT = Path(a.tables), Path(a.out)
OUT.mkdir(parents=True, exist_ok=True)
TITLES = {"temperature": "temperature", "phase": "growth phase", "oxygen": "oxygen"}
COL = {"single": "0.6", "meta": "#9ecae1", "atlas": "#2ca02c"}          # the points
EDGE = {"single": "0.3", "meta": "#3182bd", "atlas": "#1b7a1b"}        # the line at the mean
LAB = {"single": "one other\nstudy\n(DESeq2)", "meta": "meta-analysis\nof the other\nstudies", "atlas": "atlas"}
YLIM = (-0.05, 1.05)                     # the same in every panel: 0 to 1 with a little room at both ends
ROWS = [("r", "A. Genes: correlation with the held-out\nstudy's own fold changes", YLIM),
        ("direction_on_strong_genes", "A. Genes: share of the held-out study's\nstrong genes with the right direction", YLIM),
        ("no_control", "B. Samples: AUROC against the other\nstudies' samples (no matched control)", YLIM),
        ("confound", "C. Specificity: |r| with another variable\namong baseline samples (lower is better)", YLIM)]


def tidy(name):
    g = pd.read_csv(T / f"tables_{name}_genes.tsv", sep="\t", keep_default_na=False)
    s = pd.read_csv(T / f"tables_{name}_samples.tsv", sep="\t", keep_default_na=False)
    sp = pd.read_csv(T / f"tables_{name}_specificity.tsv", sep="\t", keep_default_na=False)
    for c in ("r", "direction_on_strong_genes"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    acols = [c for c in s.columns if c.startswith("auroc_") and c != "auroc_within_study"]
    s["no_control"] = s[acols].apply(pd.to_numeric, errors="coerce").mean(axis=1)            # the directions a study has
    sp["confound"] = sp[[c for c in sp.columns if c.startswith("r_")]].apply(pd.to_numeric, errors="coerce").abs().max(axis=1)
    atlas = [x for x in s.arm.unique() if x.startswith("atlas") and "within-study" not in x][0]
    key_g = {"single": "single", "meta": "meta", "atlas model": "atlas"}
    key_s = {"single": "single", "meta signature": "meta", atlas: "atlas"}
    A = g[g.arm.isin(key_g)].assign(src=lambda d: d.arm.map(key_g)).groupby(["src", "held_out"])[["r", "direction_on_strong_genes"]].mean()
    B = s[s.arm.isin(key_s)].assign(src=lambda d: d.arm.map(key_s)).groupby(["src", "held_out"])["no_control"].mean()
    C = sp[sp.arm.isin(key_s)].assign(src=lambda d: d.arm.map(key_s)).groupby(["src", "held_out"])["confound"].mean()
    return A, B, C, g.gse.nunique() if "gse" in g else g.held_out.nunique()


names = [n for n in cn.CONDITIONS if (T / f"tables_{n}_genes.tsv").exists()]
fig, axes = plt.subplots(len(ROWS), len(names), figsize=(3.75 * len(names) + 0.6, 14), sharey="row", squeeze=False)
rng = np.random.default_rng(0)
med = []
for j, name in enumerate(names):
    A, B, C, n_studies = tidy(name)
    for i, (key, ylabel, ylim) in enumerate(ROWS):
        ax = axes[i, j]
        src = A[key] if key in ("r", "direction_on_strong_genes") else (B if key == "no_control" else C)
        for k, arm in enumerate(("single", "meta", "atlas")):
            v = src[arm].dropna().to_numpy()
            ax.scatter(k + rng.uniform(-0.16, 0.16, len(v)), v, s=18, color=COL[arm], edgecolors="k", linewidths=0.4, alpha=0.9, zorder=3)
            ax.hlines(np.mean(v), k - 0.31, k + 0.31, color=EDGE[arm], lw=2.5, zorder=4)
            ax.text(k, 1.015, f"{np.mean(v):.2f}", ha="center", va="bottom", fontsize=9, transform=ax.get_xaxis_transform(), clip_on=False)
            med.append({"condition": name, "measure": key, "source": arm, "mean": np.mean(v), "min": v.min(), "max": v.max(), "n": len(v)})
        if key == "direction_on_strong_genes":
            ax.axhline(0.5, color="k", ls=":", lw=1)
        ax.set_ylim(*ylim); ax.set_yticks(np.arange(0, 1.01, 0.2)); ax.set_xlim(-0.6, 2.6); ax.set_xticks(range(3))
        ax.set_xticklabels([LAB[x] for x in ("single", "meta", "atlas")] if i == len(ROWS) - 1 else [], fontsize=8.5)
        ax.grid(alpha=0.25, axis="y")
        if j == 0:
            ax.set_ylabel(ylabel, fontsize=9.5)
        if i == 0:
            ax.set_title(f"{TITLES[name]}\n({n_studies} studies)", fontsize=11, pad=20)
fig.suptitle("Each study held out in turn as the new study; everything that predicts it is made without it\n"
             "(atlas: the model's decoder for genes; its call or axis for samples and specificity)", fontsize=10.5)
fig.subplots_adjust(left=0.10 if len(names) < 4 else 0.075, right=0.985, top=0.895, bottom=0.065, hspace=0.24, wspace=0.07)
for ext in ("png", "pdf"):
    fig.savefig(OUT / f"figures_fig_atlas_vs_single_study.{ext}", dpi=160)
pd.DataFrame(med).to_csv(OUT / "figures_fig_atlas_vs_single_study.tsv", sep="\t", index=False, float_format="%.3f")
print(pd.DataFrame(med).pivot_table(index=["measure", "source"], columns="condition", values="mean")[names].round(2).to_string())
