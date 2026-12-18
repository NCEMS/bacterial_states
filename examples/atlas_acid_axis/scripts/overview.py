"""Overview pictures of the acid axis: where every pair's acid and neutral samples lie on the axis, and the score
against the pH of the culture. Written to the output directory:

  overview_fig_acid_axis_by_study   one row per matched pair (a strain's acid samples and its own neutral samples, `acid_pair`
                           of scripts/acid_levels.py) with the pH of its neutral and acid cultures: every sample at
                           its score (scored by a fit without its study), the two medians joined by an arrow. The
                           scores are on one scale for all studies (0 and 1: the medians of the neutral and the acid
                           samples), so the picture also shows where a pair lies as a whole.
  overview_fig_acid_score_by_pH     every sample at its score (x) and the pH of its culture (y), coloured by study; cultures
                           whose pH the GEO record does not give are drawn at pH 7 as triangles
  overview_acid_score_by_pH.tsv     the samples of the picture: study, pair, level, pH, the score
  overview_acid_by_study.tsv        per study: samples, the acid samples' median score minus the neutral samples', the
                           share of acid-neutral pairs in the right order, and the number of seeds in which the acid
                           samples are higher

The axis is the one `ecoli_atlas axes` fitted over the five studies (axis_acid_* in the same folder).

    python scripts/overview.py ATLAS_DIR OUT_DIR METADATA_ACID_TSV"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FITS = {"between": "the acid axis"}       # one fit: the axis of the example
LEVELS = ("neutral", "acid")
PH_UNSTATED = 7.0       # where a culture without a stated pH is drawn (minimal glucose media, nominally neutral)


def read_scores(axes: Path, fit: str) -> pd.DataFrame:
    s = pd.read_csv(axes / "axis_acid_scores.tsv", sep="\t", index_col=0, keep_default_na=False, dtype={0: str})
    s["ordinal"] = pd.to_numeric(s["ordinal"], errors="coerce")
    return s


def sample_table(scores: dict, meta: pd.DataFrame) -> pd.DataFrame:
    """The fitted samples: study, pair, level, pH (NaN where not stated) and the score."""
    b = scores["between"]
    t = b.loc[b["category"] != "", ["gse", "category"]].rename(columns={"category": "level"})
    t["pair"] = meta["acid_pair"].reindex(t.index)
    t["pH"] = pd.to_numeric(meta["acid_pH"].reindex(t.index), errors="coerce")
    for fit in FITS:
        t[fit] = scores[fit]["ordinal"].reindex(t.index)
    return t


def by_study(s: pd.DataFrame, axes: Path) -> pd.DataFrame:
    """Per study: the step from neutral to acid on the axis (medians: the axis is scaled on them), the share of
    acid-neutral pairs in the right order, and in how many seeds the acid samples are higher (with `axes --seeds`)."""
    f = axes / "axis_acid_seed_scores.tsv"
    seeds = pd.read_csv(f, sep="\t", index_col=0, dtype={0: str}) if f.exists() else None
    rows = []
    for g, d in s[s["category"] != ""].groupby("gse"):
        a, n = d.index[d["category"] == "acid"], d.index[d["category"] == "neutral"]
        row = {"study": g, "n_acid": len(a), "n_neutral": len(n),
               "acid_minus_neutral": d.loc[a, "ordinal"].median() - d.loc[n, "ordinal"].median(),
               "pairs_in_order": (d.loc[a, "ordinal"].to_numpy()[:, None] > d.loc[n, "ordinal"].to_numpy()[None, :]).mean()}
        if seeds is not None:
            diff = seeds.loc[a].median() - seeds.loc[n].median()
            row |= {"seeds": len(diff), "seeds_acid_higher": int((diff > 0).sum())}
        rows.append(row)
    return pd.DataFrame(rows).set_index("study")


def ph_label(d: pd.DataFrame) -> str:
    """'pH 7.6 to 5.8, 4.4' for the samples of one pair ('?' where the record gives no pH)"""
    def values(level):
        v = sorted(d.loc[d["level"] == level, "pH"].dropna().unique(), reverse=True)
        return ", ".join(f"{x:g}" for x in v) if v else "?"
    return f"pH {values('neutral')} to {values('acid')}"


def fig_axis_by_pair(t: pd.DataFrame, out: Path, formats) -> None:
    import matplotlib.pyplot as plt
    from ecoli_atlas.figures.plotting import BLUE, RED, savefig
    colour = dict(zip(LEVELS, (BLUE, RED)))
    step = t.groupby(["gse", "pair", "level"])["between"].median().unstack()
    step = (step["acid"] - step["neutral"]).rename("step").reset_index()
    # studies by their mean step (largest on top), the pairs of a study together
    step["study_step"] = step.groupby("gse")["step"].transform("mean")
    step = step.sort_values(["study_step", "gse", "step"]).reset_index(drop=True)
    rng = np.random.default_rng(0)
    fig, axs = plt.subplots(1, len(FITS), figsize=(9.5, 0.55 * len(step) + 2.2), sharey=True, squeeze=False)
    axs = axs[0]
    for ax, (fit, title) in zip(axs, FITS.items()):
        col = fit
        for y, p in enumerate(step["pair"]):
            means = {}                  # the medians of the two levels: the axis is scaled on medians
            for lev, dy in zip(LEVELS, (-0.16, 0.16)):
                v = t.loc[(t["pair"] == p) & (t["level"] == lev), col].to_numpy()
                ax.scatter(v, y + dy + rng.uniform(-0.07, 0.07, len(v)), s=24, color=colour[lev], alpha=0.7, lw=0, zorder=3,
                           label=lev if y == 0 else None)
                means[lev] = float(np.median(v))
                ax.plot([means[lev]] * 2, [y + dy - 0.17, y + dy + 0.17], color=colour[lev], lw=2.6, zorder=4)
            ax.annotate("", xy=(means["acid"], y + 0.16), xytext=(means["neutral"], y - 0.16), zorder=2,
                        arrowprops=dict(arrowstyle="-|>", color="0.25", lw=1.2, shrinkA=0, shrinkB=0))
        ax.axvline(0, color="0.6", lw=0.8, zorder=1)
        if fit == "between":
            ax.axvline(1, color="0.6", lw=0.8, zorder=1)
        for y in range(1, len(step)):                   # a line between studies
            if step["gse"][y] != step["gse"][y - 1]:
                ax.axhline(y - 0.5, color="0.75", lw=0.8, zorder=0)
        ax.set_ylim(-0.5, len(step) - 0.5)
        ax.set_title(title, fontsize=13)
        ax.set_xlabel("acid score, all studies on one scale\n(0 and 1: medians of the neutral and the acid samples)" if fit == "between"
                      else "acid score against the pair's own neutral samples (0)", fontsize=11)
        ax.tick_params(labelsize=10)
    axs[0].set_yticks(range(len(step)))
    axs[0].set_yticklabels([f"{p.replace(':', '  ')}\n{ph_label(t[t['pair'] == p])}" for p in step["pair"]], fontsize=9.5)
    axs[0].legend(fontsize=10, loc="lower right", frameon=False, markerscale=1.4, handletextpad=0.2)
    fig.suptitle("Acid axis: every matched pair, scored by a fit without its study\n(short bars and arrow: the medians; "
                 "?: pH not given in the record)", fontsize=12)
    fig.tight_layout()
    savefig(fig, out, "overview_fig_acid_axis_by_study", formats)


def fig_score_by_ph(t: pd.DataFrame, out: Path, formats) -> dict:
    """Score against pH; returns the rank correlations over the samples with a stated pH"""
    import matplotlib.pyplot as plt
    from scipy.stats import spearmanr
    from ecoli_atlas.figures.plotting import savefig
    studies = sorted(t["gse"].unique())
    colour = dict(zip(studies, plt.get_cmap("tab10").colors))
    stats = {}
    fig, axs = plt.subplots(1, len(FITS), figsize=(9.0, 6.2), sharey=True, squeeze=False)
    axs = axs[0]
    for ax, (fit, title) in zip(axs, FITS.items()):
        for g in studies:
            d = t[t["gse"] == g]
            for stated, marker in ((True, "o"), (False, "^")):
                for lev in LEVELS:
                    e = d[(d["pH"].notna() == stated) & (d["level"] == lev)]
                    if e.empty:
                        continue
                    ax.scatter(e[fit], e["pH"].fillna(PH_UNSTATED), s=46, marker=marker, lw=1.2, zorder=3, alpha=0.9,
                               facecolor=colour[g] if lev == "acid" else "white", edgecolor=colour[g])
        s = t[t["pH"].notna()]
        r = spearmanr(s[fit], s["pH"]).statistic
        per = [spearmanr(d[fit], d["pH"]).statistic for _, d in s.groupby("gse") if d["pH"].nunique() > 1]
        stats[fit] = {"spearman": float(r), "n": int(len(s)), "within_study_mean": float(np.mean(per)), "n_studies": len(per)}
        ax.set_title(title, fontsize=13)
        ax.text(0.98, 0.36, f"rank correlation with the stated pH\nall {len(s)} samples: {r:.2f}\nwithin studies: {np.mean(per):.2f} (mean of {len(per)})",
                transform=ax.transAxes, ha="right", va="center", fontsize=9.5)
        ax.set_xlabel("acid score, all studies on one scale" if fit == "between" else "acid score against the study's own neutral samples (0)",
                      fontsize=11)
        ax.axvline(0, color="0.6", lw=0.8, zorder=1)
        ax.tick_params(labelsize=10)
    axs[0].set_ylabel("pH of the culture", fontsize=11)
    axs[0].invert_yaxis()
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker="o", ls="", color=colour[g], label=g) for g in studies]
    handles += [Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="k", label="neutral"),
                Line2D([], [], marker="o", ls="", color="k", label="acid"),
                Line2D([], [], marker="^", ls="", markerfacecolor="white", markeredgecolor="k", label=f"pH not given: drawn at {PH_UNSTATED:g}")]
    axs[-1].legend(handles=handles, fontsize=9, frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.suptitle("Acid score against the pH of the culture\n(every sample scored by a fit without its study)", fontsize=12)
    fig.tight_layout()
    savefig(fig, out, "overview_fig_acid_score_by_pH", formats)
    return stats


if __name__ == "__main__":
    axes, out = Path(sys.argv[1]), Path(sys.argv[2])
    meta = pd.read_csv(sys.argv[3], sep="\t", dtype=str, keep_default_na=False).set_index("GSM")
    from ecoli_atlas.figures.plotting import apply_style
    apply_style()
    out.mkdir(parents=True, exist_ok=True)
    scores = {fit: read_scores(axes, fit) for fit in FITS}
    t = sample_table(scores, meta)
    t.rename_axis("sample").to_csv(out / "overview_acid_score_by_pH.tsv", sep="\t", float_format="%.4g")
    by_study(scores["between"], axes).to_csv(out / "overview_acid_by_study.tsv", sep="\t", float_format="%.3f")
    formats = ("pdf", "png")
    fig_axis_by_pair(t, out, formats)
    stats = fig_score_by_ph(t, out, formats)
    for fit, s in stats.items():
        print(f"{fit}: rank correlation of the score with the stated pH {s['spearman']:.2f} ({s['n']} samples); "
              f"within studies {s['within_study_mean']:.2f} (mean of {s['n_studies']} studies)", file=sys.stderr)
    print(f"{out}/overview_fig_acid_axis_by_study, overview_fig_acid_score_by_pH (pdf, png); overview_acid_score_by_pH.tsv, "
          "overview_acid_by_study.tsv", file=sys.stderr)
