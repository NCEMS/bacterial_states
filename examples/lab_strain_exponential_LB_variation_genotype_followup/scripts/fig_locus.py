"""Panel: the flhDC neighbourhood (atlas/genotype_figures/fig_flhDC_locus.pdf/.png), one gene on each side (motA, uspC). Two tracks
in NC_000913.3 coordinates:
  IS1H present   the reference arrangement: IS1H (1978503-1979270, insA / insB inside) ~105 bp upstream of the flhDC
                 transcription start. The start (~1978396) is where the reads stop in the IS1H-present samples
                 with high FlhDC (e.g. GSM3611666: 191 reads at 1978380, 3 at 1978395, 0-4 up to IS1H); the
                 transcript runs from there through flhD and flhC (dashed).
  GSE328962      the same with the deletion 1978112-1978502 (flhD 5' end, 5' UTR, transcription start and the
                 gap to IS1H; scripts/loci_states.py, flhD5_state)
Genes from the NCBI GenBank record of NC_000913.3 (motR, asflhD and the other short RNAs are left out).
    python scripts/fig_locus.py"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import figlib as F

GENES = [("motA", 1976252, 1977139, -1), ("flhC", 1977266, 1977844, -1), ("flhD", 1977847, 1978197, -1),
         ("uspC", 1979753, 1980181, 1)]
IS1H, INS = (1978503, 1979270), [("insB", 1978518, 1979021), ("insA", 1978940, 1979215)]
TSS = 1978396
DELETION = (1978112, 1978502)
LO, HI = 1976150, 1980350
FLH, OTHER, IS_C = "#257de0", "#c8c8c8", "#262626"


def gene(ax, y, a, b, strand, color, label, h=0.32, text="#262626"):
    from matplotlib.patches import FancyArrow
    L = b - a + 1
    head = min(110, 0.45 * L)
    x0, dx = (b, -L) if strand < 0 else (a, L)
    ax.add_patch(FancyArrow(x0, y, dx, 0, width=h, head_width=h * 1.45, head_length=head,
                            length_includes_head=True, color=color, ec="#4d4d4d", lw=0.5, zorder=3))
    ax.text((a + b) / 2, y, label, ha="center", va="center", fontsize=7.5, style="italic", color=text, zorder=4)


def track(ax, y, deleted):
    ax.plot([LO, HI], [y, y], color="#9c9c9c", lw=1, zorder=1)
    for name, a, b, s in GENES:
        if deleted and name == "flhD":
            a, b = a, DELETION[0] - 1          # what is left of flhD (its 3' part)
            name = "flhD'"
        gene(ax, y, a, b, s, FLH if name.startswith("flh") else OTHER, name,
             text="#ffffff" if name.startswith("flh") else "#262626")
    from matplotlib.patches import Rectangle
    ax.add_patch(Rectangle((IS1H[0], y - 0.2), IS1H[1] - IS1H[0], 0.4, color=IS_C, zorder=3))
    ax.text((IS1H[0] + IS1H[1]) / 2, y, "IS1H", ha="center", va="center", fontsize=7.5, color="#ffffff",
            weight="bold", zorder=4)
    ax.annotate("", xy=(IS1H[0], y + 0.24), xytext=(IS1H[1], y + 0.24),
                arrowprops=dict(arrowstyle="-|>", color=IS_C, lw=0.8, shrinkA=0, shrinkB=0))
    ax.text(IS1H[1], y + 0.32, "insA, insB (minus strand)", ha="right", va="bottom", fontsize=6.5, color="#4d4d4d")
    if deleted:
        a, b = DELETION
        ax.add_patch(Rectangle((a, y - 0.3), b - a, 0.6, facecolor="#ffffff", edgecolor="#6f6f6f", lw=0.6,
                               hatch="////", zorder=5))
        ax.plot([a, a, b, b], [y - 0.42, y - 0.5, y - 0.5, y - 0.42], color="#262626", lw=0.8)
        ax.text((a + b) / 2, y - 0.56, f"deleted {a:,}-{b:,} ({b - a + 1} bp):\nflhD start, 5' UTR, transcription start",
                ha="center", va="top", fontsize=6.5, color="#262626")
        return
    # transcription start: bent arrow pointing towards flhD (leftward, minus strand), and the transcript
    ax.plot([TSS, TSS], [y + 0.2, y + 0.52], color="#262626", lw=1.1, zorder=4)
    ax.annotate("", xy=(TSS - 170, y + 0.52), xytext=(TSS, y + 0.52),
                arrowprops=dict(arrowstyle="-|>", color="#262626", lw=1.1, shrinkA=0, shrinkB=0))
    ax.text(TSS + 15, y + 0.58, "transcription start\n(~1,978,396, from the reads)", ha="left", va="bottom", fontsize=6.5)
    ax.plot([TSS, 1977200], [y - 0.55, y - 0.55], color=FLH, lw=1.2, ls=(0, (3, 2)), zorder=2)
    ax.text(1977200, y - 0.61, "flhDC mRNA", ha="left", va="top", fontsize=6.5, color=FLH)
    ax.plot([TSS, TSS, IS1H[0], IS1H[0]], [y - 0.26, y - 0.3, y - 0.3, y - 0.26], color="#4d4d4d", lw=0.7)
    ax.text((TSS + IS1H[0]) / 2, y - 0.33, f"{IS1H[0] - TSS} bp", ha="center", va="top", fontsize=6.5, color="#4d4d4d")


def main():
    plt = F.style()
    fig, ax = plt.subplots(figsize=(6.4, 3.3))
    track(ax, 2.45, deleted=False)
    track(ax, 0.75, deleted=True)
    ax.text(LO, 3.4, "IS1H present (reference NC_000913.3; GSE126710, GSE126081, ...)", fontsize=7.5, weight="bold",
            color="#262626")
    ax.text(LO, 1.45, "GSE328962 (IS1H present, flhD 5' end and promoter deleted)", fontsize=7.5, weight="bold",
            color="#262626")
    ax.set_xlim(LO, HI); ax.set_ylim(-0.35, 3.6)
    ticks = range(1976500, HI, 500)
    ax.set_xticks(list(ticks), [f"{t / 1e6:.4f}" for t in ticks], fontsize=7)
    ax.set_xlabel("NC_000913.3 position (Mb)", fontsize=7.5)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    F.savefig(fig, "fig_flhDC_locus")


if __name__ == "__main__":
    main()
