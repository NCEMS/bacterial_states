"""Libraries with the reads of more than one strain (`mixed`), from allele fractions at the variant sites of the whole
set of samples.

Sites: every single-base SNP called in any sample (samtools mpileup on the breseq BAMs, no quality filters; sites with
>= MIN_DEPTH reads). In a library of one strain a site carries the reference or the new base (fraction near 0 or near 1).
Panels: the sites where one sample has the new base in >= HIGH of the reads (its fixed changes). In a library that holds
the reads of two strains, the sites where they differ carry both bases: most sites of some other sample's panel are at
an intermediate fraction (LOW-HIGH), with about the same fraction everywhere. A change that rose in part of one culture
is a single site, not a panel.

Per sample: for every other sample's panel with >= MIN_PANEL covered sites, the share of them at an intermediate
fraction; the panel with the largest share is reported:
  panel, panel_sites, mid_sites, mid_share     that panel, its covered sites, those at an intermediate fraction, share
  panel_fraction      median fraction of the panel's new bases over its intermediate sites (own strain's panel: the own
                      share of the reads; another strain's: that strain's share; reads, not cells)
  mixed               mid_share >= MIN_SHARE and mid_sites >= MIN_MID
Two passes: the second uses only the panels of samples that are not mixed in the first (a mixed library's fixed sites
are a mixture of two strains). On the 118 samples the mixed ones have 0.78-1.0 of a panel intermediate, every other
sample <= 0.10.
"""
import re, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

MIN_DEPTH, LOW, HIGH = 20, 0.05, 0.95
MIN_PANEL, MIN_MID, MIN_SHARE = 10, 5, 0.5


def snp_sites(m):
    """position -> new base of every single-base SNP call (the first call where calls of a site differ)"""
    v = m[(m.type == "SNP") & (m.new_seq.astype(str).str.len() == 1)].drop_duplicates("position")
    return dict(zip(v.position.astype(int), v.new_seq))


def _pileup_counts(bam, bed, alt):
    out = subprocess.run(["samtools", "mpileup", "-l", bed, "-Q", "0", "-q", "0", "-B", "-d", "0",
                          "--ff", "UNMAP,SECONDARY,QCFAIL,DUP", bam], check=True, capture_output=True, text=True).stdout
    rows = []
    for line in out.splitlines():
        c = line.split("\t")
        p = int(c[1])
        if p not in alt:
            continue
        s = re.sub(r"\^.", "", c[4]).replace("$", "")
        bases, i = [], 0
        while i < len(s):                     # drop the inserted / deleted sequence after +n / -n
            if s[i] in "+-":
                j = i + 1
                while j < len(s) and s[j].isdigit():
                    j += 1
                i = j + int(s[i + 1:j])
                continue
            bases.append(s[i]); i += 1
        b = "".join(bases).upper()
        rows.append((p, len(b) - b.count("*"), b.count(alt[p])))
    return rows


def site_counts(bams, alt, out, threads=16):
    """depth and new-base reads at every site in every BAM: long table gsm, position, depth, alt"""
    bed = f"{out}/_snp_sites.bed"
    with open(bed, "w") as f:
        for p in sorted(alt):
            f.write(f"NC_000913\t{p - 1}\t{p}\n")
    with ThreadPoolExecutor(threads) as ex:
        res = dict(zip(bams, ex.map(lambda b: _pileup_counts(b, bed, alt), bams.values())))
    import os
    os.remove(bed)
    return pd.concat([pd.DataFrame(r, columns=["position", "depth", "alt"]).assign(gsm=g) for g, r in res.items()],
                     ignore_index=True)


def call_mixed(counts):
    """one row per sample (see the module docstring)"""
    c = counts[counts.depth >= MIN_DEPTH]
    f = (c.alt / c.depth).groupby([c.position, c.gsm]).first().unstack()       # site x sample fraction
    fixed, mid = f >= HIGH, (f >= LOW) & (f < HIGH)

    def best(panels):
        rows = []
        for x in f.columns:
            cov, top = f[x].notna(), None
            for y in panels:
                if y == x:
                    continue
                p = fixed[y] & cov
                n = int(p.sum())
                if n < MIN_PANEL:
                    continue
                k = int((mid[x] & p).sum())
                if top is None or k / n > top[3]:
                    top = (x, y, n, k / n, k, float(f.loc[p & mid[x], x].median()) if k else np.nan)
            rows.append(top or (x, "", 0, np.nan, 0, np.nan))
        out = pd.DataFrame(rows, columns=["gsm", "panel", "panel_sites", "mid_share", "mid_sites", "panel_fraction"])
        out["mixed"] = (out.mid_share >= MIN_SHARE) & (out.mid_sites >= MIN_MID)
        return out

    first = best(list(f.columns))
    return best([g for g in f.columns if g not in set(first.gsm[first.mixed])])


def reason(r):
    return (f"mixed strains: {r.mid_sites} of {r.panel_sites} sites fixed in {r.panel} at intermediate allele "
            f"fractions (median {r.panel_fraction:.2f})")
