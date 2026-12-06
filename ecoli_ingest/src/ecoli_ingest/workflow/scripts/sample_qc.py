#!/usr/bin/env python
"""Per-sample QC record of an inGEST run (docs/atlas_qc_inputs.md).

Alignments are large and are not kept for the atlas, so everything that needs them is taken here:

  sample_qc.py bam       stranded coverage in 100 bp bins (<sample>.cov100.npz), fragment-size
                         histogram, mapped reads                              -> <sample>_bam_qc.json
  sample_qc.py versions  versions of the tools on PATH                        -> tool_versions.json
  sample_qc.py collect   everything about one sample in one file              -> <sample>.qc.json

The record keeps distributions (read lengths, fragment sizes, coverage, gene-body profile), not only
summary values, so that covariates can be redefined later without running the sample again.
`collect --genome` (the reference FASTA) adds the GC bias of the coverage track (gc_bias.py).
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import subprocess
import sys
import zipfile
from urllib.parse import unquote

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gc_bias  # noqa: E402

BIN = 100
TLEN_MAX = 1000
FAMILIES = {"16S": r"^rrs", "23S": r"^rrl", "5S": r"^rrf", "ssrA": r"^ssrA$", "rnpB": r"^rnpB$", "ssrS": r"^ssrS$",
            "ffs": r"^ffs$"}
STABLE_TYPES = ("rRNA", "tRNA")
MIN_GENE_BINS = 3          # fewest 100 bp bins of a gene used for its antisense depth (gene_background)
SHORT_FEATURE = 200        # nt; features shorter than this are lost by protocols with a size cut-off
VERSION_COMMANDS = {
    "fastp": "fastp --version", "fastqc": "fastqc --version", "centrifuge": "centrifuge --version",
    "vg": "vg version", "samtools": "samtools --version", "bedtools": "bedtools --version",
    "featureCounts": "featureCounts -v", "rseqc": "infer_experiment.py --version", "multiqc": "multiqc --version",
    "snakemake": "snakemake --version", "R": "R --version",
}


def run(cmd: str) -> str:
    res = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise SystemExit(f"sample_qc: command failed ({res.returncode}): {cmd}\n{res.stderr[-400:]}")
    return res.stdout


# ------------------------------------------------------------------------------ alignments

def strand_expressions(call: str, layout: str) -> tuple[str | None, str | None]:
    """samtools filter expressions selecting the reads whose transcript lies on the + and on the
    - strand, given the library's strand call. Unstranded: (None, None)."""
    if layout == "PE":
        own, opp = ("((flag.read1 && !flag.reverse) || (flag.read2 && flag.reverse))",
                    "((flag.read1 && flag.reverse) || (flag.read2 && !flag.reverse))")
    else:
        own, opp = "!flag.reverse", "flag.reverse"
    if call == "forward":
        return own, opp
    if call == "reverse":
        return opp, own
    return None, None


def binned_depth(bam: str, expr: str | None) -> dict:
    """{contig: [summed per-base depth in each 100 bp bin]} for the reads selected by `expr`."""
    select = f"-e '{expr}'" if expr else ""
    text = run(f"samtools view -u -F 4 {select} '{bam}' | samtools depth -a - | "
               f"awk -F'\\t' '{{b=int(($2-1)/{BIN}); k=$1 \"\\t\" b; s[k]+=$3}} END{{for (k in s) print k \"\\t\" s[k]}}'")
    out: dict[str, dict[int, int]] = {}
    for line in text.splitlines():
        contig, b, depth = line.split("\t")
        out.setdefault(contig, {})[int(b)] = int(depth)
    return {c: [d.get(i, 0) for i in range(max(d) + 1)] for c, d in out.items()}


def feature_bins(bed: str) -> dict:
    """{contig: set of 100 bp bins that overlap a feature on either strand}."""
    out: dict[str, set] = {}
    with open(bed, encoding="utf-8") as fh:
        for line in fh:
            c = line.split("\t")
            if len(c) >= 3:
                out.setdefault(c[0], set()).update(range(int(c[1]) // BIN, (int(c[2]) - 1) // BIN + 1))
    return out


def gene_bins(bed: str, feature_type: str = "CDS", min_bins: int = MIN_GENE_BINS) -> dict:
    """{contig: [(strand, [bins])]}: for every `feature_type` gene the 100 bp bins that lie wholly inside it and overlap
    no feature on the other strand; genes with fewer than `min_bins` such bins are left out. The BED name is
    `<Type>:<feature id>`."""
    feats: dict[str, list] = {}
    with open(bed, encoding="utf-8") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 6:
                feats.setdefault(c[0], []).append((int(c[1]), int(c[2]), c[3].split(":")[0], c[5]))
    out: dict[str, list] = {}
    for contig, rows in feats.items():
        covered = {"+": set(), "-": set()}                          # bins touched by a feature of the strand
        for start, end, _, strand in rows:
            covered.setdefault(strand, set()).update(range(start // BIN, (end - 1) // BIN + 1))
        for start, end, kind, strand in rows:
            if kind != feature_type or strand not in "+-":
                continue
            other = covered["-" if strand == "+" else "+"]
            bins = [b for b in range(-(-start // BIN), end // BIN) if b not in other]
            if len(bins) >= min_bins:
                out.setdefault(contig, []).append((strand, bins))
    return out


def stable_rna_bins(bed: str) -> dict:
    """{contig: {strand: sorted bins}}: the 100 bp bins touched by an rRNA or tRNA gene (STABLE_TYPES), on its strand."""
    out: dict = {}
    with open(bed, encoding="utf-8") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 6 and c[3].split(":")[0] in STABLE_TYPES and c[5] in "+-":
                out.setdefault(c[0], {"+": set(), "-": set()})[c[5]].update(range(int(c[1]) // BIN, (int(c[2]) - 1) // BIN + 1))
    return {ctg: {s: sorted(b) for s, b in strands.items()} for ctg, strands in out.items()}


def gene_background(npz_path: str, bed: str, gc_fit: dict | None = None, genome: dict | None = None) -> dict:
    """Background depth inside genes, from the stranded coverage track.

    RNA of a gene covers the gene's own strand; what covers the other strand inside it is background: genomic DNA,
    reads that lost their strand in the library preparation, antisense transcription. For every CDS gene the antisense
    depth per base is taken over the bins of `gene_bins` (no feature on the other strand there), and the median over genes
    (`background_cov`) is the background depth per strand of a typical gene. `background_share` = 2 x background_cov x
    genome length / aligned bases outside the rRNA and tRNA genes: that depth on both strands as a share of the library
    without its stable RNA. The stable RNA is left out of the denominator (`background_other_bases`: the aligned bases
    less those on the strand of an rRNA or tRNA gene in the bins it touches) so that the share does not move with how
    well a library was depleted of rRNA; `dna_fraction_est` keeps everything aligned as its denominator.

    On the atlas libraries it follows `dna_fraction_est` (r 0.95 between replicates and over all samples) and reads about
    1.5 times as much, since it holds the antisense transcription and strand loss inside genes as well; it is 0 in far
    fewer libraries. {} for a track without both strands.

    With the library's GC fit (`gc_fit`: the record's `gc_bias`, with `gc_slope` and `gc_curv`) and the reference sequences
    (`genome`: `gc_bias.read_fasta`), the GC bias is taken off as well: every gene's antisense depth is divided by
    exp(offset), the offset being the log of the mean of exp(b1 x + b2 x^2) over the gene's bins (x: GC of the 300 bp
    window around a bin, as in the fit), centred over the genes. `background_cov_gc` and `background_share_gc` are
    the same statistics of these depths. On the atlas the two shares agree to r 0.998.
    """
    import numpy as np
    z = np.load(npz_path)
    step = float(z["bin_size"]) if "bin_size" in z.files else float(BIN)
    contigs = sorted({k.rsplit("__", 1)[0] for k in z.files if "__" in k})
    if not contigs or not all(f"{c}__{s}" in z.files for c in contigs for s in ("plus", "minus")):
        return {}
    aligned = sum(int(z[f"{c}__{s}"].sum()) for c in contigs for s in ("plus", "minus"))
    stable = 0
    for contig, strands in stable_rna_bins(bed).items():
        if contig in contigs:
            for strand, key in (("+", "plus"), ("-", "minus")):
                t = z[f"{contig}__{key}"]
                stable += int(t[[b for b in strands[strand] if b < len(t)]].sum())
    aligned -= stable                                               # the library without its stable RNA
    coef = None                                                     # b1, b2 of log coverage = b1 x + b2 x^2
    if gc_fit and genome and gc_fit.get("gc_slope") is not None and gc_fit.get("gc_curv") is not None:
        b2 = float(gc_fit["gc_curv"])
        xbar = (float(gc_fit["mean_gc"]) - 0.5) * 10 if gc_fit.get("mean_gc") is not None else None
        coef = (float(gc_fit["gc_slope"]), b2, xbar)
    depths, xs = [], []
    for contig, genes in gene_bins(bed).items():
        if contig not in contigs:
            continue
        anti = {"+": z[f"{contig}__minus"], "-": z[f"{contig}__plus"]}
        n = len(anti["+"])
        wgc = gc_bias.window_gc(genome[contig]) if coef and contig in genome else None
        for strand, bins in genes:
            bins = [b for b in bins if b < n]
            if bins:
                depths.append(float(anti[strand][bins].sum()) / (len(bins) * step))
                xs.append(None if wgc is None else (wgc[[b for b in bins if b < len(wgc)]] - 0.5) * 10)
    if not depths or aligned <= 0:
        return {}
    genome_length = sum(len(z[f"{c}__plus"]) for c in contigs) * step
    cov = float(np.median(depths))
    out = {"background_cov": cov, "background_share": 2 * cov * genome_length / aligned, "background_genes": len(depths),
           "background_other_bases": int(aligned)}
    if coef and all(x is not None and len(x) for x in xs):
        slope, b2, xbar = coef
        if xbar is None:                                            # a fit without its mean GC: the mean over these genes' bins
            xbar = float(np.concatenate(xs).mean())
        b1 = slope - 2 * b2 * xbar                                  # gc_slope is the slope at the fit's mean GC
        off = np.array([np.log(np.mean(np.exp(b1 * x + b2 * x ** 2))) for x in xs])
        cov_gc = float(np.median(np.array(depths) * np.exp(-(off - off.mean()))))
        out.update({"background_cov_gc": cov_gc, "background_share_gc": 2 * cov_gc * genome_length / aligned})
    return out


def quantile(values: list, q: float) -> float | None:
    if not values:
        return None
    v = sorted(values)
    return float(v[min(len(v) - 1, int(q * len(v)))])


def bam_qc(bam: str, call: str, layout: str, bed: str, npz_path: str) -> dict:
    """Coverage track (written to `npz_path`), its background levels, fragment sizes and mapped reads."""
    import numpy as np
    plus_expr, minus_expr = strand_expressions(call, layout)
    tracks = {"plus": binned_depth(bam, plus_expr), "minus": binned_depth(bam, minus_expr)} if plus_expr else \
        {"both": binned_depth(bam, None)}
    arrays = {}
    for strand, contigs in tracks.items():
        for contig, bins in contigs.items():
            arrays[f"{contig}__{strand}"] = np.asarray(bins, dtype=np.uint64)
    os.makedirs(os.path.dirname(os.path.abspath(npz_path)), exist_ok=True)
    np.savez_compressed(npz_path, bin_size=np.asarray(BIN), strand_call=np.asarray(call), **arrays)

    out = {"bin_size": BIN, "bam_mapped": int(run(f"samtools view -c -F 4 '{bam}'").strip()),
           "genome_length": sum(int(x.split("\t")[2].split(":")[1]) for x in
                                run(f"samtools view -H '{bam}' | grep '^@SQ'").splitlines())}
    if layout == "PE":
        text = run(f"samtools view -f 66 -F 4 '{bam}' | awk -F'\\t' '{{t=($9<0)?-$9:$9; if (t>{TLEN_MAX}) t={TLEN_MAX + 1}; "
                   "h[t]++} END{for (k in h) print k \"\\t\" h[k]}'")
        hist = sorted((int(a), int(b)) for a, b in (ln.split("\t") for ln in text.splitlines()))
        out["tlen_hist"] = [list(x) for x in hist]                   # [size, pairs]; last bin is > TLEN_MAX
    return out


def coverage_background(npz_path: str, bed: str) -> dict:
    """Background levels of the coverage track, and the DNA estimate made from them.

    Genomic DNA covers the genome evenly on both strands, while RNA covers mostly one strand of a
    region. For every 100 bp bin the lower of the two strands' depths is therefore an upper bound on
    the DNA depth there, and its median over bins (`minstrand_cov`) estimates the DNA depth per
    strand. `dna_fraction_est` = 2 x minstrand_cov x genome length / aligned bases.

    Calibrated on samples with simulated genomic reads added at 1, 5 and 20 % (three libraries of
    5-6 M read pairs, docs/atlas_qc_inputs.md): the increase of this estimate was 0.94-1.24 times
    the added fraction (mean 1.02). Low quantiles of coverage underestimate (a 10 % quantile gave
    0.3-0.9 times) and the antisense fit over genes overestimates (1.1-1.5 times). What the
    estimate reads in a library without added DNA (0.2-1.7 % in those three) is real DNA plus
    transcription of both strands, so it is an upper bound. Depths are mean depth per base.

    Further checks (same document): a single-end library gave 0.98-1.25 times; a library of 1 M
    pairs 0.75-1.12 times; one of 250,000 pairs read 0 up to 5 % added DNA and 0.70 times at 20 %
    (see dna_fraction_limit); a Nissle 1917 library with Nissle DNA gave 0.79-0.88 times, because
    DNA from sequence that MG1655 lacks is not in the track.
    """
    import numpy as np
    z = np.load(npz_path)
    names = [k for k in z.files if "__" in k]
    contigs = sorted({k.rsplit("__", 1)[0] for k in names})
    step = float(z["bin_size"]) if "bin_size" in z.files else float(BIN)
    in_feature = feature_bins(bed)
    out: dict = {"aligned_bases": int(sum(int(z[k].sum()) for k in names))}
    per_strand = {}
    for strand in ("plus", "minus"):
        if all(f"{c}__{strand}" in z.files for c in contigs) and contigs:
            depth = np.concatenate([z[f"{c}__{strand}"] / step for c in contigs])
            between = np.concatenate([np.array([i not in in_feature.get(c, ()) for i in range(len(z[f"{c}__{strand}"]))])
                                      for c in contigs])
            per_strand[strand] = depth
            out[f"floor_cov_{strand}"] = float(np.quantile(depth, 0.10))
            out[f"q25_cov_{strand}"] = float(np.quantile(depth, 0.25))
            out[f"intergenic_cov_{strand}"] = float(np.median(depth[between])) if between.any() else None
            out["n_intergenic_bins"] = int(between.sum())
    genome = sum(len(z[f"{c}__plus"]) for c in contigs if f"{c}__plus" in z.files) * step
    if len(per_strand) == 2 and out["aligned_bases"]:
        low = np.minimum(per_strand["plus"], per_strand["minus"])
        out["minstrand_cov"] = float(np.median(low))
        out["dna_fraction_est"] = 2 * out["minstrand_cov"] * genome / out["aligned_bases"]
        # DNA share at which the DNA depth is 0.5 per base and strand. Below it the median is 0 or
        # too low; on the calibration samples the estimate was within 25 % of the added share from
        # about twice this value and read 0.7 times it at 2.6 times this value in a 250,000-pair
        # library. An estimate of 0 therefore means "below about dna_fraction_limit", not "none".
        out["dna_fraction_limit"] = 2 * 0.5 * genome / out["aligned_bases"]
    return out


# ------------------------------------------------------------------------------ small files

def read_fastp(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    keys = ("total_reads", "total_bases", "q20_rate", "q30_rate", "gc_content", "read1_mean_length", "read2_mean_length")
    pick = lambda block: {k: block[k] for k in keys if k in block}  # noqa: E731
    cut = d.get("adapter_cutting", {})
    ins = d.get("insert_size", {})
    return {
        "fastp_version": d.get("summary", {}).get("fastp_version"),
        "sequencing": d.get("summary", {}).get("sequencing"),
        "cycles": [d[k]["total_cycles"] for k in ("read1_before_filtering", "read2_before_filtering")
                   if k in d and "total_cycles" in d[k]],
        "before": pick(d["summary"]["before_filtering"]),
        "after": pick(d["summary"]["after_filtering"]),
        "filtering": d.get("filtering_result", {}),
        "duplication_rate": d.get("duplication", {}).get("rate"),
        "adapter": {"trimmed_reads": cut.get("adapter_trimmed_reads"), "trimmed_bases": cut.get("adapter_trimmed_bases"),
                    "read1_sequence": cut.get("read1_adapter_sequence"), "read2_sequence": cut.get("read2_adapter_sequence")},
        "fastp_insert": {"peak": ins.get("peak"), "unknown": ins.get("unknown"), "histogram": ins.get("histogram")},
    }


def read_fastqc(zip_path: str, top: int = 10) -> dict:
    """Read-length histogram, most frequent sequences and deduplicated share from a FastQC zip."""
    with zipfile.ZipFile(zip_path) as z:
        name = next(n for n in z.namelist() if n.endswith("fastqc_data.txt"))
        text = z.read(name).decode("utf-8", errors="replace")
    out = {"length_hist": [], "overrepresented": [], "deduplicated_pct": None}
    module = None
    for line in text.splitlines():
        if line.startswith(">>END_MODULE"):
            module = None
        elif line.startswith(">>"):
            module = line[2:].split("\t")[0]
        elif line.startswith("#Total Deduplicated Percentage"):
            out["deduplicated_pct"] = float(line.split("\t")[1])
        elif line.startswith("#") or not module:
            continue
        elif module == "Sequence Length Distribution":
            length, count = line.split("\t")[:2]                   # FastQC writes ranges ("30-34") for long reads
            out["length_hist"].append([int(length) if length.isdigit() else length, int(float(count))])
        elif module == "Overrepresented sequences" and len(out["overrepresented"]) < top:
            seq, count, pct, source = (line.split("\t") + ["", "", "", ""])[:4]
            out["overrepresented"].append([seq, int(float(count)), round(float(pct), 3), source])
    return out


def length_quantiles(hist: list, qs=(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)) -> dict:
    """Quantiles of a [[length or 'a-b', count], ...] histogram (the lower bound of a range is used)."""
    pairs = sorted((int(str(length).split("-")[0]), n) for length, n in hist)
    total = sum(n for _, n in pairs)
    out, acc, i = {}, 0, 0
    for q in qs:
        while i < len(pairs) and acc + pairs[i][1] < q * total:
            acc += pairs[i][1]
            i += 1
        out[f"q{int(q * 100):02d}"] = pairs[min(i, len(pairs) - 1)][0] if pairs else None
    return out


_VG_LINES = {
    "Total alignments": "total", "Total primary": "primary", "Total secondary": "secondary", "Total aligned": "aligned",
    "Total perfect": "perfect", "Total gapless (softclips allowed)": "gapless", "Total paired": "paired",
    "Total properly paired": "properly_paired",
}


def read_vg_stats(path: str) -> dict:
    """Every value of `vg stats -a`. The file ends with two placeholder lines (time, speed) written by
    the workflow for MultiQC; the first occurrence of a key is the real one."""
    out: dict = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            key, _, rest = line.strip().partition(":")
            rest = rest.strip()
            if key in _VG_LINES:
                out.setdefault(_VG_LINES[key], int(rest))
            elif key in ("Alignment score", "Mapping quality"):
                name = "score" if key.startswith("Alignment") else "mapq"
                for stat, value in re.findall(r"(mean|median|stdev|max) ([0-9.eE+-]+)", rest):
                    out.setdefault(f"{name}_{stat}", float(value))
            elif key in ("Insertions", "Deletions", "Substitutions", "Softclips"):
                m = re.match(r"(\d+) bp in (\d+) read events", rest)
                if m:
                    out.setdefault(f"{key.lower().rstrip('s')}_bp", int(m.group(1)))
                    out.setdefault(f"{key.lower().rstrip('s')}_events", int(m.group(2)))
            elif key in ("Total time", "Speed"):
                out.setdefault("time_seconds" if key == "Total time" else "reads_per_second", float(rest.split()[0]))
    return out


def read_gene_body(path: str) -> list:
    with open(path, encoding="utf-8") as fh:
        lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return [float(x) for x in lines[1][1:]] if len(lines) > 1 else []


def gene_body_slope(profile: list) -> float | None:
    """Least-squares slope of the profile (scaled to mean 1) from the 5' to the 3' end, per unit of gene length."""
    n = len(profile)
    mean = sum(profile) / n if n else 0
    if n < 2 or mean <= 0:
        return None
    xs = [(i + 0.5) / n for i in range(n)]
    ys = [v / mean for v in profile]
    mx = sum(xs) / n
    return round(sum((x - mx) * (y - 1) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs), 4)


def read_strand(path: str, sample: str) -> dict:
    with open(path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["sample"] == sample:
                return {"layout": row["layout"], "fraction_forward": float(row["fraction_forward"]),
                        "fraction_reverse": float(row["fraction_reverse"]),
                        "fraction_undetermined": float(row["fraction_undetermined"]), "call": row["call"],
                        "call_source": row.get("call_source", "")}
    return {}


# ------------------------------------------------------------------------------ counts

def sample_column(header: list, sample: str) -> int:
    """Index of the sample's column in a featureCounts table (columns are BAM paths)."""
    hits = [i for i, h in enumerate(header) if re.search(rf"(^|/){re.escape(sample)}_sort\.bam$", h) or h == sample]
    if len(hits) != 1:
        raise SystemExit(f"sample_qc: cannot find the column of {sample} among {header[-3:]}")
    return hits[0]


def read_count_column(path: str, sample: str) -> dict:
    """feature id -> (count, length) for one sample of a featureCounts table."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        rows = (ln.rstrip("\n").split("\t") for ln in fh if not ln.startswith("#"))
        header = next(rows)
        col, length = sample_column(header, sample), header.index("Length")
        for r in rows:
            out[r[0]] = (int(float(r[col])), int(r[length]))
    return out


def read_summary_column(path: str, sample: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    col = sample_column(rows[0], sample)
    return {r[0]: int(r[col]) for r in rows[1:]}


def read_feature_types(gff: str) -> dict:
    """feature id -> (type, symbol) from the counting annotation."""
    out = {}
    with open(gff, encoding="utf-8") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(c) != 9:
                continue
            a = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
            group = "Rfam" if a.get("source") == "Rfam" else a.get("feature_type", "")
            out[unquote(a["ID"])] = (group, unquote(a.get("symbol", "")))
    return out


def composition(sense: dict, features: dict) -> dict:
    by_type: dict[str, int] = {}
    by_family = {k: 0 for k in list(FAMILIES) + ["tRNA"]}
    for fid, (count, _) in sense.items():
        group, symbol = features.get(fid, ("", ""))
        by_type[group] = by_type.get(group, 0) + count
        if group == "tRNA":
            by_family["tRNA"] += count
        for family, pattern in FAMILIES.items():
            if re.search(pattern, symbol) and group in ("rRNA", "ncRNA"):
                by_family[family] += count
    short = sum(count for fid, (count, length) in sense.items()
                if length < SHORT_FEATURE and features.get(fid, ("",))[0] not in STABLE_TYPES)
    return {"by_type": by_type, "by_family": by_family,
            # reads on features under SHORT_FEATURE nt, rRNA and tRNA genes left out
            "short_features": {"max_length": SHORT_FEATURE, "reads": short}}


def robust_line(x: list, y: list, max_pairs: int = 200_000, seed: int = 1) -> tuple[float | None, float | None]:
    """Theil-Sen line y = a + b x: b is the median slope over (a random subset of) point pairs, a the
    median of y - b x. Returns (a, b)."""
    import random
    n = len(x)
    if n < 10:
        return None, None
    rng = random.Random(seed)
    slopes = []
    for _ in range(min(max_pairs, n * (n - 1) // 2)):
        i, j = rng.randrange(n), rng.randrange(n)
        if x[i] != x[j]:
            slopes.append((y[j] - y[i]) / (x[j] - x[i]))
    if not slopes:
        return None, None
    slopes.sort()
    b = slopes[len(slopes) // 2]
    resid = sorted(yi - b * xi for xi, yi in zip(x, y))
    return resid[len(resid) // 2], b


def dna_estimates(sense: dict, antisense: dict, features: dict, assignment: dict, antisense_assignment: dict,
                  genome_length: int | None) -> dict:
    """Values for judging genomic DNA in the library (docs/atlas_qc_inputs.md, item 15). Counts are in
    the unit featureCounts used (reads, or fragments for paired-end runs); rRNA and tRNA genes are left
    out of the fit."""
    assigned, nofeat = assignment.get("Assigned", 0), assignment.get("Unassigned_NoFeatures", 0)
    anti_assigned = antisense_assignment.get("Assigned", 0)
    xs, ys = [], []
    for fid, (count, length) in sense.items():
        if features.get(fid, ("",))[0] in STABLE_TYPES or fid not in antisense or length <= 0:
            continue
        xs.append(count / length)
        ys.append(antisense[fid][0] / length)
    a, b = robust_line(xs, ys)
    aligned = assigned + nofeat
    bases = sum(length for fid, (_, length) in sense.items() if features.get(fid, ("",))[0] not in STABLE_TYPES)
    anti_total = sum(antisense[fid][0] for fid in sense if fid in antisense
                     and features.get(fid, ("",))[0] not in STABLE_TYPES)
    return {
        "intergenic_share": round(nofeat / aligned, 6) if aligned else None,
        "antisense_share": round(anti_assigned / (assigned + anti_assigned), 6) if assigned + anti_assigned else None,
        # Fit over genes of antisense on sense reads per base. Kept for reference: on the calibration
        # samples its intercept overestimated added DNA 1.1-1.5 times and its slope rose with DNA.
        "floor_a": a, "leakage_b": b, "n_genes_fit": len(xs),
        # antisense reads per base over all genes outside rRNA / tRNA: an upper bound on the even
        # background that stays informative at low depth, where the median-based fit gives 0
        "antisense_per_base": round(anti_total / bases, 8) if bases else None,
        "dna_fraction_fit": (max(0.0, 2 * a * genome_length / aligned) if a is not None and genome_length and aligned
                             else None),
        "aligned_units": aligned,
    }


# ------------------------------------------------------------------------------ assembly

def read_run_metadata(path: str | None, runs: list) -> list:
    """Rows of a run table (e.g. the atlas manifest's runs.tsv) for the sample's runs."""
    wanted = {r["run"]: dict(r) for r in runs}
    keep = ("library_strategy", "library_source", "library_selection", "library_layout", "instrument_platform",
            "instrument_model", "read_count", "base_count", "first_public", "GSM", "GSE")
    if path and os.path.exists(path):
        with open(path, encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                if row.get("run_accession") in wanted:
                    wanted[row["run_accession"]].update({k: row[k] for k in keep if row.get(k)})
    return list(wanted.values())


def collect(args) -> dict:
    s = args.sample
    features = read_feature_types(args.gff)
    sense = read_count_column(args.counts, s)
    antisense = read_count_column(args.antisense, s)
    assignment = read_summary_column(args.counts + ".summary", s)
    anti_assignment = read_summary_column(args.antisense + ".summary", s)
    with open(args.bam_qc, encoding="utf-8") as fh:
        bam = json.load(fh)
    vg = read_vg_stats(args.vg_stats)
    reads = read_fastp(args.fastp)
    fastp_insert = reads.pop("fastp_insert")
    reads["length_hist"], reads["length_quantiles"], reads["overrepresented"], reads["deduplicated_pct"] = {}, {}, {}, {}
    for mate, path in (("r1", args.fastqc_r1), ("r2", args.fastqc_r2)):
        if path:
            fq = read_fastqc(path)
            reads["length_hist"][mate] = fq["length_hist"]
            reads["length_quantiles"][mate] = length_quantiles(fq["length_hist"])
            reads["overrepresented"][mate] = fq["overrepresented"]
            reads["deduplicated_pct"][mate] = fq["deduplicated_pct"]
    comp = composition(sense, features)
    comp["antisense_assigned"] = anti_assignment.get("Assigned", 0)
    stable = sum(comp["by_type"].get(t, 0) for t in STABLE_TYPES)
    aligned, mapped = vg.get("aligned"), bam.get("bam_mapped")
    profile = read_gene_body(args.gene_body) if args.gene_body else []
    dna = dna_estimates(sense, antisense, features, assignment, anti_assignment, bam.get("genome_length"))
    gc = {}
    if args.coverage and args.bed and os.path.exists(args.coverage):
        dna.update(coverage_background(args.coverage, args.bed))      # includes dna_fraction_est
        seqs = gc_bias.read_fasta(args.genome) if args.genome and os.path.exists(args.genome) else None
        if seqs:
            gc = gc_bias.fit_files(args.coverage, args.bed, None, seqs)
        # background_share: antisense depth inside genes; background_share_gc: the same with the GC bias taken off
        dna.update(gene_background(args.coverage, args.bed, gc, seqs))
    versions = {}
    if args.versions and os.path.exists(args.versions):
        with open(args.versions, encoding="utf-8") as fh:
            versions = json.load(fh)
    species = {}
    if args.species and os.path.exists(args.species):
        with open(args.species, encoding="utf-8") as fh:
            species = json.load(fh)
    return {
        "sample": s,
        "pipeline": versions,
        "runs": read_run_metadata(args.run_metadata, json.loads(args.runs) if args.runs else []),
        "reads": reads,
        "fragment": {"tlen_hist": bam.get("tlen_hist", []), "fastp_insert_hist": fastp_insert["histogram"],
                     "fastp_insert_peak": fastp_insert["peak"], "fastp_insert_unknown": fastp_insert["unknown"]},
        "alignment": {"vg_stats": vg, "bam_mapped": mapped,
                      # reads that align to the graph but are not placed on the reference path
                      "off_reference_fraction": round((aligned - mapped) / aligned, 6) if aligned and mapped is not None
                      else None,
                      "substitution_rate": round(vg["substitution_bp"] / reads["after"]["total_bases"], 6)
                      if vg.get("substitution_bp") is not None and reads["after"].get("total_bases") else None},
        "strand": read_strand(args.strand, s),
        "assignment": assignment,
        "antisense_assignment": anti_assignment,
        # read ladder, in the unit each tool reports (fastp and vg: reads; featureCounts: reads or fragments)
        "ladder": {"reads_in": reads["before"].get("total_reads"), "reads_kept": reads["after"].get("total_reads"),
                   "reads_aligned": aligned, "reads_on_reference": mapped, "assigned": assignment.get("Assigned"),
                   "assigned_not_stable_rna": assignment.get("Assigned", 0) - stable if assignment.get("Assigned") else None,
                   "counting_unit": "fragments" if reads["after"].get("read2_mean_length") else "reads"},
        "composition": comp,
        "dna": dna,
        "gene_body": profile,
        "gene_body_slope": gene_body_slope(profile),
        # GC bias from the coverage track, within genes (gc_bias.py); {} without the reference FASTA
        "gc_bias": gc,
        "coverage":{"file": os.path.basename(args.coverage) if args.coverage else None, "bin_size": bam.get("bin_size")},
        "species": species,
    }


def tool_versions() -> dict:
    out = {}
    for tool, cmd in VERSION_COMMANDS.items():
        res = subprocess.run(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        m = re.search(r"\d+\.\d+(\.\d+)*[\w.-]*", res.stdout)
        out[tool] = m.group(0) if m and res.returncode in (0, 1) else None
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("bam")
    b.add_argument("--bam", required=True)
    b.add_argument("--strand", required=True, help="the sample's strandedness table")
    b.add_argument("--sample", required=True)
    b.add_argument("--bed", required=True, help="counting annotation BED")
    b.add_argument("--coverage", required=True, help="output .npz")
    b.add_argument("--out", required=True)
    v = sub.add_parser("versions")
    v.add_argument("--commit", default="")
    v.add_argument("--package-version", default="")
    v.add_argument("--annotation", default="")
    v.add_argument("--out", required=True)
    c = sub.add_parser("collect")
    for name in ("sample", "fastp", "vg-stats", "strand", "counts", "antisense", "gff", "bam-qc", "out"):
        c.add_argument("--" + name, required=True)
    for name in ("fastqc-r1", "fastqc-r2", "gene-body", "species", "versions", "coverage", "bed", "genome", "runs", "run-metadata"):
        c.add_argument("--" + name, default=None)
    args = ap.parse_args(argv)
    if args.cmd == "bam":
        strand = read_strand(args.strand, args.sample)
        out = bam_qc(args.bam, strand.get("call", "unstranded"), strand.get("layout", "SE"), args.bed, args.coverage)
    elif args.cmd == "versions":
        out = {"commit": args.commit, "package_version": args.package_version, "annotation": args.annotation,
               "versions": tool_versions()}
    else:
        out = collect(args)
    with open(args.out + ".part", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    os.replace(args.out + ".part", args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
