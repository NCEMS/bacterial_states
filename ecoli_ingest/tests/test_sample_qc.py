"""Per-sample QC record: parsers and derived values (no tools needed)."""
import importlib.util
import json
import sys
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "src" / "ecoli_ingest" / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import sample_qc         # noqa: E402
import species_metrics   # noqa: E402


def test_strand_expressions():
    plus, minus = sample_qc.strand_expressions("forward", "SE")
    assert (plus, minus) == ("!flag.reverse", "flag.reverse")
    assert sample_qc.strand_expressions("reverse", "SE") == (minus, plus)        # reverse library: swapped
    p_pe, m_pe = sample_qc.strand_expressions("forward", "PE")
    assert "flag.read1 && !flag.reverse" in p_pe and "flag.read2 && flag.reverse" in p_pe
    assert sample_qc.strand_expressions("reverse", "PE") == (m_pe, p_pe)
    assert sample_qc.strand_expressions("unstranded", "PE") == (None, None)


FASTQC = """##FastQC\t0.12.1
>>Basic Statistics\tpass
#Measure\tValue
Total Sequences\t1000
>>END_MODULE
>>Sequence Length Distribution\twarn
#Length\tCount
15\t100.0
16\t300.0
40-44\t600.0
>>END_MODULE
>>Sequence Duplication Levels\tfail
#Total Deduplicated Percentage\t38.5
#Duplication Level\tPercentage of total
1\t20.0
>>END_MODULE
>>Overrepresented sequences\twarn
#Sequence\tCount\tPercentage\tPossible Source
ACGTACGT\t50\t5.0\tNo Hit
TTTTGGGG\t20\t2.0\tTruSeq Adapter
>>END_MODULE
"""


def test_read_fastqc_and_length_quantiles(tmp_path):
    z = tmp_path / "s_clean_R1_fastqc.zip"
    with zipfile.ZipFile(z, "w") as fh:
        fh.writestr("s_clean_R1_fastqc/fastqc_data.txt", FASTQC)
    fq = sample_qc.read_fastqc(str(z))
    assert fq["length_hist"] == [[15, 100], [16, 300], ["40-44", 600]]          # ranges kept as FastQC writes them
    assert fq["deduplicated_pct"] == 38.5
    assert fq["overrepresented"][0] == ["ACGTACGT", 50, 5.0, "No Hit"] and len(fq["overrepresented"]) == 2
    q = sample_qc.length_quantiles(fq["length_hist"])
    assert (q["q01"], q["q05"], q["q25"], q["q50"], q["q99"]) == (15, 15, 16, 40, 40)


VG_STATS = """Total alignments: 1000
Total primary: 1000
Total secondary: 0
Total aligned: 990
Total perfect: 700
Total gapless (softclips allowed): 980
Total paired: 1000
Total properly paired: 970
Alignment score: mean 46.5, median 47, stdev 3.5, max 48 (400 reads)
Mapping quality: mean 52.1, median 60, stdev 16.2, max 60 (600 reads)
Insertions: 10 bp in 9 read events
Deletions: 12 bp in 8 read events
Substitutions: 150 bp in 150 read events
Softclips: 200 bp in 30 read events
Total time: 10.5 seconds
Speed: 95.2 reads/second
Total time: 123 seconds
Speed: 123 reads/second
"""


def test_read_vg_stats_ignores_placeholder_lines(tmp_path):
    p = tmp_path / "s_giraffe.stats.txt"
    p.write_text(VG_STATS)
    v = sample_qc.read_vg_stats(str(p))
    assert (v["total"], v["aligned"], v["perfect"], v["gapless"], v["properly_paired"]) == (1000, 990, 700, 980, 970)
    assert (v["score_mean"], v["score_median"], v["mapq_mean"], v["mapq_stdev"]) == (46.5, 47.0, 52.1, 16.2)
    assert (v["substitution_bp"], v["insertion_bp"], v["deletion_events"], v["softclip_bp"]) == (150, 10, 8, 200)
    assert (v["time_seconds"], v["reads_per_second"]) == (10.5, 95.2)            # the real lines, not 123


def test_gene_body_slope(tmp_path):
    p = tmp_path / "gb.txt"
    p.write_text("Percentile\t" + "\t".join(map(str, range(1, 101))) + "\ns_sort\t" + "\t".join(["5.0"] * 100) + "\n")
    flat = sample_qc.read_gene_body(str(p))
    assert len(flat) == 100 and sample_qc.gene_body_slope(flat) == 0.0
    falling = [200.0 - i for i in range(100)]                                   # more coverage at the 5' end
    assert sample_qc.gene_body_slope(falling) < -0.5
    assert sample_qc.gene_body_slope([]) is None


GFF = "##gff-version 3\n" + "".join(
    f"NC_1\t{src}\tgene\t1\t{length}\t.\t+\t.\tID={fid};feature_type={ftype};source={source};symbol={sym}\n"
    for fid, ftype, source, src, sym, length in [
        ("CDS_b0002_thrA", "CDS", "NCBI", "RefSeq", "thrA", 1000), ("CDS_b0003_thrB", "CDS", "NCBI", "RefSeq", "thrB", 500),
        ("rRNA_b0201_rrsH", "rRNA", "NCBI", "RefSeq", "rrsH", 1500), ("rRNA_b0204_rrlH", "rRNA", "NCBI", "RefSeq", "rrlH", 2900),
        ("rRNA_b0205_rrfH", "rRNA", "NCBI", "RefSeq", "rrfH", 120), ("tRNA_b0202_ileV", "tRNA", "NCBI", "RefSeq", "ileV", 77),
        ("ncRNA_b2621_ssrA", "ncRNA", "NCBI", "RefSeq", "ssrA", 363), ("ncRNA_b3123_rnpB", "ncRNA", "NCBI", "RefSeq", "rnpB", 377),
        ("ncRNA_Thr_leader", "ncRNA", "Rfam", "Rfam", "Thr_leader", 120), ("pseudo_b0240_crl", "pseudo", "NCBI", "RefSeq", "crl", 300),
    ])


def test_composition_by_type_and_family(tmp_path):
    (tmp_path / "a.gff").write_text(GFF)
    features = sample_qc.read_feature_types(str(tmp_path / "a.gff"))
    assert features["ncRNA_Thr_leader"] == ("Rfam", "Thr_leader") and features["rRNA_b0201_rrsH"] == ("rRNA", "rrsH")
    sense = {"CDS_b0002_thrA": (100, 1000), "CDS_b0003_thrB": (50, 500), "rRNA_b0201_rrsH": (4000, 1500),
             "rRNA_b0204_rrlH": (6000, 2900), "rRNA_b0205_rrfH": (30, 120), "tRNA_b0202_ileV": (70, 77),
             "ncRNA_b2621_ssrA": (300, 363), "ncRNA_b3123_rnpB": (40, 377), "ncRNA_Thr_leader": (9, 120),
             "pseudo_b0240_crl": (1, 300)}
    comp = sample_qc.composition(sense, features)
    assert comp["by_type"] == {"CDS": 150, "rRNA": 10030, "tRNA": 70, "ncRNA": 340, "Rfam": 9, "pseudo": 1}
    assert comp["by_family"] == {"16S": 4000, "23S": 6000, "5S": 30, "ssrA": 300, "rnpB": 40, "ssrS": 0, "ffs": 0, "tRNA": 70}
    # features under 200 nt outside rRNA / tRNA: the Rfam leader (120 nt); the tRNA and 5S genes do not count
    assert comp["short_features"] == {"max_length": 200, "reads": 9}


def test_dna_estimates_recover_floor_and_leakage():
    import random
    rng = random.Random(3)
    features, sense, anti = {}, {}, {}
    floor, leak = 0.002, 0.01                    # antisense reads per base = floor + leak * sense reads per base
    for i in range(400):
        fid, length = f"CDS_g{i}", rng.randrange(300, 3000)
        features[fid] = ("CDS", f"g{i}")
        s = int(length * rng.uniform(0, 5))
        sense[fid] = (s, length)
        anti[fid] = (round(length * floor + leak * s), length)
    for i in range(5):                           # a real antisense RNA; and rRNA, which is left out
        anti[f"CDS_g{i}"] = (50_000, sense[f"CDS_g{i}"][1])
    features["rRNA_x"], sense["rRNA_x"], anti["rRNA_x"] = ("rRNA", "rrsA"), (10 ** 6, 1500), (10 ** 5, 1500)
    assigned = sum(v[0] for v in sense.values())
    d = sample_qc.dna_estimates(sense, anti, features, {"Assigned": assigned, "Unassigned_NoFeatures": assigned // 9},
                                {"Assigned": sum(v[0] for v in anti.values())}, 4_641_652)
    assert d["n_genes_fit"] == 400
    assert d["floor_a"] == pytest.approx(floor, rel=0.25) and d["leakage_b"] == pytest.approx(leak, rel=0.15)
    assert d["intergenic_share"] == pytest.approx(0.1, abs=0.001)
    assert d["dna_fraction_fit"] == pytest.approx(2 * d["floor_a"] * 4_641_652 / d["aligned_units"])
    assert 0 < d["antisense_share"] < 1


def test_hashed_ids_and_species_metrics_skip(tmp_path):
    ids = species_metrics.HashedIds(f"SRR1.{i}" for i in range(0, 20000, 2))
    assert len(ids) == 10000 and "SRR1.4" in ids and "SRR1.5" not in ids and "other" not in ids
    (tmp_path / "all.txt").write_text(
        "40.00\t80\t0\t-\t1\troot\n35.00\t70\t0\tF\t543\t  Enterobacteriaceae\n 2.00\t4\t0\tG\t561\t    Escherichia\n"
        " 1.00\t2\t2\tS\t562\t      Escherichia coli\n 1.00\t2\t0\tG\t590\t    Salmonella\n 1.00\t2\t2\tS\t28901\t      Salmonella enterica\n")
    rows = ["readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches"]
    rows += [f"SRR1.{i}\ts\t562\t100\t0\t50\t50\t1" for i in (1, 3, 5)] + [f"SRR1.{i}\ts\t28901\t100\t0\t50\t50\t1" for i in (2, 4)]
    (tmp_path / "cf.tsv").write_text("\n".join(rows) + "\n")
    cf, rep = str(tmp_path / "cf.tsv"), str(tmp_path / "all.txt")
    assert species_metrics.species_metrics(cf, rep)["pct_escherichia_shigella"] == 60.0
    m = species_metrics.species_metrics(cf, rep, ids, "_nostable")              # the even ids are on rRNA / tRNA genes
    assert m == {"species_reads_nostable": 3, "pct_escherichia_shigella_nostable": 100.0, "top_other_genus_nostable": "",
                 "pct_top_other_genus_nostable": 0.0}
    assert species_metrics.n_classified_input(cf) == 5


def test_sample_column_and_summary(tmp_path):
    counts = tmp_path / "counts.txt"
    counts.write_text("# Program:featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tresults/A_rep1/vg/A_rep1_sort.bam\t"
                      "results/A_rep10/vg/A_rep10_sort.bam\nCDS_x\tNC_1\t1\t100\t+\t100\t7\t70\n")
    assert sample_qc.read_count_column(str(counts), "A_rep1") == {"CDS_x": (7, 100)}       # not confused with A_rep10
    assert sample_qc.read_count_column(str(counts), "A_rep10") == {"CDS_x": (70, 100)}
    summary = tmp_path / "counts.txt.summary"
    summary.write_text("Status\tresults/A_rep1/vg/A_rep1_sort.bam\tresults/A_rep10/vg/A_rep10_sort.bam\n"
                       "Assigned\t900\t9000\nUnassigned_NoFeatures\t100\t1000\n")
    assert sample_qc.read_summary_column(str(summary), "A_rep1") == {"Assigned": 900, "Unassigned_NoFeatures": 100}
    with pytest.raises(SystemExit):
        sample_qc.read_count_column(str(counts), "missing")


@pytest.mark.parametrize("metrics,early,expected", [
    # E. coli library
    ({"species_reads": 5000, "pct_escherichia_shigella": 92.0, "pct_top_other_genus": 0.9, "top_other_genus": "Salmonella"}, False, "ok"),
    # Salmonella: stopped before alignment and refused after it
    ({"species_reads": 44000, "pct_escherichia_shigella": 0.7, "pct_top_other_genus": 99.2, "top_other_genus": "Salmonella"}, True, "not_ecoli"),
    ({"species_reads": 44000, "pct_escherichia_shigella": 0.7, "pct_top_other_genus": 99.2, "top_other_genus": "Salmonella"}, False, "not_ecoli"),
    # 44 % E. coli with 10 % of all reads in another genus: passes the early check, refused by the full rule
    ({"species_reads": 17000, "pct_escherichia_shigella": 44.0, "pct_top_other_genus": 30.0, "top_other_genus": "Salmonella"}, True, "ok"),
    ({"species_reads": 17000, "pct_escherichia_shigella": 44.0, "pct_top_other_genus": 30.0, "top_other_genus": "Salmonella"}, False, "not_ecoli"),
    # rRNA-rich E. coli library: low share in the all-reads values, but the other genus is a small part of all reads
    ({"species_reads": 3000, "pct_escherichia_shigella": 35.0, "pct_top_other_genus": 15.0, "top_other_genus": "Salmonella"}, True, "ok"),
    # phage infection, also when E. coli is still the majority
    ({"species_reads": 3000, "pct_escherichia_shigella": 75.0, "pct_top_other_genus": 20.0, "top_other_genus": "T4virus"}, True, "phage"),
    ({"species_reads": 3000, "pct_escherichia_shigella": 75.0, "pct_top_other_genus": 20.0, "top_other_genus": "T4virus"}, False, "phage"),
    ({"species_reads": 3000, "pct_escherichia_shigella": 75.0, "pct_top_other_genus": 20.0, "top_other_genus": "Phix174microvirus"}, False, "ok"),
    # E. coli majority with another organism at 21 % of all reads
    ({"species_reads": 30000, "pct_escherichia_shigella": 60.0, "pct_top_other_genus": 35.0, "top_other_genus": "Klebsiella"}, False, "mixed_organism"),
    ({"species_reads": 30000, "pct_escherichia_shigella": 60.0, "pct_top_other_genus": 35.0, "top_other_genus": "Klebsiella"}, True, "ok"),
    # too few informative reads
    ({"species_reads": 40, "pct_escherichia_shigella": 10.0, "pct_top_other_genus": 80.0, "top_other_genus": "Homo"}, False, "no_species"),
])
def test_species_verdict(metrics, early, expected):
    assert species_metrics.species_verdict({**metrics, "centrifuge_reads": 50000}, early=early) == expected


def test_species_verdict_prefers_values_without_stable_rna():
    m = {"centrifuge_reads": 50000, "species_reads": 9000, "pct_escherichia_shigella": 38.0, "pct_top_other_genus": 20.0,
         "top_other_genus": "Salmonella", "species_reads_nostable": 2500, "pct_escherichia_shigella_nostable": 85.0,
         "pct_top_other_genus_nostable": 2.0, "top_other_genus_nostable": "Salmonella"}
    assert species_metrics.species_verdict(m) == "ok"                       # judged without the rRNA / tRNA reads
    assert species_metrics.species_verdict(m, early=True) == "ok"           # the early check uses all reads, leniently
    assert species_metrics.species_verdict(m, {"min_pct_escherichia_shigella": 90.0, "min_pct_foreign_of_all": 0.05}) == "not_ecoli"


def test_coverage_background_estimates_added_dna(tmp_path):
    import numpy as np
    rng = np.random.default_rng(7)
    n = 20000                                             # 2 Mb genome in 100 bp bins
    plus = np.zeros(n)
    minus = np.zeros(n)
    genes = rng.integers(0, n - 10, 600)
    for g in genes:                                       # RNA: one strand per region, strongly expressed
        (plus if rng.random() < 0.5 else minus)[g:g + 10] += rng.gamma(2.0, 3000.0)
    bed = tmp_path / "a.bed"
    bed.write_text("".join(f"NC_1\t{g * 100}\t{(g + 10) * 100}\tCDS:x{i}\t0\t+\n" for i, g in enumerate(genes)))
    results = {}
    for label, dna_depth in (("none", 0.0), ("spiked", 2.0)):       # DNA: the same depth on both strands, everywhere
        p = plus + rng.poisson(dna_depth * 100, n)
        m = minus + rng.poisson(dna_depth * 100, n)
        path = tmp_path / f"{label}.npz"
        np.savez_compressed(path, bin_size=np.asarray(100), strand_call=np.asarray("reverse"),
                            NC_1__plus=p.astype(np.uint32), NC_1__minus=m.astype(np.uint32))
        results[label] = (sample_qc.coverage_background(str(path), str(bed)), 2 * dna_depth * 100 * n / (p.sum() + m.sum()))
    none, _ = results["none"]
    spiked, truth = results["spiked"]
    assert none["dna_fraction_est"] == 0.0 and none["minstrand_cov"] == 0.0
    assert spiked["minstrand_cov"] == pytest.approx(2.0, rel=0.05)
    assert spiked["dna_fraction_est"] == pytest.approx(truth, rel=0.05)
    assert spiked["floor_cov_plus"] < 2.0 < spiked["intergenic_cov_plus"] + 0.2          # low quantiles sit below the mean
    assert spiked["n_intergenic_bins"] > 10000 and spiked["dna_fraction_limit"] > 0


def test_gene_background_and_its_gc_correction(tmp_path):
    """background_share: the antisense depth of the typical gene as a share of everything aligned; with the library's GC
    fit the GC-dependent part of that depth is taken off (background_share_gc)."""
    import numpy as np
    import gc_bias
    rng = np.random.default_rng(3)
    n_genes, glen = 400, 10                                # genes of 10 bins, all on the plus strand, 5 bins apart
    n = n_genes * 15 + 20
    gcs = rng.uniform(0.35, 0.65, n_genes)                 # every gene has its own GC content
    seq, starts = [], []
    for i, g in enumerate(gcs):
        starts.append(len(seq) // 100)
        block = rng.random(15 * 100) < g
        seq.extend(np.where(block, ord("G"), ord("A")).tolist())
    seq.extend([ord("A")] * (n * 100 - len(seq)))
    genome = {"NC_1": np.array(seq, dtype=np.uint8)}
    bed = tmp_path / "a.bed"
    bed.write_text("".join(f"NC_1\t{st * 100}\t{(st + glen) * 100}\tCDS:x{i}\t0\t+\n" for i, st in enumerate(starts)))
    b1, depth = 0.8, 3.0                                   # antisense depth per base: 3 x exp(b1 x), x = (GC - 0.5) * 10
    plus, minus = np.zeros(n), np.zeros(n)
    for st, g in zip(starts, gcs):
        plus[st:st + glen] = 50000.0
        minus[st:st + glen] = depth * 100 * np.exp(b1 * (g - 0.5) * 10)
    plus, minus = np.floor(plus), np.floor(minus)          # the track holds whole numbers
    path = tmp_path / "s.npz"
    np.savez_compressed(path, bin_size=np.asarray(100), NC_1__plus=plus.astype(np.uint32), NC_1__minus=minus.astype(np.uint32))
    plain = sample_qc.gene_background(str(path), str(bed))
    assert plain["background_genes"] == n_genes and "background_share_gc" not in plain
    per_gene = np.array([minus[st:st + glen].sum() / (glen * 100) for st in starts])
    assert plain["background_cov"] == pytest.approx(float(np.median(per_gene)), rel=1e-6)
    assert plain["background_share"] == pytest.approx(2 * plain["background_cov"] * n * 100 / (plus.sum() + minus.sum()), rel=1e-9)
    fit = {"gc_slope": b1, "gc_curv": 0.0, "mean_gc": 0.5}
    both = sample_qc.gene_background(str(path), str(bed), fit, genome)
    assert both["background_share"] == plain["background_share"]                 # the uncorrected value does not depend on the fit
    wgc = gc_bias.window_gc(genome["NC_1"])
    off = np.array([np.log(np.mean(np.exp(b1 * (wgc[st:st + glen] - 0.5) * 10))) for st in starts])
    expected = float(np.median(per_gene * np.exp(-(off - off.mean()))))
    assert both["background_cov_gc"] == pytest.approx(expected, rel=1e-9)
    corrected = per_gene * np.exp(-(off - off.mean()))
    assert corrected.std() / corrected.mean() < 0.2 * per_gene.std() / per_gene.mean()   # the GC-driven spread between genes is gone
    assert "background_share_gc" not in sample_qc.gene_background(str(path), str(bed), {"gc_slope": None}, genome)
    # the stable RNA is not part of the share's denominator: an rRNA gene with a lot of depth changes nothing but the count of bases
    n0 = len(plus)
    bed2 = tmp_path / "b.bed"
    bed2.write_text(bed.read_text() + f"NC_1\t{(n0 - 15) * 100}\t{(n0 - 5) * 100}\trRNA:rRNA_x\t0\t+\n")
    plus2 = plus.copy()
    plus2[n0 - 15:n0 - 5] = 5e6
    path2 = tmp_path / "s2.npz"
    np.savez_compressed(path2, bin_size=np.asarray(100), NC_1__plus=plus2.astype(np.uint32), NC_1__minus=minus.astype(np.uint32))
    with_rrna = sample_qc.gene_background(str(path2), str(bed2))
    assert with_rrna["background_share"] == pytest.approx(plain["background_share"], rel=1e-9)
    assert with_rrna["background_other_bases"] == plain["background_other_bases"] == int(plus.sum() + minus.sum())


def test_gc_bias_recovers_a_within_gene_gc_effect(tmp_path):
    import numpy as np
    import gc_bias
    rng = np.random.default_rng(3)
    n_bins = 30000                                        # 3 Mb genome
    # sequence whose GC changes every 100 bp (35-70%), so the bins of one gene differ in GC
    gc_share = rng.uniform(0.35, 0.70, n_bins)
    seq = np.where(rng.random(n_bins * 100) < np.repeat(gc_share, 100), np.frombuffer(b"G", np.uint8)[0], np.frombuffer(b"A", np.uint8)[0])
    (tmp_path / "g.fna").write_text(">NC_1 test genome\n" + seq.astype(np.uint8).tobytes().decode() + "\n")
    genome = gc_bias.read_fasta(str(tmp_path / "g.fna"))
    gcw = gc_bias.window_gc(genome["NC_1"])
    slope, curv, pos = -0.30, -0.20, 0.25                 # true effects on log coverage (GC in 10-point units)
    plus, minus, lines = np.zeros(n_bins), np.zeros(n_bins), []
    for i, start in enumerate(range(10, n_bins - 30, 25)):           # 2 kb genes, alternating strands
        strand = "+" if i % 2 == 0 else "-"
        level = rng.lognormal(3.0, 1.0)                   # expression differs a lot between genes
        b = np.arange(start, start + 20)
        x = (gcw[b] - 0.5) * 10
        rel = (b * 100 + 50 - start * 100) / 2000.0
        rel = rel if strand == "+" else 1 - rel
        depth = level * np.exp(slope * x + curv * x ** 2 + pos * rel)
        (plus if strand == "+" else minus)[b] = rng.poisson(depth * 100)
        lines.append(f"NC_1\t{start * 100}\t{(start + 20) * 100}\tCDS:CDS_b{i:04d}_g\t0\t{strand}\n")
    (tmp_path / "a.bed").write_text("".join(lines))
    path = tmp_path / "s.cov100.npz"
    np.savez_compressed(path, bin_size=np.asarray(100), strand_call=np.asarray("reverse"),
                        NC_1__plus=plus.astype(np.uint64), NC_1__minus=minus.astype(np.uint64))
    fit = gc_bias.fit_files(str(path), str(tmp_path / "a.bed"), str(tmp_path / "g.fna"))
    xbar = (fit["mean_gc"] - 0.5) * 10
    assert fit["gc_curv"] == pytest.approx(curv, abs=0.02)
    assert fit["gc_slope"] == pytest.approx(slope + 2 * curv * xbar, abs=0.02)     # the slope at the sample's mean GC
    assert fit["pos_slope"] == pytest.approx(pos, abs=0.03)
    assert fit["n_genes"] > 1000 and fit["gc_r2"] > 0.1
    # no effect: slope and curvature near 0; too few genes covered: no estimate
    flat = tmp_path / "flat.npz"
    np.savez_compressed(flat, NC_1__plus=np.where(plus > 0, 2000, 0).astype(np.uint64), NC_1__minus=np.where(minus > 0, 2000, 0).astype(np.uint64))
    f0 = gc_bias.fit_files(str(flat), str(tmp_path / "a.bed"), None, genome)
    assert abs(f0["gc_slope"]) < 1e-6 and abs(f0["gc_curv"]) < 1e-6
    empty = tmp_path / "empty.npz"
    np.savez_compressed(empty, NC_1__plus=np.zeros(n_bins, np.uint64), NC_1__minus=np.zeros(n_bins, np.uint64))
    assert gc_bias.fit_files(str(empty), str(tmp_path / "a.bed"), None, genome) == {}
