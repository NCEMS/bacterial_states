"""Paths and settings shared by the scripts of this example.

The example folder holds the tracked tables (reads.tsv, sample_states.tsv) and what a run writes: atlas/ (or $ATLAS_OUT)
with genotype_samples.tsv, genotype_tables/ and genotype_figures/, and breseq/reference/ (the reference and its indexes
for breseq and bowtie2). Reads, breseq runs and the loci BAMs go to $SCR (default: scratch/ in the example folder); a
full run needs several hundred GB there."""
import os
from pathlib import Path

EX = Path(__file__).resolve().parents[1]
ROOT = EX.parents[1]
SCR = Path(os.environ.get("SCR", EX / "scratch"))
ATLAS = EX / os.environ.get("ATLAS_OUT", "atlas")
RESULTS, FIGURES, REFERENCE = ATLAS / "genotype_tables", ATLAS / "genotype_figures", EX / "breseq" / "reference"
ANNOTATION = ROOT / "resources/annotation"     # the inGEST core bundle (`ecoli_ingest download core`)
GBK = ANNOTATION / "GCF_000005845.2_ASM584v2_genomic.gbff"      # NC_000913.3 (= U00096.3), NCBI GenBank flat file
BUNDLE_FASTA = ANNOTATION / "GCF_000005845.2_ASM584v2_genomic.fna"
FASTA = REFERENCE / "NC_000913.fasta"          # the bundle FASTA, renamed NC_000913 as in the GenBank LOCUS line
GENOME_INDEX, LOCI_INDEX = REFERENCE / "NC_000913", REFERENCE / "loci"
FEATURES = ROOT / "resources/annotation/GCF_000005845.2_ASM584v2_counting_v2.features.tsv"
SAMPLES, READS, STATES = ATLAS / "genotype_samples.tsv", EX / "reads.tsv", EX / "sample_states.tsv"

SETS = ["FlhDC", "FliA", "Crp", "RpoS", "ArcA", "Fnr", "NarL", "IHF", "Fur"]   # RegulonDB regulons (whole)

# Studies left out of the trend-line fit, the lineage markers, the tests and the figures; kept, flagged, in the
# per-sample tables. Only what the parent example leaves out, and the mixed libraries (scripts/mixed.py): no study is
# left out for a genotype that its GEO record does not state (GSE224463, GSE64021: see the README).
EXCLUDE_STUDIES = {
    # no longer in the LB subsets of the parent example (figures.pca): sequenced before they were taken out
    "GSE224606": "grown at 24 °C (the LB subsets take 37 °C or an unstated temperature)",
}
EXCLUDE_SAMPLES = {}        # single samples left out in the same way: {gsm: reason}
try:
    from ecoli_atlas.figures.pca import LB_EXCLUDED_SAMPLES, LB_EXCLUDED_STUDIES
    for g, r in LB_EXCLUDED_STUDIES.items():        # a study with a reason of its own above keeps it, with this one added
        EXCLUDE_STUDIES[g] = "; ".join(x for x in (EXCLUDE_STUDIES.get(g), f"not in the LB subsets: {r}") if x)
    EXCLUDE_SAMPLES.update({g: f"not in the LB subsets: {r}" for g, r in LB_EXCLUDED_SAMPLES.items()})
except ImportError:          # the steps that only run tools (fetch, breseq, loci) need no ecoli_atlas
    pass
CONTROLS = ("GSE271069", "GSE147611")    # the read-based examples' samples: controls, not of the LB subsets
