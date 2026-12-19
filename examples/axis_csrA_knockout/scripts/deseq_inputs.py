"""deseq/<study>.counts.tsv and .samples.tsv for scripts/run_deseq.R: the atlas counts of the wild-type and csrA
samples of every study of samples.csv (column `csrA`), without rRNA and tRNA genes and without genes that have no
read in the study.

    python scripts/deseq_inputs.py COUNTS_TSV SAMPLES_CSV OUT_DIR"""
import sys
from pathlib import Path

import pandas as pd

if __name__ == "__main__":
    counts_path, sheet, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(sheet, dtype=str, keep_default_na=False).set_index("sample")
    s = s[s["csrA"] != ""]
    head = pd.read_csv(counts_path, sep="\t", nrows=0).columns
    counts = pd.read_csv(counts_path, sep="\t", index_col=0, usecols=[head[0]] + [c for c in head if c in s.index])
    counts = counts[~counts.index.str.startswith(("rRNA_", "tRNA_"))]
    for study, x in s.groupby("study", sort=False):
        k = counts[x.index]
        k[k.sum(axis=1) > 0].to_csv(out / f"deseq_{study}_counts.tsv", sep="\t")
        x[["csrA"]].to_csv(out / f"deseq_{study}_samples.tsv", sep="\t")
        print(f"{study}: {(x['csrA'] == 'wild_type').sum()} wild type, {(x['csrA'] == 'csrA_mutant').sum()} csrA", file=sys.stderr)
