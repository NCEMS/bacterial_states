"""metadata_csrA.tsv: the atlas metadata with a column `csrA` for the csrA axis of this example.

The column is taken from samples.csv: `wild_type` and `csrA_mutant` for the two groups that are compared within each of
the three studies, an empty cell for every other sample (`ecoli_atlas axes` scores those without fitting on them).

    python scripts/csrA_levels.py METADATA_TSV SAMPLES_CSV OUT_TSV"""
import sys

import pandas as pd

if __name__ == "__main__":
    src, sheet, out = sys.argv[1:4]
    m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    s = pd.read_csv(sheet, dtype=str, keep_default_na=False).set_index("sample")
    missing = sorted(set(s.index) - set(m["GSM"]))
    if missing:
        sys.exit(f"{sheet}: not in {src}: {', '.join(missing)}")
    m["csrA"] = m["GSM"].map(s["csrA"]).fillna("")
    m.to_csv(out, sep="\t", index=False)
    print(m[m["csrA"] != ""].groupby(["GSE", "csrA"]).size().to_string(), file=sys.stderr)
