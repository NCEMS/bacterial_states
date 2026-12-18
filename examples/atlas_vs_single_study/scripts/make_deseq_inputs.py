"""atlas/deseq_<condition>/: the counts and sample sheet of every within-study pair of a condition (scripts/conditions.py),
for a DESeq2 analysis of that study alone, and pairs.tsv.

    python scripts/make_deseq_inputs.py --data ../../atlas_data --models ../../outputs/models --axes .. [CONDITION ...]   (--axes: the folder of the examples)"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conditions as cn

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True); ap.add_argument("--models", required=True); ap.add_argument("--axes", required=True)
ap.add_argument("--out", default="atlas"); ap.add_argument("conditions", nargs="*", default=list(cn.CONDITIONS))
a = ap.parse_args()
data, models, axes = Path(a.data), Path(a.models), Path(a.axes)
m = cn.load_meta(data, models)
for name in a.conditions:
    c = cn.CONDITIONS[name](m, models, axes)
    pairs = cn.pairs_of(c["value"], m["GSE"])
    out = Path(a.out) / f"deseq_{name}"
    out.mkdir(parents=True, exist_ok=True)
    samples = sorted({s for p in pairs for s in p["low_samples"] + p["high_samples"]})
    C = pd.read_csv(data / "atlas_v2_counts.tsv", sep="\t", usecols=["Feature_ID"] + samples, index_col=0)
    C = C[~C.index.str.match(r"^(rRNA|tRNA)_")]                    # not model features
    rows = []
    for p in pairs:
        ids = p["low_samples"] + p["high_samples"]
        side = pd.Series(["low"] * len(p["low_samples"]) + ["high"] * len(p["high_samples"]), index=ids)
        strain = m.loc[ids, "strain_name"]
        both = pd.crosstab(strain, side)
        use_strain = len(both) > 1 and (both > 0).all().all()       # every strain on both sides: a factor of the design
        pd.DataFrame({"side": side, "strain": strain.str.replace(r"\W", "_", regex=True)}).to_csv(out / f"{p['pair']}.samples.tsv", sep="\t")
        C[ids].to_csv(out / f"{p['pair']}.counts.tsv", sep="\t")
        rows.append({"pair": p["pair"], "gse": p["gse"], "low": p["low"], "high": p["high"], "n_low": len(p["low_samples"]),
                     "n_high": len(p["high_samples"]), "design": "~ strain + side" if use_strain else "~ side",
                     "split": int(m.loc[ids[0], "split"])})
    pd.DataFrame(rows).to_csv(out / "pairs.tsv", sep="\t", index=False)
    print(f"{name}: {len(rows)} pairs in {len({r['gse'] for r in rows})} studies -> {out}", file=sys.stderr)
