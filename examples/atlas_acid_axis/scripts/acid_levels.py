"""metadata_acid.tsv: the atlas metadata with a column `acid` for the acid axis of this example.

  acid      samples with an acid treatment (`stress_family` pH, `treatment` acid), whatever the exposure: a shock of
            minutes or growth at the low pH from inoculation
  neutral   the untreated samples of the same study (standard RNA-seq)

Only studies that have both levels get them, so that every study can be compared within itself: a study with acid
samples alone (GSE66481, GSE169499, GSE260455) has an empty cell, as every other sample has, and `ecoli_atlas axes`
scores those without fitting on them. With a QC table, only the samples of the model (`in_model`) count.

    python scripts/acid_levels.py METADATA_TSV OUT_TSV [SAMPLE_QC_TSV]"""
import sys

import pandas as pd


def acid_levels(m: pd.DataFrame, in_model: pd.Series | None = None) -> pd.Series:
    """The level of every row of the metadata ('' for none)"""
    ok = pd.Series(True, index=m.index) if in_model is None else in_model
    acid = ok & (m["stress_family"] == "pH") & (m["treatment"] == "acid")
    neutral = ok & (m["treated"] == "false") & (m["standard_rnaseq"] == "true")
    both = set(m.loc[acid, "GSE"]) & set(m.loc[neutral, "GSE"])
    level = pd.Series("", index=m.index)
    level[acid & m["GSE"].isin(both)] = "acid"
    level[neutral & m["GSE"].isin(both)] = "neutral"
    return level


if __name__ == "__main__":
    src, out = sys.argv[1:3]
    m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    in_model = None
    if len(sys.argv) > 3:
        qc = pd.read_csv(sys.argv[3], sep="\t", dtype=str, index_col=0)
        in_model = m["GSM"].map(qc["in_model"]).notna()
    m["acid"] = acid_levels(m, in_model)
    m.to_csv(out, sep="\t", index=False)
    t = m[m["acid"] != ""].groupby(["GSE", "acid"]).size().unstack(fill_value=0)
    print(t.to_string(), file=sys.stderr)
