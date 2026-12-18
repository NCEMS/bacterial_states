"""metadata_acid.tsv: the atlas metadata with the columns `acid`, `acid_pair` and `acid_pH` for the acid axis of this
example.

  acid       acid / neutral for the samples of the matched pairs below, empty for every other sample
  acid_pair  the name of the pair (`<GSE>:<strain>`)
  acid_pH    the pH of the culture as the GEO record gives it (`PH`), empty where it gives none

A pair is the acid samples of one strain and that strain's own samples in the same study and medium at neutral pH
(`PAIRS`, read from the GEO records). Chosen by hand, since the metadata alone does not say which untreated samples of
a study are the counterpart of its acid samples. Left out:

  - mutant strains, with or without matched samples (user decision 2026-12-15): the HU mutants of GSE134667, the
    deletion strains of GSE111094, the olsFC plasmid strain of GSE233657 (ornithine lipids, built to resist acid).
    Kept: the genome-reduced DGF-298 of GSE221155 and the empty-vector strain of GSE233657
  - untreated samples that are no counterpart of an acid sample: other media (GSE221155: other carbon sources, LB, nucleosides,
    MG1655, aldA knock-ins), a second set of the wild type (GSE134667 `SCV96_1-3`) and one glucose culture of
    GSE221155 that is no glucose culture by its expression (`W3110_glc__1`)
  - GSE225782 and GSE226409: citric acid for 6 h, then taken away and the cells resuspended overnight before sampling,
    so the cells were not in acid when sampled
  - GSE111094 (user decision 2026-12-16): its wild type at pH 5.5 (GSM3108934-35) has no neutral wild type of its own.
    The only one, `WT rep1-2` (GSM3022135-36), was deposited apart from it, with another set of deletion strains, and
    lies 1.9 score units below the twenty M9 glucose cultures of the study's deletion strains on the between-study
    axis, which lie together whichever deposit they are from: the two sides of a pair have to be of one deposit
  - studies with acid samples alone (GSE66481, GSE169499, GSE260455)

`ecoli_atlas axes` scores the samples without a level and does not fit on them. With a QC table, a sample outside the
model (`in_model`) gets no level.

    python scripts/acid_levels.py METADATA_TSV OUT_TSV [SAMPLE_QC_TSV]"""
import sys

import pandas as pd


def gsm(first: int, n: int) -> list:
    return [f"GSM{first + i}" for i in range(n)]


# (study, strain as named in the pair, acid condition, neutral condition, acid samples, neutral samples)
PAIRS = [
    ("GSE134667", "MG1655", "LB pH 5", "LB pH 7", gsm(3963067, 3), gsm(3963049, 3)),
    # Not a pair of this example (user decision 2026-12-17): GSE219022, MG1655 in LB 30 min after a shift from pH 7.6 to
    # pH 5.8 or 4.4, is a short acid shift, not growth at low pH. The axis fitted on the four other studies still scores
    # its acid samples above its own neutral ones (median +0.46, every pair in order, all 8 seeds), and the direction
    # hardly changes without it (cosine 0.92 with the five-study fit, scores r 0.97 over the atlas).
    # the medium of the pH 5 cultures is not given: the glucose cultures of the same strain (user decision 2026-12-15).
    # W3110: `W3110_glc__2` and the two `W3110_WT_glc`; `W3110_glc__1` (GSM6846464) is left out, since it has the
    # glycerol regulon as high as the glycerol cultures and lies with them in the embedding, not with its replicate
    ("GSE221155", "W3110", "pH 5", "glucose", gsm(6846476, 2), ["GSM6846465", "GSM6846484", "GSM6846485"]),
    ("GSE221155", "DGF-298", "pH 5", "glucose", gsm(6846452, 2), gsm(6846440, 2)),
    # the base medium differs with the pH (MOPS at pH 7.4, M9 at the acid pH)
    ("GSE233657", "empty vector", "M9 glucose pH 5.8", "MOPS glucose pH 7.4", gsm(7431987, 2), gsm(7431985, 2)),
    ("GSE291667", "MG1655", "LB pH 4.8", "LB pH 6.8", gsm(8839571, 3), gsm(8839574, 3)),
]


# pH of the cultures as the GEO records give it: (acid, neutral) per study, None where the record gives none (the
# glucose cultures of GSE221155). GSE233657: 5.8 in the sample titles and
# fields, 5.4 in the study's design text; the sample fields are taken. GSE219022 has two acid pH values (`PH_SAMPLE`).
PH = {"GSE134667": (5.0, 7.0), "GSE219022": (5.8, 7.6), "GSE221155": (5.0, None),
      "GSE233657": (5.8, 7.4), "GSE291667": (4.8, 6.8)}
PH_SAMPLE = {"GSM6765090": 4.4, "GSM6765096": 4.4}


def acid_levels(m: pd.DataFrame, in_model: pd.Series | None = None) -> pd.DataFrame:
    """`acid`, `acid_pair` and `acid_pH` of every row of the metadata ('' for none)"""
    ok = pd.Series(True, index=m.index) if in_model is None else in_model
    out = pd.DataFrame({"acid": "", "acid_pair": "", "acid_pH": ""}, index=m.index)
    study = dict(zip(m["GSM"], m["GSE"]))
    for gse, strain, _, _, acid, neutral in PAIRS:
        for level, samples in (("acid", acid), ("neutral", neutral)):
            wrong = [s for s in samples if study.get(s) != gse]
            if wrong:
                raise SystemExit(f"{gse} {strain}: not samples of this study in the metadata: {wrong}")
            rows = m["GSM"].isin(samples) & ok
            if not rows.any():
                raise SystemExit(f"{gse} {strain}: no {level} sample in the model")
            out.loc[rows, "acid"] = level
            out.loc[rows, "acid_pair"] = f"{gse}:{strain}"
            ph = PH[gse][0 if level == "acid" else 1]
            out.loc[rows, "acid_pH"] = m.loc[rows, "GSM"].map(lambda g: PH_SAMPLE.get(g, ph)).map(lambda v: "" if v is None else f"{v:g}")
    return out


if __name__ == "__main__":
    src, out = sys.argv[1:3]
    m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    in_model = None
    if len(sys.argv) > 3:
        qc = pd.read_csv(sys.argv[3], sep="\t", dtype=str, index_col=0)
        in_model = m["GSM"].map(qc["in_model"]).notna()
    lv = acid_levels(m, in_model)
    m["acid"], m["acid_pair"], m["acid_pH"] = lv["acid"], lv["acid_pair"], lv["acid_pH"]
    m.to_csv(out, sep="\t", index=False)
    t = m[m["acid"] != ""].groupby(["acid_pair", "acid"]).size().unstack(fill_value=0)[["acid", "neutral"]]
    print(t.to_string(), file=sys.stderr)
    print(f"{m.loc[m['acid'] != '', 'GSE'].nunique()} studies, {len(t)} pairs: {t['acid'].sum()} acid and {t['neutral'].sum()} neutral samples", file=sys.stderr)
