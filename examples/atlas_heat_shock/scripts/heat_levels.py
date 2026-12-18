"""metadata_heat.tsv: the atlas metadata with the columns `heat`, `heat_pair`, `heat_temperature` and `heat_minutes`
for the heat-shock axis of this example.

  heat              heat / control for the samples of the matched pairs below, empty for every other sample
  heat_pair         the name of the pair (`<GSE>:<what>`)
  heat_temperature  the temperature of the culture as the GEO record gives it, empty where it gives none
  heat_minutes      how long the heated culture was at that temperature, empty where the record gives no time

A pair is the heat-shocked samples of one strain and that strain's own unheated samples in the same study, deposit and
medium (`PAIRS`, read from the GEO records and chosen by hand). Only short exposures (user decisions 2026-12-16):

  in   GSE144942  K-12, 42 C for 10 min against 37 C (total RNA; the immunoprecipitated RNA is not in the model)
       GSE211824  K-12, 45 C against 37 C, the early-log cultures; the record does not say how long the cultures were
                  at 45 C. Its stationary-phase cultures (45 C against 37 C) are left out (user decision 2026-12-16)
       GSE64021   MG1655 resuspended in MOPS medium at 48 C for 15 min to 2 h against the MOPS cultures of 1 h and 2 h
                  (the 4 h sample is left out: no longer a short exposure)
       GSE48151   MG1655, heat shock for 15, 30 and 60 min. The record names neither the temperature nor the control.
                  The heat-shocked samples are minimal-medium cultures by the model's call (p(minimal) 1.0, the study's
                  LB culture 0.0) and lie nearer to the `MOPS-P 0h` samples in the embedding (5.8 to 6.0 atlas SDs
                  against 9.1 for the LB culture), so those two samples, the start of the phosphate series, are the control
  out  cultures grown or adapted at high temperature (GSE132442, GSE140478, GSE213676, GSE227624, and the wild type
       of GSE195509, 4.5 h at 42 C): growth temperature is the temperature axis of ../atlas_temperature_axis
       mutant strains: the degP deletion strains of GSE195509 (its only short exposure), the toxin-antitoxin deletion
       strain of GSE141320
       heat-shocked samples without an unheated sample of their own: GSE141320 (wild type at 45 C, its 37 C samples are
       chloramphenicol-treated or plasmid strains), GSE149024 and GSE330026 (every sample heated)

With a QC table, a sample outside the model (`in_model`) gets no level.

    python scripts/heat_levels.py METADATA_TSV OUT_TSV [SAMPLE_QC_TSV]"""
import sys

import pandas as pd


def gsm(first: int, n: int) -> list:
    return [f"GSM{first + i}" for i in range(n)]


# (study, name of the pair, heated samples, control samples, temperature heated / control, minutes per heated sample or None)
PAIRS = [
    ("GSE144942", "K-12", gsm(4301242, 2), gsm(4301240, 2), (42, 37), 10),
    ("GSE211824", "K-12 early log", gsm(6503020, 3), gsm(6503014, 3), (45, 37), None),
    ("GSE64021", "MG1655 in MOPS", gsm(1562983, 4), gsm(1562988, 2), (48, None),
     {"GSM1562983": 15, "GSM1562984": 30, "GSM1562985": 60, "GSM1562986": 120}),
    ("GSE48151", "MG1655", ["GSM1170026", "GSM1170027", "GSM1170029", "GSM1170030", "GSM1170031", "GSM1170032"], gsm(1170033, 2), (None, None),
     {"GSM1170026": 15, "GSM1170027": 15, "GSM1170029": 30, "GSM1170030": 30, "GSM1170031": 60, "GSM1170032": 60}),
]


def heat_levels(m: pd.DataFrame, in_model: pd.Series | None = None) -> pd.DataFrame:
    """`heat`, `heat_pair`, `heat_temperature` and `heat_minutes` of every row of the metadata ('' for none)"""
    ok = pd.Series(True, index=m.index) if in_model is None else in_model
    out = pd.DataFrame({"heat": "", "heat_pair": "", "heat_temperature": "", "heat_minutes": ""}, index=m.index)
    study = dict(zip(m["GSM"], m["GSE"]))
    for gse, name, heated, control, temps, minutes in PAIRS:
        for level, samples, temp in (("heat", heated, temps[0]), ("control", control, temps[1])):
            wrong = [s for s in samples if study.get(s) != gse]
            if wrong:
                raise SystemExit(f"{gse} {name}: not samples of this study in the metadata: {wrong}")
            rows = m["GSM"].isin(samples) & ok
            if not rows.any():
                raise SystemExit(f"{gse} {name}: no {level} sample in the model")
            out.loc[rows, "heat"] = level
            out.loc[rows, "heat_pair"] = f"{gse}:{name}"
            out.loc[rows, "heat_temperature"] = "" if temp is None else f"{temp:g}"
            if level == "heat" and minutes is not None:
                out.loc[rows, "heat_minutes"] = m.loc[rows, "GSM"].map(lambda g: minutes[g] if isinstance(minutes, dict) else minutes).map(lambda v: f"{v:g}")
    return out


if __name__ == "__main__":
    src, out = sys.argv[1:3]
    m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    in_model = None
    if len(sys.argv) > 3:
        qc = pd.read_csv(sys.argv[3], sep="\t", dtype=str, index_col=0)
        in_model = m["GSM"].map(qc["in_model"]).notna()
    lv = heat_levels(m, in_model)
    for c in lv.columns:
        m[c] = lv[c]
    m.to_csv(out, sep="\t", index=False)
    t = m[m["heat"] != ""].groupby(["heat_pair", "heat"]).size().unstack(fill_value=0)[["heat", "control"]]
    print(t.to_string(), file=sys.stderr)
    print(f"{m.loc[m['heat'] != '', 'GSE'].nunique()} studies, {len(t)} pairs: {t['heat'].sum()} heat and {t['control'].sum()} control samples", file=sys.stderr)
