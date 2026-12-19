"""metadata_temperature.tsv: the atlas metadata with a column `temp_level` for the temperature axis of this example.

The levels combine three columns, which `ecoli_atlas axes --where` cannot express: the 37 C level is the untreated
samples at 37 C, while most other temperatures are labelled as a treatment (a temperature shift).

  t37      untreated, 37 C
  t20_30   20 to 30 C: grown there, untreated, or a temperature shift with exposure `adapted` (more than 2 h, or grown
           there from inoculation). One cool level by temperature, however the culture came to it (user, 2026-12-13:
           a level of shifted cultures beside one of cultures grown at the same temperature is not a distinction to
           build the axis on)
  t15      a temperature shift to 15 C, exposure `adapted`
  t42      the same at 42 C
  t44      the same at 44 C or above

Standard RNA-seq only, and no colonies or biofilms at any level (`culture_mode` agar_surface or biofilm; user,
2026-12-13): most of the cool samples that are not liquid cultures are these, and an axis fitted with them follows
the growth state (r 0.38 with the phase call among the 37 C samples). Not GSE64021, whose 48 C samples are cells resuspended in a minimal medium at 48 C: a shock
without growth, though its last time point is labelled `adapted`. Other samples (brief shifts, other treatments, no temperature stated) have
an empty cell: `axes` scores them without fitting on them.

    python scripts/temperature_levels.py METADATA_TSV OUT_TSV"""
import sys

import pandas as pd


def temperature_levels(m: pd.DataFrame) -> pd.Series:
    """The level of every row of the metadata ('' for none)"""
    t = pd.to_numeric(m["growth_temperature"], errors="coerce")
    std = (m["standard_rnaseq"] == "true") & ~m["culture_mode"].isin(["agar_surface", "biofilm"])
    untreated = m["treated"] == "false"
    adapted = (m["stress_family"] == "temperature") & (m["exposure"] == "adapted")
    level = pd.Series("", index=m.index)
    level[std & untreated & (t == 37)] = "t37"
    level[std & (untreated | adapted) & t.between(20, 30)] = "t20_30"
    level[std & adapted & (t == 15)] = "t15"
    level[std & adapted & (t == 42)] = "t42"
    level[std & adapted & (t >= 44)] = "t44"
    level[m["GSE"] == "GSE64021"] = level[m["GSE"] == "GSE64021"].where(lambda x: x == "t37", "")
    return level


if __name__ == "__main__":
    src, out = sys.argv[1:3]
    m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    m["temp_level"] = temperature_levels(m)
    m.to_csv(out, sep="\t", index=False)
    print(m.loc[m["temp_level"] != "", "temp_level"].value_counts().to_string(), file=sys.stderr)
