"""The conditions of this example: which atlas samples are compared, and the atlas's own score for them.

A condition gives every sample a `value` (NaN: not used): 0 / 1 for two classes, the temperature for temperature. The
within-study pairs are the neighbouring values of a study with at least two samples each; `unit` is the step the fold
changes are given per (1 class step; 10 C). `baseline` marks the samples a score should not vary among (the low
class; the 37 C references), and `atlas_score` is the atlas's score for the condition, made without the sample's
study: an axis of ../atlas_oxygen_axis or ../atlas_temperature_axis (ordinal score, out of fold by study), or the phase call (out of fold for the training
studies, `cv_predictions.tsv`; the bundle's prediction for TEST and projected studies)."""
from pathlib import Path

import numpy as np
import pandas as pd

MIN_SAMPLES = 2


def load_meta(data: Path, models: Path) -> pd.DataFrame:
    """The atlas samples' metadata (index GSM) with `split` (1 training pool, 3 TEST, 0 projected)."""
    m = pd.read_csv(data / "metadata_v2.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("GSM")
    p = pd.read_csv(models / "predictions.tsv", sep="\t", index_col=0)
    m = m[m.index.isin(p.index)].copy()
    m["split"] = p["split"].reindex(m.index)
    return m


def axis_score(axes: Path, name: str, index) -> pd.Series:
    path = axes / f"atlas_{name}_axis" / "atlas" / f"axis_{name}_scores.tsv"       # ``axes``: the folder of the examples
    if not path.exists():
        raise SystemExit(f"{path} not found: run ../atlas_{name}_axis/run.sh axes first (its axis is the atlas's score here)")
    s = pd.read_csv(path, sep="\t", index_col=0, keep_default_na=False)
    return pd.to_numeric(s["ordinal"], errors="coerce").reindex(index)


def temperature(m, models, axes):
    """Cultures at their temperature: untreated at 37 C (the baseline), grown at another temperature untreated, or
    shifted and adapted; no colonies or biofilms (the levels of ../atlas_temperature_axis/scripts/temperature_levels.py). Not GSE64021: its 48 C samples
    are cells resuspended in a minimal medium at 48 C, a shock without growth."""
    path = axes / "atlas_temperature_axis" / "atlas" / "axis_metadata_temperature.tsv"
    if not path.exists():
        raise SystemExit(f"{path} not found: run ../atlas_temperature_axis/run.sh axes first")
    level = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index("GSM")["temp_level"].reindex(m.index).fillna("")
    t = pd.to_numeric(m["growth_temperature"], errors="coerce")
    value = t.where((level != "") & (m["GSE"] != "GSE64021"))
    return {"title": "temperature", "low": "cooler", "high": "warmer", "value": value, "unit": 10.0, "unit_name": "10 C",
            "baseline": level == "t37", "kind": "levels", "reference": 37.0,
            "atlas_score": axis_score(axes, "temperature", m.index), "atlas_name": "atlas temperature axis",
            "specificity": ("phase call", "medium call")}


def phase(m, models, axes):
    """Mid exponential against stationary (not late stationary); untreated standard RNA-seq."""
    ok = (m["treated"] == "false") & (m["standard_rnaseq"] == "true")
    value = pd.Series(np.nan, index=m.index)
    value[ok & (m["growth_phase"] == "mid_exponential")] = 0.0
    value[ok & (m["growth_phase"] == "stationary")] = 1.0
    p = pd.read_csv(models / "predictions.tsv", sep="\t", index_col=0)["phase_logit"].reindex(m.index)
    cv = pd.read_csv(models / "cv_predictions.tsv", sep="\t", index_col=0)["phase_logit"].reindex(m.index)
    return {"title": "growth phase", "low": "mid exponential", "high": "stationary", "value": value, "unit": 1.0, "unit_name": "class",
            "baseline": value == 0, "kind": "classes",
            "atlas_score": cv.where(cv.notna(), p.where(m["split"] != 1)), "atlas_name": "atlas phase call",
            "specificity": ("medium call", "temperature axis")}


def oxygen(m, models, axes):
    """Aerobic against anaerobic or microaerobic; standard RNA-seq, untreated or an oxygen / medium shift."""
    ok = (m["standard_rnaseq"] == "true") & ((m["treated"] == "false") | (m["treatment"] == "medium_or_oxygen_shift"))
    value = pd.Series(np.nan, index=m.index)
    value[ok & (m["oxygen"] == "aerobic")] = 0.0
    value[ok & m["oxygen"].isin(["anaerobic_fermentation", "anaerobic_respiration", "microaerobic"])] = 1.0
    return {"title": "oxygen", "low": "aerobic", "high": "anaerobic or microaerobic", "value": value, "unit": 1.0, "unit_name": "class",
            "baseline": value == 0, "kind": "classes",
            "atlas_score": axis_score(axes, "oxygen", m.index), "atlas_name": "atlas oxygen axis",
            "specificity": ("phase call", "medium call")}


# Carbon source was tried as a fourth condition and taken out (user, 2026-12-13): it has to be restricted to exponential
# cultures in a defined minimal medium, so it is not tested over the variety of the atlas as the other three are
CONDITIONS = {"temperature": temperature, "phase": phase, "oxygen": oxygen}


def pairs_of(value: pd.Series, gse: pd.Series, n: int = MIN_SAMPLES) -> list:
    """The within-study pairs: for every study, its neighbouring values with at least ``n`` samples each.
    [{pair, gse, low, high (values), low_samples, high_samples}]"""
    out = []
    used = value.dropna()
    for g, v in used.groupby(gse.reindex(used.index)):
        counts = v.value_counts()
        levels = sorted(counts.index[counts >= n])
        for a, b in zip(levels[:-1], levels[1:]):
            name = g if len(levels) == 2 else f"{g}_{a:g}_{b:g}"
            out.append({"pair": name, "gse": g, "low": float(a), "high": float(b),
                        "low_samples": list(v.index[v == a]), "high_samples": list(v.index[v == b])})
    return out
