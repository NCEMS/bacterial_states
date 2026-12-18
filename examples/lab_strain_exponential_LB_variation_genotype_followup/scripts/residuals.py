"""atlas/genotype_tables/residuals.tsv: each sample's residual from the line through the study means of every regulon against the
ribosomal proteins (one line for all studies, as in fig_batch_tracking). The studies of common.EXCLUDE_STUDIES and the
samples left out of the analysis (`excluded` in sample_states.tsv, e.g. mixed libraries) are left out of the line but
get residuals.
    python scripts/residuals.py"""
import numpy as np, pandas as pd
from common import SAMPLES, RESULTS, SETS, EXCLUDE_STUDIES, STATES


def left_out_samples():
    """samples with an `excluded` reason in sample_states.tsv"""
    if not STATES.exists():
        return set()
    t = pd.read_csv(STATES, sep="\t", keep_default_na=False)
    return set(t.gsm[t.excluded != ""])


def study_means(s, left_out=()):
    s = s[~s.gse.isin(EXCLUDE_STUDIES) & ~s.gsm.isin(set(left_out))]
    return s.groupby(["strain", "gse"])[["ribosome"] + SETS].mean()


def residuals(s, left_out=()):
    t = study_means(s, left_out)
    out = s[["gsm", "gse", "strain", "strain_name", "ribosome"]].copy()
    for k in SETS:
        b, a = np.polyfit(t["ribosome"], t[k], 1)
        out[f"res_{k}"] = s[k] - (a + b * s["ribosome"])
        out[k] = s[k]
    return out


def trend(set_name):
    """slope, intercept of the line of `residuals` for one set"""
    t = study_means(pd.read_csv(SAMPLES, sep="\t"), left_out_samples())
    return np.polyfit(t["ribosome"], t[set_name], 1)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(SAMPLES, sep="\t")
    residuals(s, left_out_samples()).to_csv(RESULTS / "residuals.tsv", sep="\t", index=False, float_format="%.3f")
    print(f"residuals.tsv: {len(s)} samples")


if __name__ == "__main__":
    main()
