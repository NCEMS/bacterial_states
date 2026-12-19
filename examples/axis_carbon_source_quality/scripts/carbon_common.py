"""What the scripts of this example share: the compound a record states, and the grouping of the compounds."""
import pandas as pd

# keyword (lower case) -> compound, first match wins; the class is the atlas label of the sample
COMPOUNDS = [("tartrate", "tartrate"), ("gluconate", "gluconate"), ("glucarate", "glucarate"), ("pyruvate", "pyruvate"),
             ("fumarate", "fumarate"), ("suc_", "succinate"), ("smos", "succinate"), ("succinate", "succinate"),
             ("acetate", "acetate"), (" ace ", "acetate"), ("2-deoxyribose", "2-deoxyribose"), ("5dr", "5-deoxyribose"),
             ("lyxose", "lyxose"), ("arabinose", "arabinose"), ("ribose", "ribose"), ("sorbitol", "sorbitol"), (" sor ", "sorbitol"),
             ("acetylglucosamine", "N-acetylglucosamine"), ("galactose", "galactose"), ("g6p", "glucose 6-phosphate"),
             ("fructose", "fructose"), ("xylose", "xylose")]
CLASS_NAME = {"glycerol": "glycerol", "organic_acid": "organic acid", "other_sugar": "other sugar"}


def compound_of(label: str, quote: str) -> str:
    if label == "glycerol":
        return "glycerol"
    q = f" {quote.lower()} "
    return next((name for key, name in COMPOUNDS if key in q), "")



# The low-quality end the axis is fitted on (user decision 2026-12-17): acetate and pyruvate, the two gluconeogenic
# carbon sources that several studies grew beside glucose and whose differences from glucose agree (`run.sh colinearity`:
# embedding cosine 0.73, expression 0.55 between the two; 0.75 / 0.73 among the acetate studies). Every other carbon
# source is only scored on the axis, so that where fumarate, succinate and the sugars lie is a result, not an input.
# With fumarate and succinate fitted as well the axis is the same (cosine of the directions 0.99, scores r 0.99 over the
# atlas), and scored without being fitted the two lie at 0.28 and 0.21 (fitted: 0.20, 0.17).
CORE_POOR = ("acetate", "pyruvate")


def compounds(meta: pd.DataFrame, evidence: pd.DataFrame) -> pd.Series:
    """The compound of every sample with the label glucose, glycerol, other_sugar or organic_acid ('' where the record
    is not read): ``meta`` indexed by GSM, ``evidence`` the table metadata_v2_evidence.tsv."""
    quote = evidence[evidence["label"] == "carbon_source"].drop_duplicates("GSM").set_index("GSM")["quote"]
    out = []
    for g, c in zip(meta.index, meta["carbon_source"]):
        out.append("glucose" if c == "glucose" else (compound_of(c, quote.get(g, "")) if c in CLASS_NAME else ""))
    return pd.Series(out, index=meta.index)
