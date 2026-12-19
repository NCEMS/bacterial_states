"""The atlas metadata with the columns this example fits on:

  carbon_compound   the compound a record states as the carbon source (read from the text behind the `carbon_source`
                    label, scripts/carbon_common.py); '' for mixtures and where it is not read
  carbon_quality    poor | glucose | '': the cultures on acetate or pyruvate, which the axis is fitted on
                    (carbon_common.CORE_POOR) against the glucose cultures; every other source has no level

    python scripts/carbon_levels.py METADATA_TSV EVIDENCE_TSV OUT_TSV"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from carbon_common import CORE_POOR, compounds

if __name__ == "__main__":
    src, evidence, out = sys.argv[1:4]
    m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    ev = pd.read_csv(evidence, sep="\t", dtype=str, keep_default_na=False)
    m["carbon_compound"] = compounds(m.set_index("GSM"), ev).to_numpy()
    m["carbon_quality"] = ["glucose" if c == "glucose" else ("poor" if c in CORE_POOR else "") for c in m["carbon_compound"]]
    m.to_csv(out, sep="\t", index=False)
