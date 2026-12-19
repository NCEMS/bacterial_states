"""`ecoli_atlas responses`: the genes' change in expression within studies, and modules scored with their direction."""
import json

import numpy as np
import pandas as pd
import pytest

from ecoli_atlas.cli import main
from ecoli_atlas.modules import score_signed_modules, signed_membership
from ecoli_atlas.responses import response_table, unit_responses, with_attribution


def test_response_table_ranges_and_single_study_share():
    rng = np.random.default_rng(0)
    F = rng.normal(0, 0.05, (6, 4))
    F[:, 0] += 2.0                      # every study: up
    F[:, 1] -= 1.0                      # every study: down
    F[2, 2] = 5.0                       # one study alone
    t = response_table(F, [f"S{i}" for i in range(6)], list("abcd"), n_boot=300).set_index("feature")
    assert t.loc["a", "rank"] == 1 and t.loc["a", "direction"] == "up" and t.loc["b", "direction"] == "down"
    assert t.loc["a", "response_lo"] > 1.8 and t.loc["a", "response_hi"] < 2.2 and t.loc["a", "boot_same_sign"] == 1
    assert t.loc["b", "response_hi"] < 0 and t.loc["a", "studies_same_sign"] == 6 and t.loc["a", "n_studies"] == 6
    # the row that one study carries: its range holds 0 (the study is absent from a third of the draws) and its share says so
    assert t.loc["c", "top_study"] == "S2" and t.loc["c", "top_study_share"] > 0.9 and t.loc["c", "response_lo"] <= 0.05
    assert t.loc["a", "response_S0"] == pytest.approx(F[0, 0]) and (t["response_lo"] <= t["response_hi"]).all()
    # units: the mean of the members
    Fu, info = unit_responses(F, np.array([0, 0, 2, 3]), list("abcd"), ["thrA", "thrB", "", "dps"])
    assert Fu.shape == (6, 3) and Fu[:, 0] == pytest.approx((F[:, 0] + F[:, 1]) / 2)
    assert info["unit"].tolist() == ["thrAB", "c", "dps"] and info["n_genes"].tolist() == [2, 1, 1]
    drv = pd.DataFrame({"feature": list("abc"), "attribution": [0.2, -0.1, 0.0], "joint_lo": [0.1, -0.2, -0.1], "joint_hi": [0.3, 0.0, 0.1]})
    both = with_attribution(t.reset_index(), drv, "feature").set_index("feature")
    assert both.loc["a", "reading"] == "towards" and both.loc["b", "reading"] == "against" and both.loc["d", "reading"] == ""
    assert both.loc["a", "attribution_lo"] == 0.1


def test_signed_modules_respect_the_direction_of_their_members():
    sym = [f"g{i}" for i in range(60)]
    table = pd.DataFrame({"term": ["regulondb:R+", "regulondb:R-", "imodulon:I", "kegg:K", "regulondb:Small+"],
                          "namespace": ["regulondb_tf_regulon_activated", "regulondb_tf_regulon_repressed", "imodulon_x", "kegg_pathway",
                                        "regulondb_tf_regulon_activated"],
                          "name": ["R (activated)", "R (repressed)", "I", "K", "Small (activated)"],
                          "genes": ["g0,g1,g2,g9", "g3,g4,g5,g9", "g10,g11,g12,g13", "g20,g21,g22,g23", "g30"],
                          "genes_negative": ["", "", "g12,g13", "", ""]})
    kept, S = signed_membership(table, sym, [""] * 60)
    k = kept.set_index("term")
    assert list(k.index) == ["regulondb:R", "imodulon:I", "kegg:K"]              # one set per regulator; the one-gene set is too small
    assert k.loc["regulondb:R", "n_plus"] == 3 and k.loc["regulondb:R", "n_minus"] == 3      # g9, in both directions, is in neither
    assert S[:6, 0].tolist() == [1, 1, 1, -1, -1, -1] and S[9, 0] == 0
    assert S[10:14, 1].tolist() == [1, 1, -1, -1] and S[20:24, 2].tolist() == [1, 1, 1, 1]
    assert signed_membership(table.drop(columns="genes_negative"), sym, [""] * 60)[1][10:14, 1].tolist() == [1, 1, 1, 1]
    # with gene weights an iModulon's members count by their weight over the mean absolute weight, signed by the weight
    wt = table.assign(gene_weights=["", "", "0.6,0.2,-0.1,-0.1", "", ""])
    kw, Sw = signed_membership(wt, sym, [""] * 60)
    assert Sw[10:14, 1].tolist() == pytest.approx([2.4, 0.8, -0.4, -0.4]) and kw.set_index("term").loc["imodulon:I", "weighted"]
    assert not kw.set_index("term").loc["kegg:K", "weighted"] and Sw[20:24, 2].tolist() == [1, 1, 1, 1]
    assert signed_membership(wt, sym, [""] * 60, weighted=False)[1][10:14, 1].tolist() == [1, 1, -1, -1]
    # activated targets up and repressed targets down: the regulator is more active, though the plain mean change is 0
    rng = np.random.default_rng(1)
    F = rng.normal(0, 0.05, (5, 60))
    F[:, :3] += 1.0
    F[:, 3:6] -= 1.0
    F[:, 10:12] -= 0.8                                                           # the iModulon the other way round
    F[:, 12:14] += 0.8
    res = score_signed_modules(F, np.arange(60), kept, S, sym, n_null=400, n_boot=200, study_names=list("ABCDE")).set_index("term")
    r = res.loc["regulondb:R"]
    assert r["response"] == pytest.approx(1.0, abs=0.1) and r["response_plus"] > 0.8 and r["response_minus"] < -0.8
    assert r["z"] > 4 and r["z_lo"] > 0 and r["boot_same_sign"] == 1 and r["frac_consistent"] == 1 and r["fdr"] < 0.05
    assert res.loc["imodulon:I", "response"] == pytest.approx(-0.8, abs=0.1) and res.loc["imodulon:I", "z_hi"] < 0
    assert abs(res.loc["kegg:K", "z"]) < 3 and np.isnan(res.loc["kegg:K", "response_minus"])
    assert "[-]" in r["lead_genes"] and 0.15 < r["top_study_share"] < 0.3 and r["top_study"] in list("ABCDE")


def test_responses_command(trained, train_args, atlas_files, tmp_path):
    feat = pd.read_csv(atlas_files["features"], sep="\t", keep_default_na=False)
    sym = feat.loc[feat["Type"] == "CDS", "Symbol"].tolist()
    pd.DataFrame({"term": ["t:a+", "t:other"], "namespace": ["test_set", "test_set"], "name": ["a", "other genes"],
                  "genes": [",".join(sym[:10]), ",".join(sym[20:40])]}).to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    drv, out = tmp_path / "drivers", tmp_path / "responses"
    base = [*train_args, "--models", str(trained), "--formats", "png"]
    assert main(["drivers", *base, "--out", str(drv), "--device", "cpu", "--within-study", "--modules", str(tmp_path / "m.tsv"),
                 "--module-null", "200", "--joint-boot", "50", "--study-boot", "20"]) == 0
    assert main(["responses", *base, "--out", str(out), "--drivers", str(drv), "--modules", str(tmp_path / "m.tsv"),
                 "--module-null", "200", "--boot", "100"]) == 0
    genes = pd.read_csv(out / "responses_phase_genes.tsv", sep="\t")
    units = pd.read_csv(out / "responses_phase_units.tsv", sep="\t")
    assert (genes["response_lo"] <= genes["response_hi"]).all() and genes["rank"].tolist() == list(range(1, len(genes) + 1))
    assert {"attribution", "reading", "top_study_share"} <= set(genes.columns) and set(genes["reading"]) <= {"towards", "against", ""}
    assert len(units) <= len(genes) and {"unit", "genes", "attribution"} <= set(units.columns)
    # the responses are the fold changes of the within-study drivers
    d = pd.read_csv(drv / "drivers_within_study_phase_genes.tsv", sep="\t").set_index("feature")["log2fc"]
    assert genes.set_index("feature")["response"].to_numpy() == pytest.approx(d.reindex(genes["feature"]).to_numpy(), abs=2e-4)
    mods = pd.read_csv(out / "responses_phase_modules.tsv", sep="\t")
    assert {"z", "z_lo", "z_hi", "z_net", "n_plus", "n_minus"} <= set(mods.columns) and len(mods) == 2
    for name in ("responses_phase_genes", "responses_phase_units", "responses_phase_vs_drivers_units",
                 "responses_phase_vs_drivers_modules", "responses_phase_modules_test"):
        assert (out / f"{name}.png").stat().st_size > 3000
    summary = json.loads((out / "responses_phase_summary.json").read_text())
    assert summary["high"] == "stationary" and len(summary["studies"]) >= 2 and "responding_genes_by_reading" in summary
    # one folder for several commands: the drivers' tables under their prefix, the responses under theirs
    from ecoli_atlas.outputs import prefixed_name
    shared = tmp_path / "atlas"
    shared.mkdir()
    for f in drv.iterdir():
        f.rename(shared / prefixed_name("drivers_within_study_", f.name))
    assert main(["responses", *base, "--out", str(shared), "--prefix", "responses_", "--drivers", str(shared),
                 "--drivers-prefix", "drivers_within_study_", "--boot", "50"]) == 0
    again = pd.read_csv(shared / "responses_phase_genes.tsv", sep="\t")
    assert again["attribution"].to_numpy() == pytest.approx(genes["attribution"].to_numpy(), nan_ok=True)
    assert (shared / "responses_phase_units.tsv").exists() and (shared / "responses_phase_vs_drivers_units.png").exists()
    assert all(p.name.startswith(("responses_", "drivers_within_study_")) for p in shared.iterdir())
