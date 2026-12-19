"""Curated gene modules: the module table built from the downloaded sources, and `drivers --modules`."""
import json

import numpy as np
import pandas as pd
import pytest

from ecoli_atlas.cli import main
from ecoli_atlas.modules import build_module_table, membership, read_module_table, score_modules, write_module_table


def _sources(d):
    p = d / "precise1k"
    p.mkdir(parents=True)
    pd.DataFrame({"regulator": ["ArcA", "ArcA", "ArcA", "ArcA", "RpoS", "RpoS"], "gene_name": ["cyoA", "sdhC", "hyaA", "thrC", "osmY", "dps"],
                  "gene_id": ["b0432", "b0721", "b0972", "b0004", "b4376", "b0812"], "effect": ["-", "-", "+", "?", "+", "+"],
                  "evidence": [1, 1, 0, 1, 1, 1],
                  "source": ["RegulonDB_TF"] * 4 + ["RegulonDB_sigma"] * 2}).to_csv(p / "TRN.csv", index=False)
    pd.DataFrame({"Fur-1": [3.0, -0.1, 2.5, 0.05], "Neg": [0.1, 2.0, 0.0, -3.0], "Empty": [0.1, 0.2, 0.3, 0.4]}, index=["b0001", "b0002", "b0003", "b0004"]).to_csv(p / "M.csv")
    pd.DataFrame({"imodulon_size": [2, 2, 0], "system_category": ["Metabolism", "Metabolism", "Unknown"]}, index=["Fur-1", "Neg", "Empty"]).to_csv(p / "imodulon_table.csv")
    k = d / "kegg"
    k.mkdir()
    (k / "list_pathway_eco.txt").write_text("eco00010\tGlycolysis - Escherichia coli K-12 MG1655\neco01100\tMetabolic pathways - Escherichia coli K-12 MG1655\n")
    (k / "link_pathway_eco.txt").write_text("eco:b0001\tpath:eco00010\neco:b0002\tpath:eco00010\neco:b0001\tpath:eco01100\n")
    (k / "list_module.txt").write_text("M00001\tGlycolysis core\n")
    (k / "link_module_eco.txt").write_text("eco:b0003\tmd:eco_M00001\neco:b9999\tmd:eco_M00001\n")
    (k / "brite_pathways.keg").write_text("+C\tMap number\n!\nAMetabolism\nB  Carbohydrate metabolism\nC    00010  Glycolysis\n")
    (k / "brite_modules.keg").write_text("+D\tModule\n!\nAPathway modules\nB  Carbohydrate metabolism\nC    Central\n"
                                         "D      M00001  Glycolysis core [PATH:map00010]\n")


def test_build_module_table_from_the_sources(tmp_path):
    _sources(tmp_path / "src")
    feat = pd.DataFrame({"Symbol": ["thrL", "thrA", "thrB", "thrC", "cyoA", "sdhC", "hyaA", "osmY", "dps"],
                         "Locus_Tag": ["b0001", "b0002", "b0003", "b0004", "b0432", "b0721", "b0972", "b4376", "b0812"]})
    t, stats = build_module_table(tmp_path / "src", feat)
    rows = t.set_index("term")
    # regulons only by direction: no whole-regulon set, the unknown-effect link (thrC) in none
    assert "regulondb:ArcA" not in rows.index and "regulondb:RpoS" not in rows.index
    assert rows.loc["regulondb:ArcA-", "genes"] == "cyoA,sdhC" and rows.loc["regulondb:ArcA+", "genes"] == "hyaA"
    assert rows.loc["regulondb:ArcA+", "name"] == "ArcA (activated)" and rows.loc["regulondb:ArcA-", "name"] == "ArcA (repressed)"
    assert rows.loc["regulondb:RpoS+", "genes"] == "osmY,dps" and rows.loc["regulondb:RpoS+", "namespace"] == "regulondb_sigma_regulon_activated"
    assert not t.loc[t["term"].str.startswith("regulondb"), "genes"].str.contains("thrC").any()
    assert rows.loc["regulondb:ArcA+", "category"] == "" == rows.loc["regulondb:ArcA-", "category"]     # both directions
    assert rows.loc["regulondb:RpoS+", "category"] == "sigma factor"
    assert rows.loc["kegg:eco00010", "category"] == "Carbohydrate metabolism" == rows.loc["kegg:eco_M00001", "category"]
    assert rows.loc["imodulon:Fur-1", "genes"] == "thrL,thrB" and "imodulon:Empty" not in rows.index
    assert rows.loc["imodulon:Fur-1", "genes_negative"] == "" and rows.loc["regulondb:ArcA+", "genes_negative"] == ""
    # the members of an iModulon with a negative gene weight are marked: they go down when its activity goes up
    assert rows.loc["imodulon:Neg", "genes"] == "thrC,thrA" and rows.loc["imodulon:Neg", "genes_negative"] == "thrC"
    assert rows.loc["kegg:eco00010", "name"] == "Glycolysis" and "kegg:eco01100" not in rows.index      # overview map dropped
    assert rows.loc["kegg:eco_M00001", "genes"] == "thrB" and stats["kegg"]["members_matched"] < stats["kegg"]["members_listed"]
    write_module_table(t, tmp_path / "m.tsv", ["test header"])
    back = read_module_table(tmp_path / "m.tsv")
    assert len(back) == len(t) and (tmp_path / "m.tsv").read_text().startswith("# test header")
    kept, G = membership(back, feat["Symbol"], feat["Locus_Tag"], min_size=2, max_size=3)
    assert set(kept["term"]) == {"regulondb:ArcA-", "regulondb:RpoS+", "imodulon:Fur-1", "imodulon:Neg", "kegg:eco00010"}
    assert G.shape == (len(feat), len(kept)) and G.sum() == pytest.approx(sum(kept["genes"].str.count(",") + 1))
    # the iModulons carry their gene weights (signed, in the order of `genes`); the other sources none
    w = [float(x) for x in rows.loc["imodulon:Neg", "gene_weights"].split(",")]
    assert len(w) == 2 and w[0] < 0 < w[1] and rows.loc["kegg:eco00010", "gene_weights"] == "" == rows.loc["regulondb:ArcA+", "gene_weights"]
    k = kept.set_index("term")
    assert k.loc["imodulon:Neg", "weighted"] and not k.loc["kegg:eco00010", "weighted"]
    j = list(kept["term"]).index("imodulon:Neg")                                   # absolute weights over their mean: they average 1
    col = G[:, j][G[:, j] > 0]
    assert col.mean() == pytest.approx(1.0) and sorted(col / col.sum()) == pytest.approx(sorted(abs(x) / sum(map(abs, w)) for x in w), rel=1e-3)
    plain = membership(back, feat["Symbol"], feat["Locus_Tag"], min_size=2, max_size=3, weighted=False)
    assert set(np.unique(plain[1])) == {0.0, 1.0} and not plain[0]["weighted"].any()


def test_kinds_of_sets_are_ranked_apart_and_go_terms_are_modules():
    from ecoli_atlas.modules import go_module_table, read_module_tables, source_of
    assert [source_of(n) for n in ("regulondb_tf_regulon", "imodulon_metabolism", "kegg_pathway", "kegg_module", "biological_process", "test_a")] == [
        "regulondb", "imodulon", "kegg_pathway", "kegg_module", "go_biological_process", "test"]
    go = go_module_table()
    assert {"term", "namespace", "name", "genes"} <= set(go.columns) and set(go["namespace"].map(source_of)) == {
        "go_biological_process", "go_molecular_function", "go_cellular_component"}
    assert read_module_tables(None, go=True).equals(go)
    with pytest.raises(ValueError):
        read_module_tables(None, go=False)
    # two kinds of one database: each its own source, tested within itself
    rng = np.random.default_rng(3)
    F = 40
    attr = rng.normal(0, 0.01, (2, 4, F))
    attr[:, :, :4] += 0.3
    mods = pd.DataFrame({"term": ["p", "m", "g"], "namespace": ["kegg_pathway", "kegg_module", "biological_process"], "name": ["p", "m", "g"], "genes": [""] * 3})
    G = np.zeros((F, 3))
    G[:4, 0] = G[:4, 1] = G[10:14, 2] = 1
    res = score_modules(attr, np.arange(F), mods, G, [f"g{i}" for i in range(F)], n_null=200, n_joint=0).set_index("term")
    assert res["source"].to_dict() == {"p": "kegg_pathway", "m": "kegg_module", "g": "go_biological_process"}


def test_weights_count_the_members_of_a_module_differently():
    """A module whose attribution sits on its heavy members scores higher with the gene weights than without, and one
    whose attribution sits on its light members lower; the random sets carry the same weights, so equal weights change nothing."""
    rng = np.random.default_rng(2)
    F = 80
    attr = rng.normal(0, 0.01, (2, 5, F))
    attr[:, :, 0:2] += 0.3                                         # the heavy members of `core`
    attr[:, :, 14:16] += 0.3                                       # the light members of `edge`
    mods = pd.DataFrame({"term": ["core", "edge"], "namespace": ["imodulon_x"] * 2, "name": ["core", "edge"], "genes": ["", ""], "weighted": [True, True]})
    G1 = np.zeros((F, 2))
    G1[0:6, 0] = G1[10:16, 1] = 1
    Gw = np.zeros((F, 2))
    Gw[0:6, 0] = Gw[10:16, 1] = np.array([2.5, 2.5, 0.25, 0.25, 0.25, 0.25])
    sym = [f"g{i}" for i in range(F)]
    plain = score_modules(attr, np.arange(F), mods, G1, sym, n_null=400, n_joint=0).set_index("term")
    weighted = score_modules(attr, np.arange(F), mods, Gw, sym, n_null=400, n_joint=0).set_index("term")
    assert weighted.loc["core", "net"] > 2 * plain.loc["core", "net"] and weighted.loc["edge", "net"] < 0.5 * plain.loc["edge", "net"]
    assert weighted.loc["core", "z_net"] > weighted.loc["edge", "z_net"] and weighted.loc["core", "size"] == 6 and weighted.loc["core", "weighted"]
    again = score_modules(attr, np.arange(F), mods, 1.0 * G1, sym, n_null=400, n_joint=0).set_index("term")
    assert again["z_net"].to_numpy() == pytest.approx(plain["z_net"].to_numpy())


def test_score_modules_finds_the_module_that_carries_the_score():
    rng = np.random.default_rng(0)
    F, J = 60, 6
    attr = rng.normal(0, 0.01, (2, J, F))
    attr[:, :, :5] += 0.2                                          # genes 0-4 carry the score
    unit = np.arange(F)
    mods = pd.DataFrame({"term": ["hit", "noise"], "namespace": ["test_a", "test_a"], "name": ["hit", "noise"], "genes": ["", ""]})
    G = np.zeros((F, 2), np.float32)
    G[:5, 0] = 1
    G[20:25, 1] = 1
    res = score_modules(attr, unit, mods, G, [f"g{i}" for i in range(F)], log2fc=np.ones(F), n_null=500).set_index("term")
    assert res.loc["hit", "z_net"] > 5 and abs(res.loc["noise", "z_net"]) < 3 and res.loc["hit", "boot_in_top"] == 1
    assert res.loc["hit", "seeds_same_sign"] == 2 and res.loc["hit", "source"] == "test" and res.loc["hit", "p_net"] <= 2 / 501
    # the seeds and the studies drawn together; the largest study's part is recorded
    assert res.loc["hit", "joint_same_sign"] == 1 and res.loc["hit", "joint_in_top"] == 1
    assert res.loc["hit", "joint_lo"] <= res.loc["hit", "net"] <= res.loc["hit", "joint_hi"] and res.loc["hit", "joint_lo"] > 0
    assert 1 / J <= res.loc["hit", "top_study_share"] < 0.3 and res.loc["hit", "top_study"] == ""
    attr[:, 2, 20:25] += 1.0                                       # one study alone carries the second module
    named = score_modules(attr, unit, mods, G, [f"g{i}" for i in range(F)], n_null=200, n_joint=100,
                          study_names=[f"S{j}" for j in range(J)]).set_index("term")
    assert named.loc["noise", "top_study"] == "S2" and named.loc["noise", "top_study_share"] > 0.8
    assert named.loc["noise", "joint_same_sign"] < 1 or named.loc["noise", "joint_lo"] < named.loc["noise", "net"]


def test_drivers_with_modules(trained, train_args, atlas_files, tmp_path):
    feat = pd.read_csv(atlas_files["features"], sep="\t", keep_default_na=False)
    sym = feat.loc[feat["Type"] == "CDS", "Symbol"].tolist()
    pd.DataFrame({"term": ["t:phase", "t:other"], "namespace": ["test_set", "test_set"], "name": ["phase genes", "other genes"],
                  "genes": [",".join(sym[:10]), ",".join(sym[20:40])]}).to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    out = tmp_path / "drivers"
    args = ["drivers", *train_args, "--models", str(trained), "--out", str(out), "--device", "cpu", "--formats", "png",
            "--modules", str(tmp_path / "m.tsv"), "--module-null", "300", "--study-boot", "20"]
    assert main(args) == 0
    res = pd.read_csv(out / "drivers_across_atlas_phase_modules.tsv", sep="\t").set_index("term")
    assert res.loc["t:phase", "z_net"] > 3 and abs(res.loc["t:phase", "z_net"]) > abs(res.loc["t:other", "z_net"])
    assert (out / "drivers_across_atlas_phase_modules_test.png").stat().st_size > 3000
    summary = json.loads((out / "drivers_across_atlas_phase_summary.json").read_text())["contrasts"][0]["modules"]
    assert summary["namespaces"]["test"]["modules"] == 2
    assert main(args[:-6] + ["--modules", str(tmp_path / "m.tsv"), "--module-min", "50"]) == 2      # no module that large


def test_download_modules_dry_run(tmp_path):
    assert main(["download", "modules", "--dest", str(tmp_path / "mods"), "--dry-run"]) == 0
    assert not (tmp_path / "mods").exists()


def test_whole_regulons():
    """RegulonDB sets by direction merge into one set per regulator (genes once, no category); others unchanged."""
    from ecoli_atlas.modules import whole_regulons
    t = pd.DataFrame({"term": ["regulondb:Crp+", "regulondb:Crp-", "regulondb:RpoS+", "kegg:eco00010"],
                      "namespace": ["regulondb_tf_regulon_activated", "regulondb_tf_regulon_repressed",
                                    "regulondb_sigma_regulon_activated", "kegg_pathway"],
                      "name": ["Crp (activated)", "Crp (repressed)", "RpoS (activated)", "Glycolysis"],
                      "category": ["", "", "sigma factor", "Carbohydrate metabolism"], "size": ["2", "2", "1", "2"],
                      "genes": ["a,b", "b,c", "d", "e,f"]})
    w = whole_regulons(t).set_index("term")
    assert list(w.index) == ["regulondb:Crp", "regulondb:RpoS", "kegg:eco00010"]
    assert w.loc["regulondb:Crp", "genes"] == "a,b,c" and w.loc["regulondb:Crp", "name"] == "Crp"
    assert w.loc["regulondb:Crp", "namespace"] == "regulondb_tf_regulon" and w.loc["regulondb:RpoS", "category"] == ""
    assert w.loc["kegg:eco00010", "category"] == "Carbohydrate metabolism"
