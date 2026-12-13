import json

import numpy as np
import pandas as pd
import pytest

from ecoli_atlas.cli import main


def test_split_only_then_figures(train_args, atlas_files, tmp_path):
    out = tmp_path / "split"
    assert main(["train", *train_args, "--out", str(out), "--split-only", "--test-frac", "0.2"]) == 0
    assert sorted(p.name for p in out.iterdir()) == ["splits.csv"]
    figs = tmp_path / "figs"
    assert main(["figures", "--metadata", str(atlas_files["metadata"]), "--splits", str(out), "--out", str(figs), "--formats", "png"]) == 0
    assert (figs / "fig_split_balance.png").stat().st_size > 10000 and (figs / "fig_corpus_composition.png").stat().st_size > 10000
    table = pd.read_csv(figs / "split_balance.tsv", sep="\t")
    samples = table[(table["unit"] == "samples") & (table["label"] == "phase")]
    splits = pd.read_csv(out / "splits.csv", index_col=0)
    in_split = splits["reference"] & splits["split"].isin([1, 3])            # only reference samples are in a fold or TEST
    assert 0 < in_split.sum() < 119 and samples["n"].sum() == in_split.sum()
    assert set(samples["bucket"]) == {"fold1", "fold2", "fold3", "test"}
    assert (samples.groupby("bucket")["proportion"].sum().round(3) == 1.0).all()
    assert set(table["class"]) == {"exponential", "stationary", "rich", "minimal", "non_lab", "lab", "Unlabeled"}
    studies = table[(table["unit"] == "studies") & (table["label"] == "medium")].drop_duplicates("bucket")
    assert studies["total"].sum() == splits.loc[in_split, "gse"].nunique()
    comp = json.loads((figs / "corpus_composition.json").read_text())
    assert comp["n_samples"] == 119 and set(comp["composition"]["phase"]["wedges"]) == {"exponential", "stationary"}
    assert "none" not in comp["composition"]["stress_family"]["wedges"]
    assert main(["figures", "--metadata", str(atlas_files["metadata"]), "--splits", str(out), "--out", str(figs), "--only", "nope"]) == 2


def test_model_figures(trained, train_args, tmp_path):
    figs = tmp_path / "figs"
    args = ["figures", *train_args, "--models", str(trained), "--out", str(figs), "--formats", "png", "--device", "cpu", "--strict"]
    assert main(args) == 0
    for name in ("split_balance", "corpus_composition", "pca_mg1655_batch", "pca_bw_batch", "pca_strain_all_complex", "batch_genes",
                 "head_test_eval", "head_scores", "head_gene_correlates", "study_leakage", "threshold_curves", "atlas_umap", "atlas_umap3d"):
        assert (figs / f"fig_{name}.png").stat().st_size > 3000, name
    coords = pd.read_csv(figs / "atlas_map.tsv", sep="\t", index_col=0)
    assert {"umap1", "umap2", "umap3d_1", "umap3d_2", "umap3d_3", "gse", "split", "phase_score"} <= set(coords.columns)
    assert coords[["umap1", "umap3d_3"]].notna().all().all()
    m = json.loads((figs / "figure_metrics.json").read_text())
    assert m["embedding_check"]["max_abs_diff"] < 1e-4                      # the bundle's embedding.tsv is made again
    assert m["test_metrics_vs_manifest"] and all(v["agree"] for v in m["test_metrics_vs_manifest"].values())
    assert {"input", "blocks", "embedding"} <= set(m["study_leakage"]["rates"]) <= {"input", "blocks", "embedding", "corrected", "decoded"}
    assert m["head_scores"]["phase"]["auroc"]["train"] > 0.8 and (figs / "head_scores.tsv").exists()
    # phase raises the first ten genes of the synthetic atlas: they lead the correlates of the phase call
    corr = pd.read_csv(figs / "head_gene_correlations.tsv", sep="\t")
    top = corr[corr["head"] == "phase"].sort_values("spearman_rho", ascending=False).head(10)
    assert set(top["gene"]) <= {f"g{i:03d}" for i in range(10)} and "Top 50 Positive" in (figs / "head_gene_correlations.txt").read_text()
    # the bundle has no cv_predictions.tsv: the folds were fitted once and kept beside the figures
    cv = pd.read_csv(figs / "cv_predictions.tsv", sep="\t", index_col=0)
    assert m["cv_predictions"] == str(figs / "cv_predictions.tsv") and set(cv["cv_fold"]) == {1, 2, 3}
    assert 0.02 <= m["threshold_curves"]["medium"]["best_threshold"] <= 0.98
    stamp = (figs / "cv_predictions.tsv").stat().st_mtime_ns
    assert main(args + ["--only", "threshold_curves"]) == 0 and (figs / "cv_predictions.tsv").stat().st_mtime_ns == stamp
    assert main(["figures", "--metadata", train_args[3], "--out", str(figs), "--only", "study_leakage"]) == 2      # no bundle given


def test_case_studies(trained, train_args, atlas_files, tmp_path):
    import argparse

    import numpy as np

    from ecoli_atlas.casestudy.glu_cas import run_glu_cas
    from ecoli_atlas.casestudy.oxygen import run_oxygen
    from ecoli_atlas.casestudy.uti import run_uti
    from ecoli_atlas.cli import _figure_context
    from ecoli_atlas.figures.plotting import apply_style
    out = tmp_path / "case"
    # the synthetic atlas has none of the studies of the case studies
    assert main(["casestudy", "uti", *train_args, "--models", str(trained), "--out", str(out), "--device", "cpu"]) == 1
    assert "error" in json.loads((out / "casestudy_metrics.json").read_text())["uti"]
    ctx, _, _ = _figure_context(argparse.Namespace(models=str(trained), device="cpu", counts=str(atlas_files["counts"]),
                                                   metadata=str(atlas_files["metadata"]), qc=str(atlas_files["qc"]),
                                                   features=str(atlas_files["features"])))
    apply_style()
    test_studies = sorted(set(ctx.gse[ctx.split == 3]) - {"GSE07"})          # GSE07 has treated samples
    train_study = ctx.gse[ctx.split == 1][0]
    meta = ctx.data.meta
    rows = np.where(ctx.gse == test_studies[0])[0]
    # oxygen: half of a TEST study made anaerobic
    meta.loc[meta.index[rows[::2]], "oxygen"] = "anaerobic"
    res = run_oxygen(ctx, out, ("png",), studies=[test_studies[0]])
    assert res["n_samples"] == len(rows) and res["per_study"][test_studies[0]]["n_low"] == len(rows[::2])
    assert 0 <= res["auroc_leave_one_out"] <= 1 and (out / "fig_oxygen_lda_projection.png").exists()
    try:
        run_oxygen(ctx, out, ("png",), studies=[train_study])
        raise AssertionError("a training study must be refused")
    except ValueError:
        pass
    # uti: five isolates with one sample in the host and one in urine each
    meta["strain_name"], meta["in_host"] = "", "false"
    for k in range(5):
        meta.loc[meta.index[rows[2 * k:2 * k + 2]], "strain_name"] = f"HM{k}"
        meta.loc[meta.index[rows[2 * k]], "in_host"] = "true"
    res = run_uti(ctx, out, ("png",), study=test_studies[0], n_perm=20)
    assert res["n_patients"] == 5 and res["conditions"] == {"UTI": 5, "UR": 5} and 0 <= res["correct"] <= 5
    # glu-cas: the two media of a training study, paired by growth phase; the metrics say it was fitted
    tr = np.where(ctx.gse == "GSE00")[0]                                      # exponential and stationary samples
    meta.loc[meta.index[tr[::2]], "amino_acids_supplied"] = "true"
    meta.loc[meta.index[tr[1::2]], "amino_acids_supplied"] = "false"
    res = run_glu_cas(ctx, out, ("png",), study="GSE00", n_perm=20)
    assert res["fitted_by_the_model"] == (ctx.split[tr] == 1).any() and res["lda"]["treatments"] == {"CAS": 5, "GLU": 5}
    assert res["paired"]["n_pairs"] == 2 and (out / "fig_glu_cas_lda_projection.png").exists()
    assert not list(out.glob("*axis_genes*.png")) and not (out / "fig_glu_cas_axis.png").exists() and not (out / "fig_uti_axis.png").exists()
    assert (out / "uti_axis_genes.tsv").exists() and (out / "glu_cas_gene_correlations.tsv").exists()   # the gene tables stay


def test_case_study_pathway_analysis(tmp_path):
    """The pathway analysis of a case-study axis: preranked GSEA of the gene ranking against a gene-set table, positive
    NES for a set at the top of the ranking, one table and figure per kind of gene set."""
    pytest.importorskip("gseapy")
    from ecoli_atlas.casestudy.pathways import pathway_analysis
    genes = [f"g{i:03d}" for i in range(200)]
    rho = pd.Series(np.linspace(1, -1, 200), index=genes)
    sets = pd.DataFrame({"term": ["kegg:top", "imodulon:bottom", "kegg:mixed"], "namespace": ["kegg_pathway", "imodulon_x", "kegg_pathway"],
                         "name": ["top set", "bottom set", "mixed set"],
                         "genes": [",".join(genes[:15]), ",".join(genes[-15:]), ",".join(genes[::13])]})
    sets.to_csv(tmp_path / "modules.tsv", sep="\t", index=False)
    res = pathway_analysis(rho, tmp_path, "oxygen", "low oxygen", "aerobic", ("png",), False, tmp_path / "modules.tsv", None, 200, lambda *a: None)
    t = pd.read_csv(tmp_path / "oxygen_gsea_modules.tsv", sep="\t").set_index("term")
    assert t.loc["kegg:top", "nes"] > 0 > t.loc["imodulon:bottom", "nes"] and t.loc["imodulon:bottom", "namespace"] == "imodulon_x"
    assert t.loc["kegg:top", "database"] == "KEGG pathway" and t.loc["imodulon:bottom", "database"] == "iModulon"
    assert "gsea_modules" in res and "gsea_go" not in res                 # one figure per database
    assert (tmp_path / "fig_oxygen_gsea_kegg_pathway.png").exists() and (tmp_path / "fig_oxygen_gsea_imodulon.png").exists()


def test_batch_tracking_plot(tmp_path):
    """fig_batch_tracking from a per-study table: panels ordered by the between-study spread summed over the strains,
    one y span for every panel, r of each set with the x axis (phase score or ribosomal proteins); other lab strains as a
    third group; the top sets from the batch GSEA tables."""
    from ecoli_atlas.figures.batch_tracking import plot_batch_tracking, spreads, top_sets
    rng = np.random.default_rng(0)
    rib = rng.uniform(11, 16, 12)
    t = pd.DataFrame({"strain": ["MG1655"] * 8 + ["BW25113"] * 4, "gse": [f"G{i}" for i in range(12)], "n": rng.integers(1, 9, 12),
                      "regulondb:RpoS+": 20 - rib + rng.normal(0, 0.1, 12), "regulondb:Crp+": 15 - 0.5 * rib,
                      "regulondb:FliA+": np.where(np.arange(12) % 3 == 0, 12.0, 5.0), "ribosome": rib, "phase": (16 - rib) / 5})
    res = plot_batch_tracking(t, tmp_path, ("png",), {"regulondb:RpoS+": "RpoS (activated)"}, x="ribosome")
    assert list(res["sets"]) == list(spreads(t, ["regulondb:RpoS+", "regulondb:Crp+", "regulondb:FliA+"]).index)
    assert list(res["sets"])[0] == "regulondb:FliA+" and res["sets"]["regulondb:RpoS+"]["r"] < -0.9
    assert res["y_span_log2"] == pytest.approx(8.0) and (tmp_path / "fig_batch_tracking.png").exists()
    assert res["sets"]["regulondb:RpoS+"]["r2"] > 0.95 and res["sets"]["regulondb:FliA+"]["r2"] < 0.3
    assert res["sets"]["regulondb:RpoS+"]["residual_sd"] < 0.2 < res["sets"]["regulondb:FliA+"]["residual_sd"]
    assert top_sets(tmp_path) is None                                        # no GSEA table
    pd.DataFrame({"term": ["regulondb:A+", "regulondb:B-", "regulondb:C+", "kegg:x"],
                  "database": ["RegulonDB", "RegulonDB", "RegulonDB", "KEGG pathway"], "nes": [2.0, 3.0, 4.0, 5.0],
                  "fdr": [0.01, 0.01, 0.2, 0.01]}).to_csv(tmp_path / "gsea_batch_modules.tsv", sep="\t", index=False)
    top = top_sets(tmp_path)
    assert list(top["term"]) == ["regulondb:B-", "regulondb:A+"]                 # RegulonDB, FDR < 0.05, by NES
    t2 = t.rename(columns={"regulondb:RpoS+": "regulondb:B-", "regulondb:Crp+": "regulondb:A+"}).drop(columns="regulondb:FliA+")
    t2 = pd.concat([t2, t2.iloc[:2].assign(strain="other lab strain", strain_name="W3110", gse=["H1", "H2"])])
    res = plot_batch_tracking(t2, tmp_path, ("png",), nes=top, x="phase")
    assert list(res["sets"]) == ["regulondb:B-", "regulondb:A+"]                   # in the order of the NES
    assert res["x"] == "phase" and res["studies"]["other lab strain"] == 2 and res["sets"]["regulondb:B-"]["r"] > 0.9


def test_batch_clusters():
    """Genes that move together between studies fall into one cluster, opposite ones into one group; a gene one study
    alone moves is left out; names follow the overlap rule; the study SD is separated from the replicate SD."""
    from ecoli_atlas.figures import batch_clusters as bc
    rng = np.random.default_rng(0)
    k, per = 14, 3
    growth = rng.uniform(12, 16, k)
    a, b = rng.normal(0, 2, k), rng.normal(0, 2, k)
    a -= a.mean(); b -= b.mean()
    b -= a * (a @ b) / (a @ a)                    # two independent study effects
    S = np.full((k, 40), 8.0) + rng.normal(0, 0.05, (k, 40))
    S[:, 0:8] += a[:, None]                       # cluster A
    S[:, 8:14] -= a[:, None]                      # its mirror image
    S[:, 14:20] += b[:, None]                     # cluster B
    S[:, 20:24] += (growth - growth.mean())[:, None] * 2      # growth only
    S[3, 30] += 9                                 # one study alone
    S[:, 39] = 1.0                                # too weakly expressed
    exclude = np.zeros(40, dtype=bool)
    R, idx, n_one = bc.growth_residuals(S, growth, exclude)
    assert n_one == 1 and 30 not in idx and 39 not in idx
    clusters = bc.gene_clusters(R, idx, top=24, cut=0.5, min_cluster=5)
    found = sorted(tuple(int(i) for i in v) for v in clusters.values())
    assert found == [tuple(range(0, 8)), tuple(range(8, 14)), tuple(range(14, 20))]
    means = np.array([R[v].mean(0) for v in clusters.values()])
    groups = bc.cluster_groups(means)
    by = {tuple(int(i) for i in v)[0]: g for v, g in zip(clusters.values(), groups)}
    assert by[0] == by[8] != by[14]
    sets = {"whole A": np.arange(0, 8), "two of B": np.array([14, 15]), "half of everything": np.arange(0, 40, 2)}
    ov = bc.overlaps(clusters, sets, len(idx))
    first = next(c for c, v in clusters.items() if v[0] == 0)
    assert bc.cluster_names(ov, first) == ["whole A 8/8"]
    assert not ov.loc[ov["set"] == "two of B", "names"].any()            # two shared genes do not name a cluster
    # the genes named in a label: by spread, annotated genes with a name of their own first
    feature = np.array(["CDS_b0001_yabC", "ncRNA_RF00001", "CDS_b0003_flhD", "CDS_b0004_fliA", "ncRNA_b0005_ryhB"], dtype=object)
    names = np.array(["yabC", "ncRNA_RF00001", "flhD", "fliA", "ryhB"], dtype=object)
    Rx = np.outer([5.0, 4.0, 3.0, 2.0, 1.0], rng.normal(0, 1, 10))
    assert names[bc.example_genes(Rx, np.arange(5), feature, names)].tolist() == ["flhD", "fliA", "ryhB"]
    assert names[bc.example_genes(Rx, np.array([0, 1, 2]), feature, names)].tolist() == ["flhD", "yabC", "ncRNA_RF00001"]
    # samples: study effect a, small replicate noise
    sidx = np.repeat(np.arange(k), per)
    y = 8 + a[sidx] + rng.normal(0, 0.2, k * per)
    sp = bc.spread(y, sidx, growth[sidx] + rng.normal(0, 0.1, k * per))
    assert sp["replicate_sd"] == pytest.approx(0.2, abs=0.08) and sp["study_over_replicate"] > 4


def test_variation_null():
    """A set whose genes move together between studies is far above random sets of the same units and expression;
    random genes are not; the ratio of the residual SD ignores what follows x."""
    from ecoli_atlas.figures.batch_tracking import variation_null
    rng = np.random.default_rng(0)
    S, G = 30, 600
    xv = rng.normal(0, 1, S)
    M = rng.uniform(3, 13, G)[None, :] + rng.normal(0, 0.5, (S, G))   # genes at many expression levels
    M[:, :20] += rng.normal(0, 2, S)[:, None]            # a program that varies between studies
    M[:, 20:40] += 2 * xv[:, None]                        # one that follows x
    unit = np.arange(G) // 2                              # two-gene units
    res = variation_null(M, xv, {"var": np.arange(20), "x": np.arange(20, 40), "rand": np.arange(100, 140)}, unit,
                         n_null=300).set_index("key")
    assert res.loc["var", "sd_ratio"] > 3 and res.loc["var", "p_residual"] < 0.01
    assert res.loc["x", "sd_ratio"] > 3 and res.loc["x", "residual_ratio"] < 1.5
    assert 0.5 < res.loc["rand", "sd_ratio"] < 1.5 and res.loc["rand", "p_sd"] > 0.05


def test_regulon_slopes():
    """batch_tracking_regulons.tsv: every RegulonDB regulon of the GSEA table with its slope against the x axis over the
    studies, BH q over the regulons, and the counts of enriched regulons without a slope."""
    from ecoli_atlas.figures.batch_tracking import regulon_slopes, _bh
    rng = np.random.default_rng(1)
    rib = rng.uniform(11, 16, 20)
    t = pd.DataFrame({"strain": "MG1655", "gse": [f"G{i}" for i in range(20)], "n": 2, "ribosome": rib,
                      "regulondb:A": 20 - rib + rng.normal(0, 0.1, 20),            # follows the ribosomal proteins
                      "regulondb:B": np.where(np.arange(20) % 2 == 0, 12.0, 5.0),  # on / off, no slope
                      "regulondb:C": rng.normal(8, 1, 20)})
    gsea = pd.DataFrame({"term": ["regulondb:B", "regulondb:A", "regulondb:C", "regulondb:D"],
                         "name": ["B", "A", "C", "D"], "database": "RegulonDB", "nes": [5.0, 4.0, 3.0, 2.0],
                         "fdr": [0.001, 0.001, 0.2, 0.01], "lead_genes": "x"})
    out, c = regulon_slopes(t, gsea, shown=["regulondb:B", "regulondb:A"])
    o = out.set_index("term")
    assert "lead_genes" not in out and list(out["term"]) == list(gsea["term"])
    assert o.loc["regulondb:A", "q_slope"] < 0.001 and o.loc["regulondb:A", "slope"] == pytest.approx(-1, abs=0.05)
    assert o.loc["regulondb:B", "q_slope"] >= 0.05 and np.isnan(o.loc["regulondb:D", "p_slope"])   # D: no column
    assert c["regulons"] == 4 and c["tested"] == 3 and c["enriched"] == 3 and c["enriched_tested"] == 2
    assert c["enriched_without_slope"] == 1 and c["shown_without_slope"] == ["B"]
    assert c["with_slope"] + c["without_slope"] == c["tested"]
    q = _bh(np.array([0.01, 0.04, 0.03, np.nan]))
    assert np.isnan(q[3]) and q[:3] == pytest.approx([0.03, 0.04, 0.04])


def test_study_boot():
    """The interval over studies is wider than one over samples when the values differ by study, and holds the mean."""
    from ecoli_atlas.figures.leakage import study_boot
    from ecoli_atlas.utils import boot_ci
    rng = np.random.default_rng(3)
    study = np.repeat(np.arange(12), 10)
    values = rng.normal(0, 1, 12)[study] + rng.normal(0, 0.1, 120)
    lo, hi = study_boot(values, study)
    slo, shi = boot_ci(values, n_boot=2000, seed=0)
    assert lo < values.mean() < hi and (hi - lo) > 2 * (shi - slo)
    one = study_boot(np.ones(30), np.repeat(np.arange(3), 10))
    assert one == (1.0, 1.0)


def test_compact_letters_and_holm():
    from ecoli_atlas.figures.leakage import compact_letters, holm, study_boot_p
    pair = lambda a, b: frozenset((a, b))
    assert compact_letters(["a1", "a2", "a3"], set()) == {"a1": "a", "a2": "a", "a3": "a"}
    assert compact_letters(["x", "y", "z"], {pair("x", "z")}) == {"x": "a", "y": "ab", "z": "b"}
    assert compact_letters(["x", "y", "z"], {pair("x", "y"), pair("x", "z"), pair("y", "z")}) == {"x": "a", "y": "b", "z": "c"}
    got = compact_letters(["p", "q", "r", "s"], {pair("p", "r"), pair("p", "s"), pair("q", "s")})
    assert got == {"p": "a", "q": "ab", "r": "bc", "s": "c"}
    adj = holm({"k1": 0.01, "k2": 0.04, "k3": 0.03})
    assert adj["k1"] == pytest.approx(0.03) and adj["k3"] == pytest.approx(0.06) and adj["k2"] == pytest.approx(0.06)
    rng = np.random.default_rng(5)
    study = np.repeat(np.arange(15), 6)
    assert study_boot_p(0.5 + rng.normal(0, 0.1, 15)[study] + rng.normal(0, 0.1, 90), study, n_boot=2000) < 0.01
    assert study_boot_p(rng.normal(0, 1, 15)[study] + rng.normal(0, 0.1, 90), study, n_boot=2000) > 0.05


def test_lab_subsets_exclusions():
    """the LB subsets leave out the excluded studies and the excluded single samples, and keep the rest of their study"""
    from ecoli_atlas.figures.pca import LB_EXCLUDED_SAMPLES, LB_EXCLUDED_STUDIES, OTHER_LAB, lab_subsets
    gone_sample, gone_study = next(iter(LB_EXCLUDED_SAMPLES)), next(iter(LB_EXCLUDED_STUDIES))
    ids = ["S1", gone_sample, "S3", "S4", "S5"]
    gse = np.array(["A", "A", gone_study, "B", "B"], dtype=object)
    cols = {"strain_name": ["MG1655", "MG1655", "MG1655", "BW25113", "W3110"], "base_medium": ["LB"] * 5,
            "is_wild_type": ["true"] * 5, "treated": ["false"] * 5, "growth_temperature": ["37", "", "37", "37", "24"],
            "strain_group": ["K-12"] * 5}

    class Ctx:
        def labels(self, head):
            return np.array(["exponential"] * 5 if head == "phase" else ["rich"] * 5, dtype=object)

        def column(self, name):
            return np.array(cols[name], dtype=object)
    ctx = Ctx()
    ctx.ids, ctx.gse = ids, gse
    sub = lab_subsets(ctx)
    assert sub["MG1655"].tolist() == [True, False, False, False, False]
    assert sub["BW25113"].tolist() == [False, False, False, True, False]
    assert not sub[OTHER_LAB].any()                      # the W3110 sample is at 24 C
