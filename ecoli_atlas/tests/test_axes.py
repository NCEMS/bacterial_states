import json

import numpy as np
import pandas as pd
import pytest

from ecoli_atlas.axes import AxisSpec, axis_scores, block_columns, category_frame, pair_order, study_folds, summarize
from ecoli_atlas.cli import main

CATS = ["a", "b", "c", "d", "e"]


def synthetic(n_studies=12, per=20, dim=8, seed=0):
    """An embedding in which one direction carries a latent position (the category rank plus noise)
    and every study has its own offset; study s lacks category (s mod 5)."""
    rng = np.random.RandomState(seed)
    direction = rng.normal(size=dim)
    rows, Z = [], []
    for s in range(n_studies):
        offset = rng.normal(scale=0.6, size=dim)
        for j in range(per):
            r = j % 5
            if r == s % 5:
                continue
            Z.append((r + rng.normal(scale=0.25)) * direction + offset + rng.normal(scale=0.3, size=dim))
            rows.append({"sample": f"S{s:02d}_{j:02d}", "gse": f"G{s:02d}", "split": 1 if s < 9 else 3, "category": CATS[r]})
    frame = pd.DataFrame(rows).set_index("sample")
    return np.array(Z), frame


def test_axis_spec_parsing():
    spec = AxisSpec.parse("phase:growth_phase:x,y,z", holdout=["z", "other"])
    assert (spec.name, spec.column, spec.categories, spec.holdout, spec.fitted) == ("phase", "growth_phase", ["x", "y", "z"], ("z",), ["x", "y"])
    for bad in ("phase:growth_phase", "p:c:x", "p:c:x,x"):
        with pytest.raises(ValueError):
            AxisSpec.parse(bad)
    with pytest.raises(ValueError, match="fewer than two"):
        AxisSpec.parse("p:c:x,y", holdout=["y"])
    # grouped categories: label=value1+value2; a value in two categories is refused
    g = AxisSpec.parse("carbon:carbon_source:sugar=glucose+other_sugar,non_sugar=glycerol+organic_acid,acetate")
    assert g.categories == ["sugar", "non_sugar", "acetate"] and g.values_of("non_sugar") == ("glycerol", "organic_acid")
    assert g.values_of("acetate") == ("acetate",)
    with pytest.raises(ValueError, match="two categories"):
        AxisSpec.parse("c:col:a=x+y,b=y+z")
    meta = pd.DataFrame({"carbon_source": ["glucose", "glycerol", "other_sugar", "mixed", "organic_acid"],
                         "medium_class": ["defined_minimal"] * 4 + ["complex"]}, index=list("abcde"))
    splits = pd.DataFrame({"gse": ["G1", "G2", "G3", "G4", "G5"], "split": 1}, index=list("abcde"))
    frame = category_frame(meta, splits, g, {"medium_class": ["defined_minimal"]})
    assert frame["category"].tolist() == ["sugar", "non_sugar", "sugar", "", ""]
    assert block_columns({"embedding_blocks": [{"block": "phase", "start": 0, "end": 2}, {"block": "residual", "start": 2, "end": 5}]}, "residual", 5) == [2, 3, 4]
    with pytest.raises(ValueError, match="no embedding block"):
        block_columns({"embedding_blocks": []}, "phase", 5)


def test_study_folds_keep_studies_together():
    study = np.repeat([f"g{i}" for i in range(7)], [30, 5, 5, 5, 5, 5, 5])
    fold = study_folds(study, 3, seed=1)
    assert set(fold) == {0, 1, 2} and all(len(set(fold[study == g])) == 1 for g in set(study))


def test_scores_follow_the_order_and_are_out_of_fold():
    Z, frame = synthetic()
    spec = AxisSpec("x", "category", CATS)
    res = axis_scores(Z, frame, spec, n_folds=4)
    s = res["scores"]
    assert s["ordinal"].notna().all() and s["anchor"].notna().all() and set(s["role"]) == {"fitted"}
    med = s.groupby("category")["ordinal"].median().reindex(CATS)
    assert med.is_monotonic_increasing and abs(med["a"]) < 0.25 and abs(med["e"] - 1) < 0.25
    summary = summarize(s, spec)
    for method in ("ordinal", "anchor"):
        block = summary["methods"][method]
        assert block["all"]["spearman"] > 0.9 and block["all"]["within_study"]["share_in_order_mean_over_studies"] > 0.9
        assert block["not_in_embedding_fit"]["n"] == int((frame["split"] == 3).sum())
    assert list(res["thresholds"]) == ["a|b", "b|c", "c|d", "d|e"] and np.all(np.diff(list(res["thresholds"].values())) > 0)
    # out of fold: a study's scores do not depend on its own categories (reverse them for one study)
    g3 = (frame["gse"] == "G03").to_numpy()
    flipped = frame.copy()
    flipped.loc[g3, "category"] = flipped.loc[g3, "category"].map(dict(zip(CATS, CATS[::-1])))
    again = axis_scores(Z, flipped, spec, n_folds=4)["scores"]
    assert np.allclose(again.loc[g3, "ordinal"], s.loc[g3, "ordinal"], atol=1e-6) and np.allclose(again.loc[g3, "anchor"], s.loc[g3, "anchor"], atol=1e-6)


def test_held_out_categories_extrapolate_and_interpolate():
    Z, frame = synthetic()
    res = axis_scores(Z, frame, AxisSpec("x", "category", CATS, holdout=("e",)), n_folds=4)
    s = res["scores"]
    assert set(s.loc[s["category"] == "e", "role"]) == {"holdout"} and "d|e" not in res["thresholds"]
    assert s.loc[s["category"] == "e", "ordinal"].median() > 1.15            # beyond the last fitted category (d = 1)
    check = summarize(s, AxisSpec("x", "category", CATS, holdout=("e",)))["methods"]["ordinal"]["holdout"]["e"]
    assert check["share_above_d"] > 0.9
    mid = axis_scores(Z, frame, AxisSpec("x", "category", CATS, holdout=("c",)), n_folds=4)["scores"]
    med = mid.groupby("category")["ordinal"].median()
    assert med["b"] < med["c"] < med["d"]


def test_an_end_category_of_one_study_is_refused():
    Z, frame = synthetic()
    frame.loc[(frame["category"] == "a") & (frame["gse"] != "G01"), "category"] = ""
    with pytest.raises(ValueError, match="one study only"):
        axis_scores(Z, frame, AxisSpec("x", "category", CATS))


def test_pair_order_counts_every_study_once():
    s = pd.DataFrame({"gse": ["g1"] * 4 + ["g2"] * 2, "rank": [0, 0, 1, 1, 0, 1], "category": list("aabbab"), "v": [0.0, 0.1, 1.0, 1.1, 2.0, 1.0]})
    out = pair_order(s, "v")
    assert out["n_pairs"] == 5 and out["n_studies"] == 2 and out["share_in_order"] == 0.8 and out["share_in_order_mean_over_studies"] == 0.5


def test_cli_writes_tables_and_figures(tmp_path):
    Z, frame = synthetic()
    models = tmp_path / "bundle"
    models.mkdir()
    emb = pd.DataFrame(Z, index=frame.index, columns=[f"z{i + 1}" for i in range(Z.shape[1])])
    emb.index.name = "sample"
    emb.to_csv(models / "embedding.tsv", sep="\t")
    pd.DataFrame({"gse": frame["gse"], "reference": True, "split": frame["split"], "cv_fold": 1.0}).to_csv(models / "splits.csv")
    (models / "manifest.json").write_text(json.dumps({"embedding_blocks": [{"block": "phase", "start": 0, "end": 3}, {"block": "residual", "start": 3, "end": 8}]}))
    meta = pd.DataFrame({"GSM": frame.index, "GSE": frame["gse"].to_numpy(), "letter": frame["category"].to_numpy(),
                         "size": np.where(frame["category"].isin(["a", "b"]), "small", "large"), "treated": "false"})
    meta.to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    series = pd.DataFrame({"sample": frame.index[frame["gse"] == "G00"], "series": "G00 line", "x": np.arange((frame["gse"] == "G00").sum()) + 1.0})
    series.to_csv(tmp_path / "series.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    args = ["axes", "--models", str(models), "--metadata", str(tmp_path / "meta.tsv"), "--out", str(out), "--formats", "png", "--where", "treated=false"]
    assert main(args + ["--axis", "letter:letter:a,b,c,d,e", "--axis", "size:size:small,large", "--holdout", "e", "--series", str(tmp_path / "series.tsv")]) == 0
    names = {p.name for p in out.iterdir()}
    assert {"axis_letter_scores.tsv", "axis_letter_summary.json", "fig_axis_letter_distributions.png", "fig_axis_letter_series.png",
            "axis_size_scores.tsv", "fig_axes_letter_by_size.png"} <= names
    scores = pd.read_csv(out / "axis_letter_scores.tsv", sep="\t", index_col=0)
    assert len(scores) == len(frame) and set(scores["role"].dropna()) == {"fitted", "holdout"}
    summary = json.loads((out / "axis_letter_summary.json").read_text())
    assert summary["holdout"] == ["e"] and summary["where"] == {"treated": ["false"]} and len(summary["weights"]["ordinal"]) == 8
    assert main(args + ["--axis", "letter:letter:a,b,c,d,e", "--blocks", "phase"]) == 0
    assert len(json.loads((out / "axis_letter_summary.json").read_text())["weights"]["ordinal"]) == 3
    assert main(args + ["--axis", "letter:nope:a,b"]) == 1 and main(args + ["--axis", "letter:letter:a,b", "--blocks", "nope"]) == 1


def test_cli_scores_new_samples(tmp_path):
    """--query places embedded new samples on the axes (scored only), --exclude-study keeps an atlas study out of the fits,
    and --series reads a sample table as PATH:SERIES_COLUMN:X_COLUMN."""
    Z, frame = synthetic()
    models = tmp_path / "bundle"
    models.mkdir()
    cols = [f"z{i + 1}" for i in range(Z.shape[1])]
    emb = pd.DataFrame(Z, index=frame.index, columns=cols)
    emb.index.name = "sample"
    emb.to_csv(models / "embedding.tsv", sep="\t")
    pd.DataFrame({"gse": frame["gse"], "reference": True, "split": frame["split"], "cv_fold": 1.0}).to_csv(models / "splits.csv")
    (models / "manifest.json").write_text(json.dumps({"embedding_blocks": [{"block": "phase", "start": 0, "end": 3}, {"block": "residual", "start": 3, "end": 8}]}))
    pd.DataFrame({"GSM": frame.index, "GSE": frame["gse"].to_numpy(), "letter": frame["category"].to_numpy(), "treated": "false"}).to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    # new samples: copies of study G01's samples under other names, with a sample table giving a series
    g01 = frame.index[frame["gse"] == "G01"]
    q = emb.loc[g01].copy()
    q.index = [f"new{i}" for i in range(len(q))]
    (tmp_path / "embedded").mkdir()
    q.to_csv(tmp_path / "embedded" / "embedding.tsv", sep="\t")
    rng = np.random.RandomState(1)
    pd.DataFrame({"p_stationary": rng.uniform(size=len(q)), "p_minimal": rng.uniform(size=len(q)), "p_lab": 1.0},
                 index=pd.Index(q.index, name="sample")).to_csv(tmp_path / "embedded" / "predictions.tsv", sep="\t")
    pd.DataFrame({"p_stationary": rng.uniform(size=len(emb)), "p_minimal": rng.uniform(size=len(emb)), "phase_label": "stationary",
                  "medium_label": ""}, index=emb.index).to_csv(models / "predictions.tsv", sep="\t")
    pd.DataFrame({"sample_id": q.index, "rep": "r1", "hours": np.arange(len(q)) + 1,
                  "point": [f"T{i}" for i in range(len(q))]}).to_csv(tmp_path / "samples.csv", index=False)
    out = tmp_path / "out"
    args = ["axes", "--models", str(models), "--metadata", str(tmp_path / "meta.tsv"), "--out", str(out), "--formats", "png",
            "--axis", "letter:letter:a,b,c,d,e", "--axis", "copy:letter:a,e", "--query", str(tmp_path / "embedded"), "--query-study", "NEW",
            "--exclude-study", "G01", "--series", f"{tmp_path / 'samples.csv'}:rep:hours"]
    assert main(args) == 0
    s = pd.read_csv(out / "axis_letter_scores.tsv", sep="\t", index_col=0)
    assert not set(g01) & set(s.index)                                   # the excluded study is gone
    new = s.loc[list(q.index)]
    assert (new["role"] == "query").all() and (new["gse"] == "NEW").all() and new["ordinal"].notna().all()
    assert {"fig_axis_letter_series.png", "fig_axes_letter_by_copy.png", "fig_heads_series.png",
            "fig_heads_phase_by_medium.png"} <= {p.name for p in out.iterdir()}
    # one folder for several commands: the query read from files written with --prefix embed_, the axes written with --prefix axis_
    shared = tmp_path / "atlas"
    shared.mkdir()
    for f in (tmp_path / "embedded").iterdir():
        (shared / f"embed_{f.name}").write_bytes(f.read_bytes())
    both = list(args)
    both[both.index("--out") + 1], both[both.index("--query") + 1] = str(shared), str(shared)
    assert main(both + ["--prefix", "axis_"]) == 0
    names = {p.name for p in shared.iterdir()}
    assert {"axis_letter_scores.tsv", "axis_fig_axis_letter_series.png", "axis_fig_heads_series.png", "embed_embedding.tsv"} <= names
    assert all(n.startswith(("axis_", "embed_")) for n in names)
    assert pd.read_csv(shared / "axis_letter_scores.tsv", sep="\t", index_col=0).loc[list(q.index), "ordinal"].to_numpy() == pytest.approx(
        new["ordinal"].to_numpy())
    for x_axis in ("categorical", "linear", "log"):                 # every x axis of the series figures
        assert main(args + ["--series-x", x_axis, "--out", str(tmp_path / f"x_{x_axis}")]) == 0
        assert (tmp_path / f"x_{x_axis}" / "fig_axis_letter_series.png").exists()
    # --series-labels: a column of the sample table names the positions; an unknown column is refused
    from ecoli_atlas.cli import _series_table
    from ecoli_atlas.figures.axes import _ticks
    named = _series_table(f"{tmp_path / 'samples.csv'}:rep:hours", "NEW", "point")
    assert _ticks(named, [1, 2]) == ["T0", "T1"] and _ticks(named.drop(columns="tick"), [1, 2]) == ["1", "2"]
    assert main(args + ["--series-labels", "point", "--out", str(tmp_path / "named")]) == 0
    assert main(args + ["--series-labels", "nothing", "--out", str(tmp_path / "named")]) != 0
    # a query embedded with another bundle (other columns) is refused
    q.rename(columns={"z1": "x1"}).to_csv(tmp_path / "embedded" / "embedding.tsv", sep="\t")
    assert main(args) == 1


def test_within_study_axis_ignores_what_differs_between_studies():
    """Two categories that exist only as a contrast inside four studies with large offsets of their own: the within-study
    axis puts every study's own reference at 0 and its other category near 1, held out or not, and a third group of a
    fitted study that was only scored on the other side (the anchor score, a shrunk discriminant, near -1; the ordinal
    score, fitted on a dozen samples per fold, less exactly); a study with one category takes no part and has no score."""
    rng = np.random.RandomState(1)
    dim, effect = 8, np.r_[1.0, np.zeros(7)]
    rows, Z = [], []
    for s in range(5):
        offset = rng.normal(scale=3.0, size=dim)
        for cat, shift in (("wt", 0.0), ("mut", 1.0), ("", -1.0)):
            if s == 4 and cat != "wt":
                continue
            for j in range(4):
                Z.append(offset + shift * effect + rng.normal(scale=0.1, size=dim))
                rows.append({"sample": f"S{s}_{cat or 'other'}_{j}", "gse": f"G{s}", "split": 1, "category": cat})
    frame, Z = pd.DataFrame(rows).set_index("sample"), np.array(Z)
    spec = AxisSpec.parse("m:c:wt,mut")
    s = axis_scores(Z, frame, spec, n_folds=4, within_study=True)["scores"]
    fitted = s[s["gse"] != "G4"]
    assert set(fitted.loc[fitted["category"] != "", "role"]) == {"fitted"}
    means = fitted.groupby(["gse", "category"])["ordinal"].mean().unstack()
    assert np.allclose(means["wt"], 0, atol=1e-9)
    assert means["mut"].between(0.7, 1.3).all() and (means[""] < -0.2).all()
    anchor = fitted.groupby(["gse", "category"])["anchor"].mean().unstack()
    assert anchor["mut"].between(0.7, 1.3).all() and anchor[""].between(-1.3, -0.7).all()
    assert set(s.loc[s["gse"] == "G4", "role"]) == {"one_category"} and s.loc[s["gse"] == "G4", "ordinal"].isna().all()
    plain = axis_scores(Z, frame, spec, n_folds=4)["scores"]          # across studies the offsets swamp the contrast
    assert plain.loc[plain["category"] == "wt"].groupby("gse")["ordinal"].mean().abs().max() > 2
    one = frame["gse"] == "G4"                                        # no study with two categories: nothing to fit
    with pytest.raises(ValueError, match="two fitted categories"):
        axis_scores(Z[one.to_numpy()], frame[one], spec, within_study=True)



def test_equal_studies_do_not_depend_on_the_size_of_a_study_contrast():
    """With equal studies the fitted direction changes less when one study's contrast is made ten times larger: every
    study's centred samples are brought to the same contrast length before the fit (the columns are still divided by
    the SD of the samples as they are, which the larger contrast changes a little)."""
    rng = np.random.RandomState(2)
    dim = 6
    rows, Z = [], []
    for s in range(3):
        offset, step = rng.normal(scale=5.0, size=dim), np.eye(dim)[0] + 0.5 * np.eye(dim)[1 + s]
        for cat, k in (("wt", 0.0), ("mut", 1.0)):
            for j in range(4):
                Z.append(offset + k * step + rng.normal(scale=0.05, size=dim))
                rows.append({"sample": f"S{s}_{cat}_{j}", "gse": f"G{s}", "split": 1, "category": cat})
    frame, Z = pd.DataFrame(rows).set_index("sample"), np.array(Z)
    g0 = (frame["gse"] == "G0").to_numpy()
    big = Z.copy()
    big[g0] = Z[g0].mean(0) + 10 * (Z[g0] - Z[g0].mean(0))
    spec = AxisSpec.parse("m:c:wt,mut")

    def direction(X, **kw):                                         # in the columns as they are: weights over the SD
        w = np.array(axis_scores(X, frame, spec, n_folds=3, within_study=True, **kw)["weights"]["ordinal"]) / X.std(0)
        return w / np.linalg.norm(w)
    equal, plain = direction(Z, equal_studies=True) @ direction(big, equal_studies=True), direction(Z) @ direction(big)
    assert equal > 0.98 and equal > plain
    with pytest.raises(ValueError, match="within_study"):
        axis_scores(Z, frame, spec, equal_studies=True)


def test_atlas_scale_gives_no_weight_to_a_column_the_fitted_samples_hardly_vary_in():
    """Fitted samples that all lie at one end of a column (all laboratory strains) while the atlas spans it: divided by
    the fitted samples' SD its noise takes weight and the other samples are scored by it; divided by the atlas SD
    (``column_sd``) it takes next to none."""
    rng = np.random.RandomState(3)
    rows, Z = [], []
    for s in range(6):
        offset = rng.normal(scale=0.5, size=5)
        for cat, k in (("lo", 0.0), ("hi", 1.0)):
            for j in range(4):
                z = offset + rng.normal(scale=0.3, size=5)
                z[0] += 2 * k
                z[4] = 3.0 + rng.normal(scale=0.01) + 0.01 * k           # nearly constant, with a trace of the contrast
                Z.append(z)
                rows.append({"sample": f"S{s}_{cat}_{j}", "gse": f"G{s}", "split": 1, "category": cat})
    for j in range(200):                                                 # the rest of the atlas spans the last column
        Z.append(np.r_[rng.normal(size=4), rng.normal(scale=3.0)])
        rows.append({"sample": f"A{j}", "gse": f"A{j // 4}", "split": 1, "category": ""})
    frame, Z = pd.DataFrame(rows).set_index("sample"), np.array(Z)
    spec = AxisSpec.parse("m:c:lo,hi")
    other = (frame["category"] == "").to_numpy()

    def follows(**kw):                                                   # how far the other samples' scores follow the column
        s = axis_scores(Z, frame, spec, n_folds=3, **kw)["scores"]["ordinal"].to_numpy()
        return abs(np.corrcoef(s[other], Z[other, 4])[0, 1]), s
    fitted, s_fit = follows()
    atlas, s_atlas = follows(column_sd=Z.std(0))
    assert fitted > 0.9 and atlas < 0.3
    hi, lo = (frame["category"] == "hi").to_numpy(), (frame["category"] == "lo").to_numpy()
    assert s_atlas[hi].mean() - s_atlas[lo].mean() > 0.7                 # the contrast itself is kept
