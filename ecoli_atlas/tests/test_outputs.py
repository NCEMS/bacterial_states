"""Prefixed output files (`--prefix`, outputs.py): several commands writing into one folder."""
import pytest

from ecoli_atlas.outputs import embed_output, prefixed_name, run_prefixed


def test_names_under_a_prefix():
    assert prefixed_name("axis_", "axis_acid_scores.tsv") == "axis_acid_scores.tsv"                  # has it already
    assert prefixed_name("axis_", "fig_axis_acid_distributions.png") == "axis_fig_axis_acid_distributions.png"
    assert prefixed_name("drivers_by_study_", "drivers_axis_acid_within_study.tsv") == "drivers_by_study_axis_acid_within_study.tsv"
    assert prefixed_name("drivers_by_study_", "units_axis_acid.tsv") == "drivers_by_study_units_axis_acid.tsv"
    assert prefixed_name("", "x.tsv") == "x.tsv"


def test_a_run_is_moved_under_the_prefix(tmp_path):
    out = tmp_path / "atlas"

    def run(work):
        (work / "embedding.tsv").write_text("new")
        (work / "seeds" / "seed_1").mkdir(parents=True)
        (work / "seeds" / "seed_1" / "embedding.tsv").write_text("s")
        return 0
    out.mkdir()
    (out / "axis_x_scores.tsv").write_text("of another command")
    (out / "embed_embedding.tsv").write_text("old")
    rc, names = run_prefixed(out, "embed_", run)
    assert rc == 0 and sorted(names) == ["embed_embedding.tsv", "embed_seeds"]
    assert sorted(p.name for p in out.iterdir()) == ["axis_x_scores.tsv", "embed_embedding.tsv", "embed_seeds"]
    assert (out / "embed_embedding.tsv").read_text() == "new" and (out / "embed_seeds" / "seed_1" / "embedding.tsv").exists()
    # a run that raises leaves the folder as it was; one that returns a failure keeps what it wrote
    def broken(work):
        (work / "embedding.tsv").write_text("broken")
        raise RuntimeError("stopped")
    with pytest.raises(RuntimeError):
        run_prefixed(out, "embed_", broken)
    assert (out / "embed_embedding.tsv").read_text() == "new" and len(list(out.iterdir())) == 3
    rc, names = run_prefixed(out, "embed_", lambda work: (work / "report.json").write_text("{}") and 1)
    assert rc == 1 and names == ["embed_report.json"] and len(list(out.iterdir())) == 4
    with pytest.raises(ValueError, match="--prefix"):
        run_prefixed(out, "sub/dir_", run)


def test_the_files_of_an_embed_output_are_found(tmp_path):
    plain, pre = tmp_path / "plain", tmp_path / "pre"
    for d, names in ((plain, ["embedding.tsv", "predictions.tsv"]), (pre, ["embed_embedding.tsv", "embed_predictions.tsv", "extract_G1_embedding.tsv"])):
        d.mkdir()
        for n in names:
            (d / n).write_text("")
    emb, beside = embed_output(plain)
    assert emb == plain / "embedding.tsv" and beside("predictions.tsv") == plain / "predictions.tsv"
    emb, beside = embed_output(pre)                                       # a folder written with --prefix embed_
    assert emb == pre / "embed_embedding.tsv" and beside("seeds") == pre / "embed_seeds"
    emb, beside = embed_output(pre / "extract_G1_embedding.tsv")          # the embedding file itself, any prefix
    assert emb == pre / "extract_G1_embedding.tsv" and beside("predictions.tsv") == pre / "extract_G1_predictions.tsv"
