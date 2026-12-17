"""The comparison model `classifier_autoencoder` and the counts-per-million encoder input."""
import numpy as np
import pytest
import torch

from ecoli_atlas.config import HEADS, HParams, TrainConfig
from ecoli_atlas.models import ClassifierAutoencoder, build_model
from ecoli_atlas.preprocess import ZScore, input_cpm

ARCH = {"blocks": {h: {"width": 8, "depth": 2, "dropout": 0.1} for h in HEADS}, "residual": {"width": 8, "depth": 1, "dropout": 0.0}}


def test_input_cpm_sums_to_a_million():
    Y = np.array([[1.0, 3.0, 0.0], [0.0, 0.0, 0.0], [5.0, 5.0, 10.0]])
    c = input_cpm(Y)
    assert np.allclose(c.sum(axis=1), [1e6, 0.0, 1e6]) and np.allclose(c[0], [250000.0, 750000.0, 0.0])
    z = ZScore.fit(c)
    assert np.isfinite(z.apply(c)).all()


def test_forward_gives_embedding_and_calls():
    hp = HParams(block_dims={"phase": 3, "medium": 2, "lab_strain": 4}, res_dim=5)
    model = build_model("classifier_autoencoder", 20, 0, hp, arch=ARCH).eval()
    assert isinstance(model, ClassifierAutoencoder)
    x = torch.randn(7, 20, requires_grad=True)
    out = model(x, None, sample=False, train_blocks=True)
    assert out["mu"].shape == (7, hp.z_dim) and out["recon"].shape == (7, 20)
    assert set(out["logits"]) == set(HEADS) and all(v.shape == (7, 2) for v in out["logits"].values())
    g = torch.autograd.grad(out["mu"][:, 0].sum(), x)[0]                 # a block column depends on the input when the blocks are in the graph
    assert float(g.abs().sum()) > 0
    frozen = model(x, None)["mu"]
    assert torch.allclose(frozen, out["mu"])
    assert float(torch.autograd.grad(frozen[:, 0].sum(), x)[0].abs().sum()) == 0          # no gradient through the classifiers otherwise


def test_the_fit_sets_its_own_options_and_the_scale_is_checked():
    with pytest.raises(ValueError):
        build_model("classifier_autoencoder", 20, 0, HParams())                    # no architecture given
    cfg = TrainConfig(fit="classifier_autoencoder")
    assert cfg.input_scale == "cpm" and not cfg.mask_missing and not cfg.clean_inputs and cfg.replicate_penalty_w == 0 and cfg.input_shrink == 0
    assert cfg.hparams.block_dims == {"phase": 6, "medium": 12, "lab_strain": 4} and cfg.hparams.res_dim == 24 and cfg.epochs == 60
    assert TrainConfig.from_dict(cfg.to_dict() | {"hparams": {"block_dims": {"phase": 2, "medium": 2, "lab_strain": 2}}}).hparams.block_dims["phase"] == 2
    with pytest.raises(ValueError):
        TrainConfig(input_scale="tpm")


def test_train_through_the_cli_then_embed_axes_inputs(train_args, atlas_files, tmp_path):
    """`train --fit classifier-autoencoder` writes a bundle that loads, embeds the training samples as trained and has no count measures."""
    import json
    import pandas as pd
    from ecoli_atlas.artifacts import ModelBundle
    from ecoli_atlas.cli import main
    from ecoli_atlas.data import read_table
    from ecoli_atlas.embed import embed_counts
    from ecoli_atlas.io import read_counts
    out = tmp_path / "bundle"
    assert main(["train", *train_args, "--out", str(out), "--fit", "classifier-autoencoder", "--epochs", "5", "--device", "cpu", "--test-frac", "0.2"]) == 0
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["fit"] == "classifier_autoencoder" and manifest["config"]["input_scale"] == "cpm" and set(manifest["architecture"]) == {"blocks", "residual"}
    assert [(b["block"], b["end"] - b["start"]) for b in manifest["embedding_blocks"]] == [("phase", 6), ("medium", 12), ("lab_strain", 4), ("residual", 24)]
    ev = json.loads((out / "evaluation.json").read_text())
    assert ev["counts"] == {} and set(ev["heads"]["test"]) <= set(HEADS)
    hist = pd.read_csv(out / "history.tsv", sep="\t")
    assert set(hist["stage"]) == set(HEADS) | {"residual"} and (hist["stage"] == "residual").sum() == 5
    res = hist[hist["stage"] == "residual"]
    assert res["recon"].iloc[-1] < res["recon"].iloc[0]
    bundle = ModelBundle.load(out)
    emb = pd.read_csv(out / "embedding.tsv", sep="\t", index_col=0)
    assert emb.shape[1] == 46
    two = ["GSM0000", "GSM0105"]
    again = embed_counts(bundle, read_counts(atlas_files["counts"])[two], read_table(atlas_files["qc"]))["embedding"]
    assert np.allclose(again.to_numpy(), emb.loc[two].to_numpy(), atol=1e-3)
