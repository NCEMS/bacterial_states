"""The weight of a call in distances: a factor on its block in the embedding (`train --block-scale`, hparams.block_scale)."""
import json

import numpy as np
import pytest

from ecoli_atlas.artifacts import ModelBundle, save_bundle
from ecoli_atlas.config import HParams, TrainConfig
from ecoli_atlas.data import build_training, load_tables
from ecoli_atlas.features import FeatureSet, read_feature_table
from ecoli_atlas.labels import head_labels, is_reference
from ecoli_atlas.splits import make_splits
from ecoli_atlas.train import encode, fit


def test_the_factor_scales_the_block_and_nothing_else_of_the_calls(atlas_files, tmp_path):
    tables = load_tables(atlas_files["counts"], atlas_files["metadata"], atlas_files["qc"])
    fs = FeatureSet.from_table(read_feature_table(atlas_files["features"]))
    out = {}
    for name, scale in (("plain", {}), ("scaled", {"phase": 3.0})):
        hp = HParams(enc_width=32, dec_width=32, block_width=16, res_dim=4, block_dims={"phase": 2, "medium": 1, "lab_strain": 1}, block_scale=scale)
        cfg = TrainConfig(seed=5, test_frac=0.2, n_candidates=50, epochs=2, block_epochs=5, batch=40, hparams=hp)
        splits = make_splits(tables.meta["GSE"], head_labels(tables.meta), is_reference(tables.meta), cfg)
        data = build_training(tables, fs, cfg, splits)
        model, _ = fit(data, cfg, "cpu")
        out[name] = (encode(model, data.X, data.C, "cpu"), model, data, cfg)
    a, b = out["plain"][0], out["scaled"][0]
    assert np.allclose(b["z"][:, :2], 3.0 * a["z"][:, :2], atol=1e-4)            # the two phase columns, three times as large
    assert np.allclose(b["z"][:, 2:4], a["z"][:, 2:4], atol=1e-5)                # medium and lab strain as they were
    for h in ("phase", "medium", "lab_strain"):
        assert np.allclose(a["probs"][h], b["probs"][h], atol=1e-6)              # the calls do not change
    # the factor is applied to the written embedding only: the residual block and the decoded counts are those of the fit without it
    assert np.allclose(b["z"][:, 4:], a["z"][:, 4:], atol=1e-4)
    import torch
    dec = lambda o: o[1].decode(torch.tensor(o[0]["z"]), o[2].C).detach().numpy()
    assert np.allclose(dec(out["plain"]), dec(out["scaled"]), atol=1e-3)
    _, model, data, cfg = out["scaled"]
    save_bundle(tmp_path / "b", model, data, cfg, "cpu", 5)
    blocks = json.loads((tmp_path / "b" / "manifest.json").read_text())["embedding_blocks"]
    assert blocks[0] == {"block": "phase", "start": 0, "end": 2, "scale": 3.0} and "scale" not in blocks[1]
    again = encode(ModelBundle.load(tmp_path / "b").model, data.X, data.C, "cpu")["z"]      # the factor comes back with the bundle
    assert np.allclose(again, b["z"], atol=1e-5)


def test_the_option_is_checked():
    assert HParams().block_scale == {"phase": 3.0, "medium": 3.0, "lab_strain": 3.0}                # the defaults; calls not named keep theirs
    assert HParams().with_block_scale("phase=4, lab_strain=2").block_scale == {"phase": 4.0, "medium": 3.0, "lab_strain": 2.0}
    old = HParams.from_manifest({"res_dim": 24})                    # a bundle made before the factors and the shared dispersion
    assert old.block_scale == {} and old.dispersion == "gene" and HParams().dispersion == "shared"
    assert old.block_scale_trained and not HParams().block_scale_trained   # earlier bundles: the factors were part of the fit
    assert HParams(block_dims={"phase": 2, "medium": 1, "lab_strain": 3}, block_scale={"lab_strain": 2}).block_scale_vector() == [1.0, 1.0, 1.0, 2.0, 2.0, 2.0]
    for bad in ("residual=2", "phase=0", "phase=x"):
        with pytest.raises(ValueError):
            HParams().with_block_scale(bad)

