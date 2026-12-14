import numpy as np

from ecoli_atlas.drivers import by_study_columns


def test_by_study_columns_tell_shared_from_one_study():
    """`shared` is the weakest study's value where all agree in sign and 0 elsewhere; `top_study_share` is 1 for a row
    that one study has alone."""
    per_study = np.array([[1.0, 2.0, -1.0, 0.0],
                          [3.0, -1.0, -2.0, 0.0],
                          [2.0, 1.0, -3.0, 4.0]])
    log2fc = np.array([[1.0, 1, -1, 1], [1, -1, -1, 1], [1, 1, -1, -1]])
    c = by_study_columns(per_study, ["a", "b", "c"], log2fc)
    assert c["shared"].tolist() == [1.0, 0.0, -1.0, 0.0]
    assert c["shared_rank"][[0, 2]].tolist() == [1.0, 2.0] and np.isnan(c["shared_rank"][[1, 3]]).all()
    assert c["top_study"].tolist() == ["b", "a", "c", "c"] and c["top_study_share"][3] == 1.0
    assert c["studies_same_change"].tolist() == [3, 2, 3, 2]
    assert c["attribution_b"].tolist() == [3.0, -1.0, -2.0, 0.0] and c["log2fc_c"].tolist() == [1.0, 1.0, -1.0, -1.0]
