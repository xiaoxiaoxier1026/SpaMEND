"""Checks against explicit Euclidean neighbors, without fitting a model."""
import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import cdist
import spamend as sm


def pair():
    ref = ad.AnnData(np.ones((4, 2)))
    ref.obs_names = ["a", "b", "c", "d"]
    query = ad.AnnData(np.ones((2, 2)))
    query.obs_names = ["X2", "X1"]
    ref.obsm["X_spamend"] = np.array([[0.], [1.], [5.], [10.]])
    query.obsm["X_spamend"] = np.array([[1.4], [8.]])
    return ref, query


def test_multiple_columns_and_row_order():
    ref, query = pair()
    values = pd.DataFrame({"A": [0., 2., 3., 1.], "B": [1., 6., 9., 3.]},
                          index=ref.obs_names)
    pred = sm.map_values(ref, query, values.iloc[::-1], k=2)
    distances = cdist(query.obsm["X_spamend"], ref.obsm["X_spamend"])
    expected = values.to_numpy()[distances.argsort(axis=1)[:, :2]].mean(axis=1)
    np.testing.assert_allclose(pred.to_numpy(), expected)
    assert pred.index.equals(query.obs_names) and pred.columns.equals(values.columns)


def test_only_eligible_references_used():
    ref, query = pair()
    query.obs["score"] = 5000
    values = pd.Series([0., np.nan, 10.], index=["a", "b", "d"], name="score")
    pred = sm.map_values(ref, query, values, k=1)
    np.testing.assert_allclose(pred.score, [0., 10.])
    assert (query.obs.score == 5000).all()
    with pytest.raises(ValueError, match="complete reference"):
        sm.map_values(ref, query, values, k=3)


@pytest.mark.parametrize("idx", [["a", "a"], ["a", "unmatched"]])
def test_ambiguous_alignment_rejected(idx):
    ref, query = pair()
    with pytest.raises(ValueError):
        sm.map_values(ref, query, pd.Series([1., 2.], index=idx), k=1)


def test_changed_representation():
    ref, query = pair()
    ref.obsm["joint"] = ref.obsm["X_spamend"][::-1].copy()
    query.obsm["joint"] = query.obsm["X_spamend"].copy()
    scores = pd.Series([0., 4., 9., 15.], index=ref.obs_names)
    pred = sm.map_values(ref, query, scores, use_rep="joint", k=1)
    np.testing.assert_allclose(pred["value"], [9., 0.])
