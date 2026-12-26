"""Regression cases for class-aware Euclidean neighbor search."""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from sklearn.neighbors import KNeighborsClassifier


@pytest.mark.parametrize("n_features", [1, 8, 9, 33])
@pytest.mark.parametrize("k", [1, 5, 19, 101])
def test_slot_neighbors(n_features, k):
    rng = np.random.RandomState(0)
    X = rng.normal(size=(101, n_features))
    y = rng.randint(0, 4, size=len(X))
    queries = rng.normal(size=(12, n_features))
    model = KNeighborsClassifier(n_neighbors=k, algorithm="slot").fit(X, y)

    distances = np.linalg.norm(queries[:, None] - X, axis=-1)
    expected = np.argsort(distances, axis=1, kind="stable")[:, :k]
    dist, ind = model.kneighbors(queries)
    assert_array_equal(ind, expected)
    assert_allclose(dist, np.take_along_axis(distances, expected, axis=1))
    votes = np.array([np.bincount(y[row], minlength=4) for row in expected])
    assert_array_equal(model.predict(queries), votes.argmax(axis=1))
    assert_allclose(model.predict_proba(queries), votes / k)


def test_slot_ties_across_boxes():
    # Every box has the same bound. Packing by label changes the row order.
    X = np.zeros((50, 9))
    y = np.arange(len(X)) % 2
    model = KNeighborsClassifier(n_neighbors=5, algorithm="slot").fit(X, y)
    assert_array_equal(
        model.kneighbors(X[:1], return_distance=False), [[0, 1, 2, 3, 4]]
    )
    assert_array_equal(model.predict(X[:1]), [0])


def test_slot_leave_one_out():
    X = np.array([[0.0], [1.0], [4.0], [6.0]])
    model = KNeighborsClassifier(n_neighbors=1, algorithm="slot").fit(X, [1, 0, 1, 0])
    assert_array_equal(model.kneighbors(return_distance=False).ravel(), [1, 0, 3, 2])


def test_slot_rejects_non_euclidean_metric():
    with pytest.raises(ValueError, match="Euclidean"):
        KNeighborsClassifier(algorithm="slot", p=1).fit([[1], [2]], [0, 1])


def test_slot_rejects_weighted_euclidean_metric():
    with pytest.raises(ValueError, match="Euclidean"):
        KNeighborsClassifier(algorithm="slot", metric_params={"w": [1, 2]}).fit(
            [[0, 0], [1, 1]], [0, 1]
        )


def test_slot_rejects_multioutput_target():
    with pytest.raises(ValueError, match="single target"):
        KNeighborsClassifier(algorithm="slot").fit(
            [[0], [1], [2]], [[0, 1], [1, 0], [0, 1]]
        )


@pytest.mark.parametrize("X", [np.zeros((20, 3)), np.full((20, 3), 7.0)])
def test_slot_constant_data(X):
    y = np.arange(len(X)) % 2
    model = KNeighborsClassifier(n_neighbors=5, algorithm="slot").fit(X, y)
    assert_array_equal(
        model.kneighbors(X[:2], return_distance=False), [[0, 1, 2, 3, 4]] * 2
    )
    assert_array_equal(model.predict(X[:2]), [0, 0])


def test_slot_single_sample_class_and_metric_aliases():
    X = np.array([[0.0, 0.0], [1.0, 2.0], [3.0, 1.0]])
    y = np.array([2, 0, 1])
    for metric in ("euclidean", "l2"):
        model = KNeighborsClassifier(
            n_neighbors=1, algorithm="slot", metric=metric
        ).fit(X, y)
        assert_array_equal(model.kneighbors(X[:1], return_distance=False), [[0]])
        assert_array_equal(model.predict(X[:1]), [2])
