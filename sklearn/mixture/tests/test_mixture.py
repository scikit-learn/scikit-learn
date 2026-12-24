# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np
import pytest

from sklearn.base import clone
from sklearn.exceptions import ConvergenceWarning
from sklearn.mixture import BayesianGaussianMixture, GaussianMixture


@pytest.mark.parametrize("estimator", [GaussianMixture(), BayesianGaussianMixture()])
def test_gaussian_mixture_n_iter(estimator):
    # check that n_iter is the number of iteration performed.
    estimator = clone(estimator)  # Avoid side effects from shared instances
    rng = np.random.RandomState(0)
    X = rng.rand(10, 5)
    max_iter = 1
    estimator.set_params(max_iter=max_iter)
    with pytest.warns(ConvergenceWarning, match="did not converge"):
        estimator.fit(X)
    assert estimator.n_iter_ == max_iter


@pytest.mark.parametrize("estimator", [GaussianMixture(), BayesianGaussianMixture()])
def test_mixture_n_components_greater_than_n_samples_error(estimator):
    """Check error when n_components <= n_samples"""
    estimator = clone(estimator)  # Avoid side effects from shared instances
    rng = np.random.RandomState(0)
    X = rng.rand(10, 5)
    estimator.set_params(n_components=12)

    msg = "Expected n_samples >= n_components"
    with pytest.raises(ValueError, match=msg):
        estimator.fit(X)


@pytest.mark.parametrize("estimator", [GaussianMixture(), BayesianGaussianMixture()])
@pytest.mark.parametrize("covariance_type", ["full", "tied", "diag", "spherical"])
def test_mixture_integer_input_inference(estimator, covariance_type):
    """Check that inference on integer X matches inference on the same X as float.

    Non-regression test: integer X was not converted to float in inference methods,
    so the "full" log-probabilities were truncated to integers.
    """
    rng = np.random.RandomState(0)
    X = np.r_[rng.randint(0, 8, (40, 2)), rng.randint(5, 14, (40, 2))]
    estimator = clone(estimator).set_params(
        n_components=2, covariance_type=covariance_type, random_state=0
    )
    estimator.fit(X)
    X_float = X.astype(np.float64)

    np.testing.assert_allclose(
        estimator.score_samples(X), estimator.score_samples(X_float)
    )
    np.testing.assert_allclose(
        estimator.predict_proba(X), estimator.predict_proba(X_float)
    )
    np.testing.assert_array_equal(estimator.predict(X), estimator.predict(X_float))
