# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import itertools
import warnings
from functools import partial

import numpy as np
import pytest
import scipy
from scipy import linalg
from scipy.optimize import minimize, root
from scipy.optimize._linesearch import LineSearchWarning

from sklearn import config_context
from sklearn._loss import HalfBinomialLoss, HalfPoissonLoss, HalfTweedieLoss
from sklearn._loss.link import IdentityLink, LogLink
from sklearn.base import clone
from sklearn.datasets import make_low_rank_matrix, make_regression
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import (
    GammaRegressor,
    PoissonRegressor,
    Ridge,
    TweedieRegressor,
)
from sklearn.linear_model._glm import _GeneralizedLinearRegressor
from sklearn.linear_model._glm._newton_solver import (
    NewtonCDGramSolver,
    NewtonCholeskySolver,
)
from sklearn.linear_model._linear_loss import LinearModelLoss
from sklearn.metrics import d2_tweedie_score, mean_poisson_deviance
from sklearn.model_selection import train_test_split
from sklearn.utils._array_api import (
    _atol_for_type,
    array_device,
    move_to,
    yield_namespace_device_dtype_combinations,
)
from sklearn.utils._testing import (
    _array_api_for_tests,
    assert_allclose,
    ignore_warnings,
)

SOLVERS = ["lbfgs", "newton-cd", "newton-cd-gram", "newton-cg", "newton-cholesky"]


class BinomialRegressor(_GeneralizedLinearRegressor):
    def _get_loss(self, xp=None, device=None):
        return HalfBinomialLoss()


def _special_minimize(fun, grad, x, tol_NM, tol):
    # Find good starting point by Nelder-Mead
    res_NM = minimize(
        fun, x, method="Nelder-Mead", options={"xatol": tol_NM, "fatol": tol_NM}
    )
    # Now refine via root finding on the gradient of the function, which is
    # more precise than minimizing the function itself.
    res = root(
        grad,
        res_NM.x,
        method="lm",
        options={"ftol": tol, "xtol": tol, "gtol": tol},
    )
    return res.x


@pytest.fixture(scope="module")
def regression_data():
    X, y = make_regression(
        n_samples=107, n_features=10, n_informative=80, noise=0.5, random_state=2
    )
    return X, y


@pytest.fixture(
    params=itertools.product(
        ["long", "wide"],
        [
            BinomialRegressor(),
            PoissonRegressor(),
            GammaRegressor(),
            # TweedieRegressor(power=3.0),  # too difficult
            # TweedieRegressor(power=0, link="log"),  # too difficult
            TweedieRegressor(power=1.5),
        ],
    ),
    ids=lambda param: f"{param[0]}-{param[1]}",
)
def glm_dataset(global_random_seed, request):
    """Dataset with GLM solutions, well conditioned X.

    This is inspired by ols_ridge_dataset in test_ridge.py.

    The construction is based on the SVD decomposition of X = U S V'.

    Parameters
    ----------
    type : {"long", "wide"}
        If "long", then n_samples > n_features.
        If "wide", then n_features > n_samples.
    model : a GLM model

    For "wide", we return the minimum norm solution:

        min ||w||_2 subject to w = argmin deviance(X, y, w)

    Note that the deviance is always minimized if y = inverse_link(X w) is possible to
    achieve, which it is in the wide data case. Therefore, we can construct the
    solution with minimum norm like (wide) OLS:

        min ||w||_2 subject to link(y) = raw_prediction = X w

    If an intercept is fitted, it is not part of the norm, see
    coef_unpenalized_with_intercept.

    Returns
    -------
    model : GLM model
    X : ndarray
        Last column of 1, i.e. intercept.
        Note that the unpenalized solution without intercept, coef_unpenalized, belongs
        to the full X. All other solutions belong to X[:, :-1].
    y : ndarray
    coef_unpenalized : ndarray
        Minimum norm solutions, i.e. min sum(loss(w)) (with minimum ||w||_2 in
        case of ambiguity)
        Last coefficient belongs to the last column of X, i.e. the intercept column is
        treated as an ordinary feature and is part of the norm ||w||_2.
        To be used with the full X and fit_intercept=False.
    coef_unpenalized_with_intercept : ndarray
        Same as coef_unpenalized, but the minimum norm excludes the intercept, i.e.
        min ||w[:-1]||_2.
        Last coefficient is intercept.
        To be used with X[:, :-1] and fit_intercept=True.
    coef_penalized_with_intercept : ndarray
        GLM solution with alpha=l2_reg_strength=1, i.e.
        min 1/n * sum(loss) + 1/2 * ||w[:-1]||_2^2.
        Last coefficient is intercept.
        To be used with X[:, :-1] and fit_intercept=True.
    coef_penalized_without_intercept : ndarray
        Same as coef_penalized_with_intercept, but without intercept. It has one
        element less.
        To be used with X[:, :-1] and fit_intercept=False.
    l2_reg_strength : float
        Always equal 1.
    """
    data_type, model = request.param
    # Make larger dim more than double as big as the smaller one.
    # This helps when constructing singular matrices like (X, X).
    if data_type == "long":
        n_samples, n_features = 12, 4
    else:
        n_samples, n_features = 4, 12
    k = min(n_samples, n_features)
    rng = np.random.RandomState(global_random_seed)
    X = make_low_rank_matrix(
        n_samples=n_samples,
        n_features=n_features,
        effective_rank=k,
        tail_strength=0.1,
        random_state=rng,
    )
    X[:, -1] = 1  # last columns acts as intercept
    U, s, Vt = linalg.svd(X, full_matrices=False)
    assert np.all(s > 1e-3)  # to be sure
    assert np.max(s) / np.min(s) < 100  # condition number of X

    if data_type == "long":
        coef_unpenalized = rng.uniform(low=1, high=3, size=n_features)
        coef_unpenalized *= rng.choice([-1, 1], size=n_features)
        raw_prediction = X @ coef_unpenalized
        # The solution is unique.
        coef_unpenalized_with_intercept = coef_unpenalized
    else:
        raw_prediction = rng.uniform(low=-3, high=3, size=n_samples)
        # minimum norm solution min ||w||_2 such that raw_prediction = X w:
        # w = X'(XX')^-1 raw_prediction = V s^-1 U' raw_prediction
        coef_unpenalized = Vt.T @ np.diag(1 / s) @ U.T @ raw_prediction
        # Excluding the intercept b from the norm:
        #   min ||w||_2 such that raw_prediction = X[:, :-1] w + b
        # This is the minimum norm solution of the centered problem. As centering
        # reduces the rank by one, we need to cut off the tiny singular value.
        X_mean = X[:, :-1].mean(axis=0)
        raw_mean = raw_prediction.mean()
        Xc = X[:, :-1] - X_mean
        w = np.linalg.lstsq(Xc, raw_prediction - raw_mean, rcond=1e-10)[0]
        coef_unpenalized_with_intercept = np.r_[w, raw_mean - X_mean @ w]

    linear_loss = LinearModelLoss(base_loss=model._get_loss(), fit_intercept=True)
    sw = np.full(shape=n_samples, fill_value=1 / n_samples)
    y = linear_loss.base_loss.link.inverse(raw_prediction)

    # Add penalty 1/2 * l2_reg_strength * ||coef||_2^2 for l2_reg_strength=1 and solve
    # with optimizer. Note that the problem is well conditioned such that we get
    # accurate results.
    l2_reg_strength = 1
    fun = partial(
        linear_loss.loss,
        X=X[:, :-1],
        y=y,
        sample_weight=sw,
        l2_reg_strength=l2_reg_strength,
    )
    grad = partial(
        linear_loss.gradient,
        X=X[:, :-1],
        y=y,
        sample_weight=sw,
        l2_reg_strength=l2_reg_strength,
    )
    coef_penalized_with_intercept = _special_minimize(
        fun, grad, coef_unpenalized_with_intercept, tol_NM=1e-6, tol=1e-14
    )

    linear_loss = LinearModelLoss(base_loss=model._get_loss(), fit_intercept=False)
    fun = partial(
        linear_loss.loss,
        X=X[:, :-1],
        y=y,
        sample_weight=sw,
        l2_reg_strength=l2_reg_strength,
    )
    grad = partial(
        linear_loss.gradient,
        X=X[:, :-1],
        y=y,
        sample_weight=sw,
        l2_reg_strength=l2_reg_strength,
    )
    coef_penalized_without_intercept = _special_minimize(
        fun, grad, coef_unpenalized[:-1], tol_NM=1e-6, tol=1e-14
    )

    # Adding a penalty should decrease the norm of the non-intercept parameters:
    assert np.linalg.norm(coef_penalized_with_intercept[:-1]) < np.linalg.norm(
        coef_unpenalized_with_intercept[:-1]
    )

    return (
        model,
        X,
        y,
        coef_unpenalized,
        coef_unpenalized_with_intercept,
        coef_penalized_with_intercept,
        coef_penalized_without_intercept,
        l2_reg_strength,
    )


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [False, True])
def test_glm_regression(solver, fit_intercept, glm_dataset):
    """Test that GLM converges for all solvers to correct solution.

    We work with a simple constructed data set with known solution.
    """
    model, X, y, _, _, coef_with_intercept, coef_without_intercept, alpha = glm_dataset
    params = dict(
        alpha=alpha,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-12,
        max_iter=1000,
    )

    model = clone(model).set_params(**params)
    X = X[:, :-1]  # remove intercept
    if fit_intercept:
        coef = coef_with_intercept
        intercept = coef[-1]
        coef = coef[:-1]
    else:
        coef = coef_without_intercept
        intercept = 0

    model.fit(X, y)

    if solver == "lbfgs":
        rtol = 5e-5
    elif solver == "newton-cg":
        rtol = 5e-8
    else:
        rtol = 1e-9
    assert model.intercept_ == pytest.approx(intercept, rel=rtol)
    assert_allclose(model.coef_, coef, rtol=rtol)

    # Same with sample_weight.
    model = (
        clone(model).set_params(**params).fit(X, y, sample_weight=np.ones(X.shape[0]))
    )
    assert model.intercept_ == pytest.approx(intercept, rel=rtol)
    assert_allclose(model.coef_, coef, rtol=rtol)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
def test_glm_regression_hstacked_X(solver, fit_intercept, glm_dataset):
    """Test that GLM converges for all solvers to correct solution on hstacked data.

    We work with a simple constructed data set with known solution.
    Fit on [X] with alpha is the same as fit on [X, X]/2 with alpha/2.
    For long X, [X, X] is still a long but singular matrix.
    """
    model, X, y, _, _, coef_with_intercept, coef_without_intercept, alpha = glm_dataset
    n_samples, n_features = X.shape
    params = dict(
        alpha=alpha / 2,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-12,
        max_iter=1000,
    )

    model = clone(model).set_params(**params)
    X = X[:, :-1]  # remove intercept
    X = 0.5 * np.concatenate((X, X), axis=1)
    assert np.linalg.matrix_rank(X) <= min(n_samples, n_features - 1)
    if fit_intercept:
        coef = coef_with_intercept
        intercept = coef[-1]
        coef = coef[:-1]
    else:
        coef = coef_without_intercept
        intercept = 0

    with warnings.catch_warnings():
        if solver == "newton-cg":
            warnings.filterwarnings("ignore", category=LineSearchWarning)
            warnings.filterwarnings("ignore", category=UserWarning)  # from line search
        # XXX: Investigate if the ConvergenceWarning that can appear in some
        # cases should be considered a bug or not. In the mean time we don't
        # fail when the assertions below pass irrespective of the presence of
        # the warning.
        if solver == "lbfgs":
            warnings.simplefilter("ignore", ConvergenceWarning)
        model.fit(X, y)

    if solver == "lbfgs":
        rtol = 2e-4
    elif solver == "newton-cg":
        rtol = 1e-7
    else:
        rtol = 5e-9
    assert model.intercept_ == pytest.approx(intercept, rel=rtol)
    assert_allclose(model.coef_, np.r_[coef, coef], rtol=rtol)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
def test_glm_regression_vstacked_X(solver, fit_intercept, glm_dataset):
    """Test that GLM converges for all solvers to correct solution on vstacked data.

    We work with a simple constructed data set with known solution.
    Fit on [X] with alpha is the same as fit on [X], [y]
                                                [X], [y] with 1 * alpha.
    It is the same alpha as the average loss stays the same.
    For wide X, [X', X'] is a singular matrix.
    """
    model, X, y, _, _, coef_with_intercept, coef_without_intercept, alpha = glm_dataset
    n_samples, n_features = X.shape
    params = dict(
        alpha=alpha,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-12,
        max_iter=1000,
    )

    model = clone(model).set_params(**params)
    X = X[:, :-1]  # remove intercept
    X = np.concatenate((X, X), axis=0)
    assert np.linalg.matrix_rank(X) <= min(n_samples, n_features)
    y = np.r_[y, y]
    if fit_intercept:
        coef = coef_with_intercept
        intercept = coef[-1]
        coef = coef[:-1]
    else:
        coef = coef_without_intercept
        intercept = 0

    with warnings.catch_warnings():
        if solver == "newton-cg":
            warnings.filterwarnings("ignore", category=LineSearchWarning)
            warnings.filterwarnings("ignore", category=UserWarning)  # from line search
        model.fit(X, y)

    if solver == "lbfgs":
        rtol = 3e-5
    elif solver == "newton-cg":
        rtol = 1e-7
    else:
        rtol = 5e-9
    assert model.intercept_ == pytest.approx(intercept, rel=rtol)
    assert_allclose(model.coef_, coef, rtol=rtol)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
def test_glm_regression_unpenalized(solver, fit_intercept, glm_dataset):
    """Test that unpenalized GLM converges for all solvers to correct solution.

    We work with a simple constructed data set with known solution.
    Note: This checks the minimum norm solution for wide X, i.e.
    n_samples < n_features:
        min ||w||_2 subject to w = argmin deviance(X, y, w)
    If fit_intercept=True, the intercept is not part of the norm ||w||_2.
    """
    model, X, y, coef, coef_with_intercept, _, _, _ = glm_dataset
    n_samples, n_features = X.shape
    alpha = 0  # unpenalized
    params = dict(
        alpha=alpha,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-12,
        max_iter=1000,
    )

    model = clone(model).set_params(**params)
    if fit_intercept:
        X = X[:, :-1]  # remove intercept
        intercept = coef_with_intercept[-1]
        coef = coef_with_intercept[:-1]
    else:
        intercept = 0

    with warnings.catch_warnings():
        if solver == "newton-cholesky" and n_samples < n_features:
            # The newton solvers should warn and automatically fallback to LBFGS
            # in this case. The model should still converge.
            warnings.filterwarnings("ignore", category=scipy.linalg.LinAlgWarning)
        if solver == "newton-cg" and n_samples < n_features:
            warnings.filterwarnings("ignore", category=LineSearchWarning)
            warnings.filterwarnings("ignore", category=UserWarning)  # from line search
        # XXX: Investigate if the ConvergenceWarning that can appear in some
        # cases should be considered a bug or not. In the mean time we don't
        # fail when the assertions below pass irrespective of the presence of
        # the warning.
        if solver == "lbfgs":
            warnings.filterwarnings("ignore", category=ConvergenceWarning)
        model.fit(X, y)

    # FIXME: `assert_allclose(model.coef_, coef)` should work for all cases but fails
    # for the wide/fat case with n_features > n_samples. Most current GLM solvers do
    # NOT return the minimum norm solution with fit_intercept=True.
    if n_samples > n_features:
        rtol = 5e-5 if solver == "lbfgs" else 1e-7
        assert model.intercept_ == pytest.approx(intercept)
        assert_allclose(model.coef_, coef, rtol=rtol)
    else:
        # As it is an underdetermined problem, prediction = y. The following shows that
        # we get a solution, i.e. a (non-unique) minimum of the objective function ...
        rtol = 5e-5
        assert_allclose(model.predict(X), y, rtol=rtol)

        # Note that the intercept is not part of the norm.
        norm_solution = np.linalg.norm(coef)
        norm_model = np.linalg.norm(model.coef_)
        if solver in ("newton-cd", "newton-cd-gram"):
            # XXX: This solver shows random behaviour. Sometimes it finds solutions
            # with norm_model <= norm_solution! So we check conditionally.
            if norm_model < (1 + 1e-12) * norm_solution:
                assert model.intercept_ == pytest.approx(intercept)
                assert_allclose(model.coef_, coef, rtol=rtol)
        elif solver in ("lbfgs", "newton-cg") and fit_intercept:
            # But it is not the minimum norm solution. Otherwise the norms would be
            # equal.
            pytest.xfail(
                reason="GLM solver does not provide the minimum norm solution."
            )
            assert norm_model <= (1 + 1e-12) * norm_solution

            # See https://github.com/scikit-learn/scikit-learn/issues/23670.
            # Note: Even adding a tiny penalty does not give the minimal norm solution.
            # XXX: We could have naively expected LBFGS to find the minimal norm
            # solution by adding a very small penalty. Even that fails for a reason we
            # do not properly understand at this point.
        else:
            # Here, we find the minimum norm solution.
            # newton-cholesky explicitly takes care to find it.
            # (Stochastic) Gradient Descent (https://doi.org/10.1137/0707027) as well
            # as Newton CG (https://doi.org/10.1137/0709016) are known to converge
            # to the minimal distance ||x - x0||_2 from the initial point x0 (subject
            # to y = prediction). Why LBFGS also converges to the minimum norm solution
            # is not known.
            assert norm_model == pytest.approx(norm_solution)
            assert model.intercept_ == pytest.approx(intercept, rel=rtol)
            assert_allclose(model.coef_, coef, rtol=rtol)


@pytest.mark.parametrize("container", [np.asarray, scipy.sparse.csr_matrix])
@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
def test_glm_regression_unpenalized_hstacked_X(
    container, solver, fit_intercept, glm_dataset
):
    """Test that unpenalized GLM converges for all solvers to correct solution.

    We work with a simple constructed data set with known solution.
    GLM fit on [X] is the same as fit on [X, X]/2.
    For long X, [X, X] is a singular matrix and we check against the minimum norm
    solution:
        min ||w||_2 subject to w = argmin deviance(X, y, w)
    If fit_intercept=True, the intercept is not part of the norm ||w||_2.
    """
    model, X, y, coef, coef_with_intercept, _, _, _ = glm_dataset
    n_samples, n_features = X.shape
    alpha = 0  # unpenalized
    params = dict(
        alpha=alpha,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-12,
        max_iter=1000,
    )

    model = clone(model).set_params(**params)
    if fit_intercept:
        X = X[:, :-1]  # remove intercept
        intercept = coef_with_intercept[-1]
        coef = coef_with_intercept[:-1]
        # Put one intercept term into the new X, the other one is the "fit_intercept".
        X = np.concatenate((0.5 * X, 0.5 * X, np.ones((n_samples, 1))), axis=1)
    else:
        intercept = 0
        X = 0.5 * np.concatenate((X, X), axis=1)
    assert np.linalg.matrix_rank(X) <= min(n_samples, n_features)
    X = container(X)

    if solver == "newton-cd" and fit_intercept and scipy.sparse.issparse(X):
        # FIXME: X has a constant column (all ones). After the implicit centering of
        # sparse coordinate descent, its squared norm is not always exactly zero, which
        # makes the inner solver fail for some random seeds, depending on the platform.
        pytest.xfail(
            reason=(
                "Sparse coordinate descent can fail on constant columns without "
                "penalty, see "
                "https://github.com/scikit-learn/scikit-learn/issues/35317."
            )
        )

    with warnings.catch_warnings():
        if solver == "newton-cholesky":
            # The newton solvers should warn and automatically fallback to LBFGS
            # in this case. The model should still converge.
            warnings.filterwarnings("ignore", category=scipy.linalg.LinAlgWarning)
        if solver == "newton-cg" and n_samples < n_features:
            warnings.filterwarnings("ignore", category=LineSearchWarning)
            warnings.filterwarnings("ignore", category=UserWarning)  # from line search
        # XXX: Investigate if the ConvergenceWarning that can appear in some
        # cases should be considered a bug or not. In the mean time we don't
        # fail when the assertions below pass irrespective of the presence of
        # the warning.
        if solver == "lbfgs":
            warnings.filterwarnings("ignore", category=ConvergenceWarning)
        model.fit(X, y)

    # Note that model.intercept_ is not part of the norm, but the coefficient of the
    # constant column of X is. The latter is zero for the minimum norm solution.
    norm_solution = np.linalg.norm(np.r_[coef, coef])
    norm_model = np.linalg.norm(model.coef_)
    if fit_intercept:
        model_coef = model.coef_[:-1]  # remove the constant column
    else:
        model_coef = model.coef_

    if solver == "newton-cholesky":
        tol_norm = 1e-10
    elif solver == "lbfgs":
        tol_norm = 1e-6
    else:
        tol_norm = 1e-7

    if n_samples > n_features:  # long
        rtol = 1e-4
        if solver in ("newton-cd", "newton-cd-gram"):
            # This solver finds a solution, but a different linear combination.
            p = coef.shape[0]
            assert_allclose(model_coef[:p] + model_coef[p:], 2 * coef, rtol=rtol)
        else:
            assert_allclose(model_coef, np.r_[coef, coef], rtol=rtol)

        if fit_intercept:
            # As the intercept is not part of the norm, the minimum norm solution has
            # model.coef_[-1] == 0 and model.intercept_ == intercept.
            # (If the intercept were part of the norm, we would have
            # model.intercept_ == model.coef_[-1] == 0.5 * intercept.)
            if solver == "newton-cholesky":
                assert model.coef_[-1] == pytest.approx(0, abs=1e-10)
                assert model.intercept_ == pytest.approx(intercept)
                assert norm_model == pytest.approx(norm_solution, rel=tol_norm)
            else:
                # Some solvers don't find the min norm solution. So we check that we
                # have at least: model_intercept + model.coef_[-1] == intercept.
                assert model.intercept_ + model.coef_[-1] == pytest.approx(intercept)
                pytest.xfail(
                    reason="GLM solver does not provide the minimum norm solution."
                )
                assert norm_model == pytest.approx(norm_solution, rel=tol_norm)
        else:
            if solver in ("newton-cd", "newton-cd-gram"):
                pytest.xfail(
                    reason="GLM solver does not provide the minimum norm solution."
                )
            assert norm_model == pytest.approx(norm_solution, rel=tol_norm)
    else:  # wide
        # As it is an underdetermined problem, prediction = y. The following shows that
        # we get a solution, i.e. a (non-unique) minimum of the objective function ...
        rtol = 1e-6 if solver == "lbfgs" else 5e-6
        assert_allclose(model.predict(X), y, rtol=rtol)

        if (solver in ("lbfgs", "newton-cg") and fit_intercept) or solver in (
            "newton-cd",
            "newton-cd-gram",
        ):
            # Same as in test_glm_regression_unpenalized.
            # But it is not the minimum norm solution. Otherwise the norms would be
            # equal.
            pytest.xfail(
                reason="GLM solver does not provide the minimum norm solution."
            )
            assert norm_model == pytest.approx(norm_solution, rel=tol_norm)
        else:
            # Here, we find the minimum norm solution.
            assert norm_model == pytest.approx(norm_solution, rel=tol_norm)
            if fit_intercept:
                assert model.coef_[-1] == pytest.approx(0, abs=1e-10)
                assert model.intercept_ == pytest.approx(intercept, rel=5e-6)
            rtol = 1e-5 if solver == "newton-cholesky" else 1e-4
            assert_allclose(model_coef, np.r_[coef, coef], rtol=rtol)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
def test_glm_regression_unpenalized_vstacked_X(solver, fit_intercept, glm_dataset):
    """Test that unpenalized GLM converges for all solvers to correct solution.

    We work with a simple constructed data set with known solution.
    GLM fit on [X] is the same as fit on [X], [y]
                                         [X], [y].
    For wide X, [X', X'] is a singular matrix and we check against the minimum norm
    solution:
        min ||w||_2 subject to w = argmin deviance(X, y, w)
    If fit_intercept=True, the intercept is not part of the norm ||w||_2.
    """
    model, X, y, coef, coef_with_intercept, _, _, _ = glm_dataset
    n_samples, n_features = X.shape
    alpha = 0  # unpenalized
    params = dict(
        alpha=alpha,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-12,
        max_iter=1000,
    )
    cd_or_cg_solver = ["newton-cd", "newton-cd-gram", "newton-cg"]

    model = clone(model).set_params(**params)
    if fit_intercept:
        X = X[:, :-1]  # remove intercept
        intercept = coef_with_intercept[-1]
        coef = coef_with_intercept[:-1]
    else:
        intercept = 0
    X = np.concatenate((X, X), axis=0)
    assert np.linalg.matrix_rank(X) <= min(n_samples, n_features)
    y = np.r_[y, y]

    with warnings.catch_warnings():
        if solver == "newton-cholesky" and n_samples < n_features:
            # The newton solvers should warn and automatically fallback to LBFGS
            # in this case. The model should still converge.
            warnings.filterwarnings("ignore", category=scipy.linalg.LinAlgWarning)
        if solver == "newton-cg" and n_samples < n_features:
            warnings.filterwarnings("ignore", category=LineSearchWarning)
            warnings.filterwarnings("ignore", category=UserWarning)  # from line search
        # XXX: Investigate if the ConvergenceWarning that can appear in some
        # cases should be considered a bug or not. In the mean time we don't
        # fail when the assertions below pass irrespective of the presence of
        # the warning.
        if solver == "lbfgs":
            warnings.filterwarnings("ignore", category=ConvergenceWarning)
        model.fit(X, y)

    if n_samples > n_features:
        rtol = 5e-5 if solver == "lbfgs" else 1e-6
        assert model.intercept_ == pytest.approx(intercept)
        assert_allclose(model.coef_, coef, rtol=rtol)
    else:
        # As it is an underdetermined problem, prediction = y. The following shows that
        # we get a solution, i.e. a (non-unique) minimum of the objective function ...
        # rtol = 1e-6 if solver == "lbfgs" else 5e-6
        rtol = 5e-6 if solver == "newton-cg" else 1e-6
        assert_allclose(model.predict(X), y, rtol=rtol)

        # Note that the intercept is not part of the norm.
        norm_solution = np.linalg.norm(coef)
        norm_model = np.linalg.norm(model.coef_)
        if solver in ("newton-cd", "newton-cd-gram"):
            # XXX: This solver shows random behaviour. Sometimes it finds solutions
            # with norm_model <= norm_solution! So we check conditionally.
            if not (norm_model > (1 + 1e-12) * norm_solution):
                assert model.intercept_ == pytest.approx(intercept)
                assert_allclose(model.coef_, coef, rtol=1e-4)
        elif solver in ("lbfgs", "newton-cg") and fit_intercept:
            # Same as in test_glm_regression_unpenalized.
            # But it is not the minimum norm solution. Otherwise the norms would be
            # equal.
            pytest.xfail(
                reason="GLM solver does not provide the minimum norm solution."
            )
            assert norm_model == pytest.approx(norm_solution, rel=1e-7)
        else:
            # Here, we find the minimum norm solution.
            assert norm_model == pytest.approx(norm_solution)
            if solver == "newton-cholesky":
                rtol = 1e-6
            elif solver in cd_or_cg_solver:
                rtol = 1e-5
            else:
                rtol = 1e-4
            assert model.intercept_ == pytest.approx(intercept, rel=rtol)
            assert_allclose(model.coef_, coef, rtol=rtol)


@pytest.mark.parametrize("container", [np.asarray, scipy.sparse.csr_matrix])
@pytest.mark.parametrize("scale", [1, 1000])
def test_newton_cholesky_unpenalized_one_hot(container, scale, global_random_seed):
    """Test minimum norm solution on full one-hot encoded X, collinear with intercept.

    For the log link, the predictions are the averages of y per category. As the
    intercept is not part of the norm, the minimum norm solution is
        intercept = mean(log(y_avg)) and coef = log(y_avg) - intercept.
    In particular, rescaling y only changes the intercept, and the solution is the limit
    of the penalized solution for alpha -> 0.
    """
    rng = np.random.RandomState(global_random_seed)
    categories = rng.randint(0, 3, size=1000)
    X = container(np.eye(3)[categories])
    y = scale * rng.poisson(np.exp(np.array([0.0, 0.5, 1.0])[categories]))
    log_y_avg = np.log([np.mean(y[categories == k]) for k in range(3)])
    intercept = np.mean(log_y_avg)
    coef = log_y_avg - intercept

    params = dict(solver="newton-cholesky", tol=1e-10)
    # Tiny penalty. The loss is proportional to scale, so alpha needs to be, too.
    model = PoissonRegressor(alpha=1e-6 * scale, **params).fit(X, y)
    assert_allclose(model.coef_, coef, rtol=1e-5, atol=1e-5)
    assert model.intercept_ == pytest.approx(intercept, rel=1e-5)

    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter("always")
        model = PoissonRegressor(alpha=0, **params).fit(X, y)
    # This holds for every solution.
    assert_allclose(model.coef_ + model.intercept_, log_y_avg, atol=1e-7)

    if not any(issubclass(r.category, scipy.linalg.LinAlgWarning) for r in record):
        # The solver only searches for the minimum norm solution if the singular Hessian
        # was detected, which depends on the BLAS/LAPACK implementation.
        pytest.xfail(reason="Singular Hessian was not detected.")
    assert_allclose(model.coef_, coef, atol=1e-7)
    assert model.intercept_ == pytest.approx(intercept)


def test_sample_weights_validation():
    """Test the raised errors in the validation of sample_weight."""
    # scalar value but not positive
    X = [[1]]
    y = [1]
    weights = 0
    glm = _GeneralizedLinearRegressor()

    # Positive weights are accepted
    glm.fit(X, y, sample_weight=1)

    # 2d array
    weights = [[0]]
    with pytest.raises(ValueError, match="must be 1D array or scalar"):
        glm.fit(X, y, weights)

    # 1d but wrong length
    weights = [1, 0]
    msg = r"sample_weight.shape == \(2,\), expected \(1,\)!"
    with pytest.raises(ValueError, match=msg):
        glm.fit(X, y, weights)


@pytest.mark.parametrize(
    "glm",
    [
        TweedieRegressor(power=3),
        PoissonRegressor(),
        GammaRegressor(),
        TweedieRegressor(power=1.5),
    ],
)
def test_glm_wrong_y_range(glm):
    """
    Test that fitting a GLM model raises a ValueError when `y` contains
    values outside the valid range for the given distribution.

    Generalized Linear Models (GLMs) with certain distributions, such as
    Poisson, Gamma, and Tweedie (with power > 1), require `y` to be
    non-negative. This test ensures that passing a `y` array containing
    negative values triggers the expected ValueError with the correct message.
    """
    glm = clone(glm)
    y = np.array([-1, 2])
    X = np.array([[1], [1]])
    msg = r"Some value\(s\) of y are out of the valid range of the loss"
    with pytest.raises(ValueError, match=msg):
        glm.fit(X, y)


@pytest.mark.parametrize("GLM", (TweedieRegressor, PoissonRegressor, GammaRegressor))
@pytest.mark.parametrize("solver", ("lbfgs", "newton-cg", "newton-cholesky"))
def test_glm_l1_ratio_solver_raises(GLM, solver):
    """Test that GLM raises if solver does not support l1_ratio > 0."""
    X = np.array([[1, 1, 1, 1, 1], [0, 1, 2, 3, 4]]).T
    y = np.linspace(1, 5, 4)
    msg = f"The solver '{solver}' does not support l1_ratio > 0; got l1_ratio=0.1"
    with pytest.raises(ValueError, match=msg):
        GLM(l1_ratio=0.1, solver=solver).fit(X, y)


@pytest.mark.parametrize("fit_intercept", [False, True])
def test_glm_identity_regression(fit_intercept):
    """Test GLM regression with identity link on a simple dataset."""
    coef = [1.0, 2.0]
    X = np.array([[1, 1, 1, 1, 1], [0, 1, 2, 3, 4]]).T
    y = np.dot(X, coef)
    glm = _GeneralizedLinearRegressor(
        alpha=0,
        fit_intercept=fit_intercept,
        tol=1e-12,
    )
    if fit_intercept:
        glm.fit(X[:, 1:], y)
        assert_allclose(glm.coef_, coef[1:])
        assert_allclose(glm.intercept_, coef[0])
    else:
        glm.fit(X, y)
        assert_allclose(glm.coef_, coef)


@pytest.mark.parametrize("fit_intercept", [False, True])
@pytest.mark.parametrize("alpha", [0.0, 1.0])
@pytest.mark.parametrize(
    "GLMEstimator", [_GeneralizedLinearRegressor, PoissonRegressor, GammaRegressor]
)
def test_glm_sample_weight_consistency(fit_intercept, alpha, GLMEstimator):
    """Test that the impact of sample_weight is consistent"""
    rng = np.random.RandomState(0)
    n_samples, n_features = 10, 5

    X = rng.rand(n_samples, n_features)
    y = rng.rand(n_samples)
    glm_params = dict(alpha=alpha, fit_intercept=fit_intercept)

    glm = GLMEstimator(**glm_params).fit(X, y)
    coef = glm.coef_.copy()

    # sample_weight=np.ones(..) should be equivalent to sample_weight=None
    sample_weight = np.ones(y.shape)
    glm.fit(X, y, sample_weight=sample_weight)
    assert_allclose(glm.coef_, coef)

    # sample_weight are normalized to 1 so, scaling them has no effect
    sample_weight = 2 * np.ones(y.shape)
    glm.fit(X, y, sample_weight=sample_weight)
    assert_allclose(glm.coef_, coef)

    # setting one element of sample_weight to 0 is equivalent to removing
    # the corresponding sample
    sample_weight = np.ones(y.shape)
    sample_weight[-1] = 0
    glm.fit(X, y, sample_weight=sample_weight)
    coef1 = glm.coef_.copy()
    glm.fit(X[:-1], y[:-1])
    assert_allclose(glm.coef_, coef1)

    # check that multiplying sample_weight by 2 is equivalent
    # to repeating corresponding samples twice
    X2 = np.concatenate([X, X[: n_samples // 2]], axis=0)
    y2 = np.concatenate([y, y[: n_samples // 2]])
    sample_weight_1 = np.ones(len(y))
    sample_weight_1[: n_samples // 2] = 2

    glm1 = GLMEstimator(**glm_params).fit(X, y, sample_weight=sample_weight_1)

    glm2 = GLMEstimator(**glm_params).fit(X2, y2, sample_weight=None)
    assert_allclose(glm1.coef_, glm2.coef_)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
@pytest.mark.parametrize(
    "estimator",
    [
        PoissonRegressor(),
        GammaRegressor(),
        TweedieRegressor(power=3.0),
        TweedieRegressor(power=0, link="log"),
        TweedieRegressor(power=1.5),
        TweedieRegressor(power=4.5),
    ],
)
def test_glm_log_regression(solver, fit_intercept, estimator):
    """Test GLM regression with log link on a simple dataset."""
    coef = [0.2, -0.1]
    X = np.array([[0, 1, 2, 3, 4], [1, 1, 1, 1, 1]]).T
    y = np.exp(np.dot(X, coef))
    glm = clone(estimator).set_params(
        alpha=0,
        fit_intercept=fit_intercept,
        solver=solver,
        tol=1e-8,
    )
    if fit_intercept:
        res = glm.fit(X[:, :-1], y)
        assert_allclose(res.coef_, coef[:-1], rtol=1e-6)
        assert_allclose(res.intercept_, coef[-1], rtol=1e-6)
    else:
        res = glm.fit(X, y)
        assert_allclose(res.coef_, coef, rtol=2e-6)


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("fit_intercept", [True, False])
def test_warm_start(solver, fit_intercept, global_random_seed):
    """
    Test that `warm_start=True` enables incremental fitting in PoissonRegressor.

    This test verifies that when using `warm_start=True`, the model continues
    optimizing from previous coefficients instead of restarting from scratch.
    It ensures that after an initial fit with `max_iter=1`, the model has a
    higher objective function value (indicating incomplete optimization).
    The test then checks whether allowing additional iterations enables
    convergence to a solution comparable to a fresh training run (`warm_start=False`).
    """
    n_samples, n_features = 100, 10
    X, y = make_regression(
        n_samples=n_samples,
        n_features=n_features,
        n_informative=n_features - 2,
        bias=fit_intercept * 1.0,
        noise=1.0,
        random_state=global_random_seed,
    )
    y = np.abs(y)  # Poisson requires non-negative targets.
    alpha = 1
    params = {
        "solver": solver,
        "fit_intercept": fit_intercept,
        "tol": 1e-10,
    }

    glm1 = PoissonRegressor(warm_start=False, max_iter=1000, alpha=alpha, **params)
    glm1.fit(X, y)

    glm2 = PoissonRegressor(warm_start=True, max_iter=1, alpha=alpha, **params)
    # As we intentionally set max_iter=1 such that the solver should raise a
    # ConvergenceWarning.
    with pytest.warns(ConvergenceWarning):
        glm2.fit(X, y)

    linear_loss = LinearModelLoss(
        base_loss=glm1._get_loss(),
        fit_intercept=fit_intercept,
    )
    sw = np.full_like(y, fill_value=1 / n_samples)

    objective_glm1 = linear_loss.loss(
        coef=np.r_[glm1.coef_, glm1.intercept_] if fit_intercept else glm1.coef_,
        X=X,
        y=y,
        sample_weight=sw,
        l2_reg_strength=alpha,
    )
    objective_glm2 = linear_loss.loss(
        coef=np.r_[glm2.coef_, glm2.intercept_] if fit_intercept else glm2.coef_,
        X=X,
        y=y,
        sample_weight=sw,
        l2_reg_strength=alpha,
    )
    assert objective_glm1 < objective_glm2

    glm2.set_params(max_iter=1000)
    glm2.fit(X, y)
    # The two models are not exactly identical since the lbfgs solver
    # computes the approximate hessian from previous iterations, which
    # will not be strictly identical in the case of a warm start.
    rtol = 2e-4 if solver == "lbfgs" else 1e-9
    assert_allclose(glm1.coef_, glm2.coef_, rtol=rtol)
    assert_allclose(glm1.score(X, y), glm2.score(X, y), rtol=1e-5)


@pytest.mark.parametrize("n_samples, n_features", [(100, 10), (10, 100)])
@pytest.mark.parametrize("fit_intercept", [True, False])
@pytest.mark.parametrize("sample_weight", [None, True])
def test_normal_ridge_comparison(
    n_samples, n_features, fit_intercept, sample_weight, request
):
    """Compare with Ridge regression for Normal distributions."""
    test_size = 10
    X, y = make_regression(
        n_samples=n_samples + test_size,
        n_features=n_features,
        n_informative=n_features - 2,
        noise=0.5,
        random_state=42,
    )

    if n_samples > n_features:
        ridge_params = {"solver": "svd"}
    else:
        ridge_params = {"solver": "saga", "max_iter": 1000000, "tol": 1e-7}

    (
        X_train,
        X_test,
        y_train,
        y_test,
    ) = train_test_split(X, y, test_size=test_size, random_state=0)

    alpha = 1.0
    if sample_weight is None:
        sw_train = None
        alpha_ridge = alpha * n_samples
    else:
        sw_train = np.random.RandomState(0).rand(len(y_train))
        alpha_ridge = alpha * sw_train.sum()

    # GLM has 1/(2*n) * Loss + 1/2*L2, Ridge has Loss + L2
    ridge = Ridge(
        alpha=alpha_ridge,
        random_state=42,
        fit_intercept=fit_intercept,
        **ridge_params,
    )
    ridge.fit(X_train, y_train, sample_weight=sw_train)

    glm = _GeneralizedLinearRegressor(
        alpha=alpha,
        fit_intercept=fit_intercept,
        max_iter=300,
        tol=1e-5,
    )
    glm.fit(X_train, y_train, sample_weight=sw_train)
    assert glm.coef_.shape == (X.shape[1],)
    assert_allclose(glm.coef_, ridge.coef_, atol=5e-5)
    assert_allclose(glm.intercept_, ridge.intercept_, rtol=1e-5)
    assert_allclose(glm.predict(X_train), ridge.predict(X_train), rtol=2e-4)
    assert_allclose(glm.predict(X_test), ridge.predict(X_test), rtol=2e-4)


@pytest.mark.parametrize("solver", SOLVERS)
def test_poisson_glmnet_L2(solver):
    """Compare Poisson regression with L2 regularization and LogLink to glmnet"""
    # library("glmnet")
    # options(digits=10)
    # df <- data.frame(a=c(-2,-1,1,2), b=c(0,0,1,1), y=c(0,1,1,2))
    # x <- data.matrix(df[,c("a", "b")])
    # y <- df$y
    # fit <- glmnet(x=x, y=y, alpha=0, intercept=T, family="poisson",
    #               standardize=F, thresh=1e-10, nlambda=10000)
    # coef(fit, s=1)
    # (Intercept) -0.12889386979
    # a            0.29019207995
    # b            0.03741173122
    X = np.array([[-2, -1, 1, 2], [0, 0, 1, 1]]).T
    y = np.array([0, 1, 1, 2])
    glm = PoissonRegressor(
        alpha=1,
        fit_intercept=True,
        tol=1e-7,
        max_iter=300,
        solver=solver,
    )
    glm.fit(X, y)
    assert_allclose(glm.intercept_, -0.12889386979, rtol=1e-5)
    assert_allclose(glm.coef_, [0.29019207995, 0.03741173122], rtol=1e-5)


@pytest.mark.parametrize("solver", ["newton-cd", "newton-cd-gram"])
def test_poisson_glmnet_enet(solver):
    """Compare Poisson regression with Elastic-Net penaltiy and LogLink to glmnet"""
    # library("glmnet")
    # options(digits=10)
    # df <- data.frame(a=c(-2,-1,1,2), b=c(0,0,1,1), y=c(0,1,1,2))
    # x <- data.matrix(df[,c("a", "b")])
    # y <- df$y
    # fit <- glmnet(x=x, y=y, alpha=0.5, lambda=1, intercept=T, family="poisson",
    #               standardize=F, thresh=1e-12)
    # coef(fit)  # s=1 because lambda=1
    # (Intercept) -0.03550976074
    # a            0.16936420181
    # b            .
    X = np.array([[-2, -1, 1, 2], [0, 0, 1, 1]]).T
    y = np.array([0, 1, 1, 2])
    glm = PoissonRegressor(
        alpha=1,
        l1_ratio=0.5,
        fit_intercept=True,
        tol=1e-12,
        solver=solver,
    )
    glm.fit(X, y)
    assert_allclose(glm.intercept_, -0.03550976074, rtol=1e-6)
    assert_allclose(glm.coef_, [0.16936420181, 0], rtol=1e-6)


def test_convergence_warning(regression_data):
    X, y = regression_data

    est = _GeneralizedLinearRegressor(max_iter=1, tol=1e-20)
    with pytest.warns(ConvergenceWarning):
        est.fit(X, y)


@pytest.mark.parametrize(
    "name, link_class", [("identity", IdentityLink), ("log", LogLink)]
)
def test_tweedie_link_argument(name, link_class):
    """Test GLM link argument set as string."""
    y = np.array([0.1, 0.5])  # in range of all distributions
    X = np.array([[1], [2]])
    glm = TweedieRegressor(power=1, link=name).fit(X, y)
    assert isinstance(glm._base_loss.link, link_class)


@pytest.mark.parametrize(
    "power, expected_link_class",
    [
        (0, IdentityLink),  # normal
        (1, LogLink),  # poisson
        (2, LogLink),  # gamma
        (3, LogLink),  # inverse-gaussian
    ],
)
def test_tweedie_link_auto(power, expected_link_class):
    """Test that link='auto' delivers the expected link function"""
    y = np.array([0.1, 0.5])  # in range of all distributions
    X = np.array([[1], [2]])
    glm = TweedieRegressor(link="auto", power=power).fit(X, y)
    assert isinstance(glm._base_loss.link, expected_link_class)


@pytest.mark.parametrize("power", [0, 1, 1.5, 2, 3])
@pytest.mark.parametrize("link", ["log", "identity"])
def test_tweedie_score(regression_data, power, link):
    """Test that GLM score equals d2_tweedie_score for Tweedie losses."""
    X, y = regression_data
    # make y positive
    y = np.abs(y) + 1.0
    glm = TweedieRegressor(power=power, link=link).fit(X, y)
    assert glm.score(X, y) == pytest.approx(
        d2_tweedie_score(y, glm.predict(X), power=power)
    )


@pytest.mark.parametrize("l1_ratio", [0, 0.5, 1])
@pytest.mark.parametrize("long_data", [True, False])
def test_solver_auto(l1_ratio, long_data):
    """Test that solver='auto' works for all penalties."""
    X, y = make_regression(
        n_samples=20 if long_data else 5,
        n_features=5 if long_data else 20,
        random_state=42,
    )
    y = np.abs(y)  # make it non-negative
    PoissonRegressor(solver="auto", l1_ratio=l1_ratio).fit(X, y)


@pytest.mark.parametrize(
    "estimator, positive_tag, array_api_tag",
    [
        (PoissonRegressor(), True, True),
        (GammaRegressor(), True, False),
        (TweedieRegressor(power=1.5), True, False),
        (TweedieRegressor(power=0), False, False),
    ],
)
def test_tags(estimator, positive_tag, array_api_tag):
    """Test that tags are set correctly for different estimators."""
    estimator = clone(estimator)
    # positive_only
    assert estimator.__sklearn_tags__().target_tags.positive_only is positive_tag

    # array_api_support
    for solver in ["auto", "lbfgs"]:
        estimator.set_params(solver=solver, l1_ratio=0)
        assert estimator.__sklearn_tags__().array_api_support is array_api_tag
    estimator.set_params(solver="auto", l1_ratio=1)
    assert estimator.__sklearn_tags__().array_api_support is False


def test_linalg_warning_with_newton_solver(global_random_seed):
    """
    Test that the Newton solver raises a warning and falls back to LBFGS when
    encountering a singular or ill-conditioned Hessian matrix.

    This test assess the behavior of `PoissonRegressor` with the "newton-cholesky"
    solver. It verifies the following:
    - The model significantly improves upon the constant baseline deviance.
    - LBFGS remains robust on collinear data.
    - The Newton solver raises a LinAlgWarning on collinear data and deals with
      the collinearity appropriately.
    """
    newton_solver = "newton-cholesky"
    rng = np.random.RandomState(global_random_seed)
    # Use at least 20 samples to reduce the likelihood of getting a degenerate
    # dataset for any global_random_seed.
    X_orig = rng.normal(size=(20, 3))
    y = rng.poisson(
        np.exp(X_orig @ np.ones(X_orig.shape[1])), size=X_orig.shape[0]
    ).astype(np.float64)

    # Collinear variation of the same input features.
    X_collinear = np.hstack([X_orig] * 10)

    # Let's consider the deviance of a constant baseline on this problem.
    baseline_pred = np.full_like(y, y.mean())
    constant_model_deviance = mean_poisson_deviance(y, baseline_pred)
    assert constant_model_deviance > 1.0

    # No warning raised on well-conditioned design, even without regularization.
    tol = 1e-10
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        reg = PoissonRegressor(solver=newton_solver, alpha=0.0, tol=tol).fit(X_orig, y)
    original_newton_deviance = mean_poisson_deviance(y, reg.predict(X_orig))

    # On this dataset, we should have enough data points to make it impossible to get a
    # near zero deviance (for any of the admissible random seeds). This will make it
    # easier to interpret the meaning of rtol in the subsequent assertions:
    assert original_newton_deviance > 0.2

    # We check that the model could successfully fit information in X_orig to
    # improve upon the constant baseline by a large margin (when evaluated on
    # the training set).
    assert constant_model_deviance - original_newton_deviance > 0.1

    # LBFGS is robust to a collinear design because its approximation of the Hessian is
    # Symmeric Positive Definite by construction. Let's record its solution.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        reg = PoissonRegressor(solver="lbfgs", alpha=0.0, tol=tol).fit(X_collinear, y)
    collinear_lbfgs_deviance = mean_poisson_deviance(y, reg.predict(X_collinear))

    # The LBFGS solution on X_collinear is expected to reach a comparable
    # solution to the Newton solution on the original data.
    rtol = 1e-6
    assert collinear_lbfgs_deviance == pytest.approx(original_newton_deviance, rel=rtol)

    # Fitting a Newton solver on the collinear version of the training data
    # without regularization should raise an informative warning, it should then
    # deal with the collinearity appropriately.
    msg = (
        "The inner solver of .*Newton.*Solver stumbled upon a singular or very "
        "ill-conditioned Hessian matrix"
    )
    with pytest.warns(scipy.linalg.LinAlgWarning, match=msg):
        reg = PoissonRegressor(solver=newton_solver, alpha=0.0, tol=tol).fit(
            X_collinear, y
        )
    # As a result we should still automatically converge to a good solution.
    collinear_newton_deviance = mean_poisson_deviance(y, reg.predict(X_collinear))
    assert collinear_newton_deviance == pytest.approx(
        original_newton_deviance, rel=rtol
    )

    # Increasing the regularization slightly should make the problem go away:
    with warnings.catch_warnings():
        warnings.simplefilter("error", scipy.linalg.LinAlgWarning)
        reg = PoissonRegressor(solver=newton_solver, alpha=1e-10).fit(X_collinear, y)

    # The slightly penalized model on the collinear data should be close enough
    # to the unpenalized model on the original data.
    penalized_collinear_newton_deviance = mean_poisson_deviance(
        y, reg.predict(X_collinear)
    )
    assert penalized_collinear_newton_deviance == pytest.approx(
        original_newton_deviance, rel=rtol
    )


def test_newton_cholesky_fallback_to_lbfgs(capsys):
    """Test the fallback to lbfgs, in particular the number of iterations."""
    # We combine a rank-deficient X with a non-convex problem. This should trigger the
    # Newton-Cholesky solver to raise warnings and fallback to lbfgs.
    X, y = make_regression(n_samples=10, n_features=20, random_state=42)
    alpha = 0  # no penalty

    # How to construct a case of negative curvature:
    # TLDR: 2 ingredients - Tweedie with power=3, start with coef=0.
    # Hessian of Tweedie with log link (see sklearn._loss module):
    #   exp1 = exp((1 - power) * raw_prediction)
    #   exp2 = exp((2 - power) * raw_prediction)
    #   hessian = (2 - power) * exp2 - (1 - power) * y_true * exp1
    #           = exp1 * ( (2 - power) * exp(raw_prediction)
    #                     -(1 - power) * y_true)
    # This is negative if the term in brackets is negative, so:
    #   (2 - power) * exp(raw_prediction) < (1 - power) * y_true
    # With fit_intercept=False, the coefficients are initialized as zero
    # => raw_prediction = 0. We also assume power > 2:
    #   y_true < (power - 2)/(power - 1)
    # Select power = 3 to arrive at: y_true < 1/2
    y += -y.min() + 1  # make it positive
    y *= 0.5 / y.max()  # make it smaller 1/2

    # Check that LBFGS can converge without any warning on this problem.
    params = dict(power=3.0, link="log", alpha=alpha, fit_intercept=False)
    m_lbfgs = TweedieRegressor(solver="lbfgs", **params)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m_lbfgs.fit(X, y)
        n_iter_lbfgs = m_lbfgs.n_iter_

    assert n_iter_lbfgs >= 1

    # Check that the Newton-Cholesky solver raises a warning and falls back to
    # LBFGS. This should converge with the same number of iterations as the
    # above call of lbfgs since the Newton-Cholesky triggers the fallback
    # before completing the first iteration, for the problem setting at hand.
    m_nc = TweedieRegressor(solver="newton-cholesky", **params)
    with ignore_warnings(category=ConvergenceWarning):
        m_nc.fit(X, y)
        n_iter_nc = m_nc.n_iter_

    assert n_iter_nc == n_iter_lbfgs

    # Trying to fit the same model again with a small iteration budget should
    # therefore raise a ConvergenceWarning:
    m_nc_limited = TweedieRegressor(
        solver="newton-cholesky", **params, max_iter=n_iter_lbfgs - 1
    )
    with ignore_warnings(category=ConvergenceWarning):
        with pytest.warns(ConvergenceWarning, match="lbfgs failed to converge"):
            m_nc_limited.fit(X, y)
            n_iter_nc_limited = m_nc_limited.n_iter_

    assert n_iter_nc_limited == m_nc_limited.max_iter - 1

    # Trigger the 2nd fallback, i.e. inner_solve raises LinAlgError due to collinear
    # features, then the max eigenvalue is smaller than eps (flat space).
    # We use PoissonRegressor to avoid negative pointwise Hessian.
    X = np.zeros((y.shape[0], 1))
    X[0, 0] = 1e-12
    X = np.hstack([X] * 2)
    msg = (
        "The inner solver of .*Newton.*Solver stumbled upon a singular or very "
        "ill-conditioned Hessian matrix"
    )
    captured = capsys.readouterr()  # reset
    with pytest.warns(scipy.linalg.LinAlgWarning, match=msg):
        PoissonRegressor(
            solver="newton-cholesky", alpha=0, fit_intercept=False, verbose=1
        ).fit(X, y)
    captured = capsys.readouterr()
    msg = (
        "The inner solver stumbled upon a singular or ill-"
        "conditioned Hessian matrix and resorts to LBFGS instead."
    )
    assert msg in captured.out


@pytest.mark.parametrize("Estimator", [GammaRegressor, PoissonRegressor])
@pytest.mark.parametrize("n_features, max_n_iter", [(10, 14), (20, 10)])
def test_newton_cholesky_heavy_tailed_features(Estimator, n_features, max_n_iter):
    """Test newton-cholesky on data where the line search needs to backtrack a lot.

    With heavy-tailed features and a log link, the loss along the first Newton
    directions grows extremely fast and can overflow. Line search should cope
    with this.
    """
    # We do not use global_random_seed because the expected number of iterations
    # depends on the data.
    rng = np.random.RandomState(4)
    n_samples = 1000
    X = rng.lognormal(0, 1.5, size=(n_samples, n_features))
    X_scaled = (X - X.mean(axis=0)) / X.std(axis=0)
    mu = np.exp(X_scaled @ rng.standard_normal(n_features) / np.sqrt(n_features))
    if Estimator is PoissonRegressor:
        y = rng.poisson(mu).astype(np.float64)
    else:
        y = rng.gamma(2.0, mu / 2.0)

    alpha = 1e-2
    model = Estimator(solver="newton-cholesky", alpha=alpha, max_iter=100)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        # Non-finite pointwise gradients in the line search may trigger "invalid
        # value encountered in matmul".
        warnings.simplefilter("ignore", RuntimeWarning)
        model.fit(X, y)

    # The objective is strictly convex. Therefore, a vanishing gradient is a
    # sufficient condition for having found the minimum.
    linear_loss = LinearModelLoss(base_loss=model._get_loss(), fit_intercept=True)
    gradient = linear_loss.gradient(
        coef=np.r_[model.coef_, model.intercept_], X=X, y=y, l2_reg_strength=alpha
    )
    assert_allclose(gradient, 0, atol=model.tol)
    # At the time of writing this test, n_iter_ is 11 (Gamma and Poisson) for
    # n_features=10, and 8 (Gamma) and 7 (Poisson) for n_features=20.
    assert model.n_iter_ <= max_n_iter


@pytest.mark.parametrize("solver", [NewtonCholeskySolver, NewtonCDGramSolver])
@pytest.mark.parametrize("l1_reg", [0, 1e-10])
@pytest.mark.parametrize("verbose", [0, 1, 2])
def test_newton_solver_verbosity(capsys, solver, l1_reg, verbose):
    """Test the std output of verbose newton solvers."""
    if l1_reg > 0 and solver == NewtonCholeskySolver:
        pytest.skip("Solver does not support L1 penalty.")
    y = np.array([1, 2], dtype=float)
    X = np.array([[1.0, 0], [0, 1]], dtype=float)
    linear_loss = LinearModelLoss(base_loss=HalfPoissonLoss(), fit_intercept=False)
    params = dict(l2_reg_strength=0, verbose=verbose)
    if l1_reg > 0:
        params["l1_reg_strength"] = l1_reg

    sol = solver(coef=linear_loss.init_zero_coef(X), linear_loss=linear_loss, **params)
    sol.solve(X, y, None)  # returns array([0., 0.69314758]) for l1_reg=0
    captured = capsys.readouterr()

    if verbose == 0:
        assert captured.out == ""
    else:
        msg = [
            "Newton iter=1",
            "Check Convergence",
            "1. max |gradient|"
            if l1_reg == 0
            else "1. max |minimum L2-norm subgradient|",
            "2. Newton decrement",
            "Solver did converge at loss = ",
        ]
        for m in msg:
            assert m in captured.out

    if verbose >= 2:
        msg = ["Backtracking Line Search", "line search iteration="]
        for m in msg:
            assert m in captured.out

    # Set the Newton solver to a state with a completely wrong Newton step.
    sol = solver(coef=linear_loss.init_zero_coef(X), linear_loss=linear_loss, **params)
    sol.setup(X=X, y=y, sample_weight=None)
    sol.iteration = 1
    sol.update_gradient_hessian(X=X, y=y, sample_weight=None)
    # gradient = [0. , -0.5], hessian = [[0.5 , 0.  ], [0.  , 0.5]]
    sol.coef_newton = np.array([1.0, -1.0])
    sol.gradient_times_newton = sol.gradient @ sol.coef_newton
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        sol.line_search(X=X, y=y, sample_weight=None)
        captured = capsys.readouterr()
    if verbose >= 1:
        assert (
            "Line search did not converge and resorts to lbfgs instead." in captured.out
        )

    # Set the Newton solver to a state with bad Newton step such that the loss
    # improvement in line search is tiny.
    sol = solver(
        coef=np.array([4e-8, 0.69314758]),
        linear_loss=linear_loss,
        tol=1e-12,
        **params,
    )
    sol.setup(X=X, y=y, sample_weight=None)
    sol.iteration = 1
    sol.update_gradient_hessian(X=X, y=y, sample_weight=None)
    # gradient = [2e-08, 3.99440135e-07], hessian = [[0.5, 0], [0, 1.0000004]]
    # The Newton step is 3 times too large for the first coefficient. This increases
    # the loss by 0.75 * 4e-8**2 = 1.2e-15, which is about 10 times the spacing of
    # floating point numbers around the loss value of 0.8.
    sol.coef_newton = np.array([-12e-8, 0])
    sol.gradient_times_newton = sol.gradient @ sol.coef_newton
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        sol.line_search(X=X, y=y, sample_weight=None)
        captured = capsys.readouterr()
    if verbose >= 2:
        msg = [
            "line search iteration=",
            "check loss improvement <= armijo term:",
            "check max |gradient| <= tol:",
            "check loss |improvement| <= eps * |loss_old|:",
            "check gradient @ newton step <= (2 * sigma - 1) *",
        ]
        for m in msg:
            assert m in captured.out

    # Test for a case with negative hessian. We badly initialize coef for a Tweedie
    # loss with non-canonical link, e.g. Inverse Gaussian deviance with a log link.
    linear_loss = LinearModelLoss(
        base_loss=HalfTweedieLoss(power=3), fit_intercept=False
    )
    sol = solver(
        coef=linear_loss.init_zero_coef(X) + 1, linear_loss=linear_loss, **params
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        msg = "The inner solver detected a pointwise Hessian with many negative values"
        if l1_reg > 0 and solver == NewtonCDGramSolver:
            match = "This solver, NewtonCDGramSolver, does not have a fallback"
            with pytest.raises(ConvergenceWarning, match=match):
                sol.solve(X, y, None)
        else:
            msg += " and resorts to lbfgs instead."
            sol.solve(X, y, None)
        captured = capsys.readouterr()
        if verbose >= 1:
            assert msg in captured.out


@pytest.mark.parametrize("solver", ["auto", "lbfgs", "newton-cg"])
@pytest.mark.parametrize("fit_intercept", [False, True])
@pytest.mark.parametrize("use_sample_weight", [False, True])
@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.filterwarnings("error::sklearn.exceptions.ConvergenceWarning")
def test_poisson_regressor_array_api_compliance(
    solver,
    fit_intercept,
    use_sample_weight,
    array_namespace,
    device_name,
    dtype_name,
    global_random_seed,
):
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    rng = np.random.default_rng(global_random_seed)
    n_samples = 1000
    n_features = 3
    X_np = rng.normal(size=(n_samples, n_features))
    beta = np.array([0.5, -0.3, 0.8])  # true coefficients
    intercept = 1.0 if fit_intercept else 0.0
    mu = np.exp(X_np @ beta + intercept)  # Poisson mean with log-link.
    y_np = rng.poisson(mu)
    # Ensure that we have non-zero targets for meaningful testing:
    assert (y_np > 0).mean() > 0.1

    X_np = X_np.astype(dtype_name, copy=False)
    y_np = y_np.astype(dtype_name, copy=False)
    X_xp = xp.asarray(X_np, device=device)
    y_xp = xp.asarray(y_np, device=device)

    if use_sample_weight:
        sample_weight = (
            rng.uniform(-1, 5, size=n_samples)
            .clip(0, None)  # over-represent null weights to cover edge-cases.
            .astype(dtype_name)
        )
    else:
        sample_weight = None

    params = dict(alpha=1, fit_intercept=fit_intercept, solver=solver, max_iter=500)
    params["tol"] = 3e-6 if dtype_name == "float32" else 1e-13
    with config_context(array_api_dispatch=False):
        glm_np = PoissonRegressor(**params).fit(X_np, y_np, sample_weight=sample_weight)
        assert glm_np.n_iter_ < glm_np.max_iter

        # Test that alpha was not too large for meaningful testing.
        assert np.abs(glm_np.coef_).max() > 0.1

        predict_np = glm_np.predict(X_np)

    atol = _atol_for_type(dtype_name)
    rtol = 2e-3 if dtype_name == "float32" else 3e-7

    with config_context(array_api_dispatch=True):
        glm_xp = PoissonRegressor(**params).fit(X_xp, y_xp, sample_weight=sample_weight)
        if dtype_name == "float64":
            assert abs(glm_xp.n_iter_ - glm_np.n_iter_) <= 1

        for attr_name in ("coef_", "intercept_"):
            attr_xp = getattr(glm_xp, attr_name)
            attr_np = getattr(glm_np, attr_name)
            assert_allclose(
                move_to(attr_xp, xp=np, device="cpu"), attr_np, rtol=rtol, atol=atol
            )
            assert attr_xp.dtype == X_xp.dtype
            assert array_device(attr_xp) == array_device(X_xp)

        predict_xp = glm_xp.predict(X_xp)
        assert_allclose(
            move_to(predict_xp, xp=np, device="cpu"),
            predict_np,
            rtol=rtol,
            atol=atol,
        )
        assert predict_xp.dtype == X_xp.dtype
        assert array_device(predict_xp) == array_device(X_xp)


@pytest.mark.parametrize("solver", ["auto", "lbfgs", "newton-cg"])
@pytest.mark.parametrize("fit_intercept", [False, True])
@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.filterwarnings("error::sklearn.exceptions.ConvergenceWarning")
def test_poisson_regressor_array_api_warm_start(
    solver,
    fit_intercept,
    array_namespace,
    device_name,
    dtype_name,
):
    """Test that incremental fitting of PoissonRegressor works correctly
    with the array API when warm_start is True."""
    rng = np.random.default_rng(42)
    X = rng.standard_normal((200, 5)).astype(dtype_name)
    y = np.abs(rng.standard_normal(200)) + 0.1
    y = y.astype(dtype_name)
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    X_xp = xp.asarray(X, device=device)
    y_xp = xp.asarray(y, device=device)
    with config_context(array_api_dispatch=True):
        reg_xp = PoissonRegressor(
            alpha=1.0,
            fit_intercept=fit_intercept,
            solver=solver,
            max_iter=300,
            warm_start=True,
        )
        reg_xp.fit(X_xp, y_xp)
        reg_xp.predict(X_xp)
        # fit again and ensure there is no error
        reg_xp.fit(X_xp, y_xp)
