# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

# Most of the solvers are tested elsewhere. Here, we only test certain low level
# aspects.
import warnings

import numpy as np
import pytest
from scipy import sparse

from sklearn._loss import HalfMultinomialLoss, HalfPoissonLoss, HalfSquaredError
from sklearn.datasets import make_classification, make_low_rank_matrix
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.linear_model._cd_fast import (
    GAP_CHECK_FREQ,
    enet_coordinate_descent_gram,
    enet_coordinate_descent_multinomial,
)
from sklearn.linear_model._glm import _newton_solver
from sklearn.linear_model._glm._newton_solver import (
    NewtonCDGramSolver,
    NewtonCDSolver,
    min_norm_subgradient,
)
from sklearn.linear_model._linear_loss import (
    LinearModelLoss,
    Multinomial_LDL_Decomposition,
)
from sklearn.utils._testing import assert_allclose, assert_array_equal
from sklearn.utils.extmath import softmax
from sklearn.utils.fixes import parse_version, sp_version


def test_min_norm_subgradient_raises():
    """Test that min_norm_subgradient raises on wrong input."""
    alpha = 1
    linear_loss = LinearModelLoss(base_loss=HalfSquaredError(), fit_intercept=True)
    msg = "Shapes of 'gradient' and 'coef' must match"

    gradient = np.arange(4)
    coef = gradient[None, :]
    with pytest.raises(ValueError, match=msg):
        min_norm_subgradient(alpha, gradient, coef, linear_loss)

    coef = np.arange(5)
    with pytest.raises(ValueError, match=msg):
        min_norm_subgradient(alpha, gradient, coef, linear_loss)


def test_min_norm_subgradient():
    coef = np.array([-2.0, 1, 0, 1])  # coef[-1] might be the intercept

    # The test is mostly independent on the choice of base_loss, with the exception of
    # shapes.
    linear_loss = LinearModelLoss(base_loss=HalfSquaredError(), fit_intercept=True)
    alpha = 8.0  # l1_reg_strength
    grad = np.full_like(coef, 2.0)
    mnsg = min_norm_subgradient(alpha, grad, coef, linear_loss)
    assert_allclose(mnsg, [2 - 8, 2 + 8, 0, 2])

    grad = np.full_like(coef, -9.0)
    mnsg = min_norm_subgradient(alpha, grad, coef, linear_loss)
    assert_allclose(mnsg, [-9 - 8, -9 + 8, -1 * (9 - 8), -9])

    linear_loss = LinearModelLoss(base_loss=HalfSquaredError(), fit_intercept=False)
    alpha = 1.0
    grad = np.full_like(coef, 2.0)
    mnsg = min_norm_subgradient(alpha, grad, coef, linear_loss)
    assert_allclose(mnsg, [2 - 1, 2 + 1, +1 * (2 - 1), 2 + 1])

    mnsg = min_norm_subgradient(alpha, -grad, coef, linear_loss)
    assert_allclose(mnsg, [-2 - 1, -2 + 1, -1 * (2 - 1), -2 + 1])

    grad = np.full_like(coef, -9.0)
    mnsg = min_norm_subgradient(alpha, grad, coef, linear_loss)
    assert_allclose(mnsg, [-9 - 1, -9 + 1, -1 * (9 - 1), -9 + 1])

    n_classes = 3
    coef = np.repeat(coef, n_classes)
    linear_loss = LinearModelLoss(base_loss=HalfMultinomialLoss(), fit_intercept=True)
    alpha = 1.0
    grad = np.full_like(coef, 2.0)
    mnsg = min_norm_subgradient(alpha, grad, coef, linear_loss)
    expected = np.repeat([2 - 1, 2 + 1, +1 * (2 - 1), 2], 3)
    assert_allclose(mnsg, expected)

    # Same as above but with 2-dim coef, coef.shape = (n_classes, n_features)
    coef = coef.reshape(n_classes, -1, order="F")
    grad = grad.reshape(n_classes, -1, order="F")
    expected = expected.reshape(n_classes, -1, order="F")
    mnsg = min_norm_subgradient(alpha, grad, coef, linear_loss)
    assert_allclose(mnsg, expected)

    # alpha = 0
    mnsg = min_norm_subgradient(0, grad, coef, linear_loss)
    assert mnsg is grad


def _newton_solver_before_line_search(
    coef_newton,
    coef=None,
    y=(1.0, 2.0),
    tol=1e-4,
    fit_intercept=False,
    l1_reg_strength=0,
):
    """Return a tiny Poisson problem and its solver, ready to call line_search.

    Without intercept and penalty, the loss is 1/2 * sum(exp(coef) - y * coef) with
    minimum at coef = log(y).
    """
    y, X = np.asarray(y, dtype=float), np.eye(2)
    linear_loss = LinearModelLoss(
        base_loss=HalfPoissonLoss(), fit_intercept=fit_intercept
    )
    if coef is None:
        coef = linear_loss.init_zero_coef(X)
    # line_search is the one of the base class NewtonSolver.
    sol = NewtonCDGramSolver(
        coef=coef, linear_loss=linear_loss, l1_reg_strength=l1_reg_strength, tol=tol
    )
    sol.setup(X=X, y=y, sample_weight=None)
    sol.iteration = 1
    sol.use_fallback_lbfgs_solve = False
    # For coef = 0, y = [1, 2] and without intercept:
    # loss = 0.5, gradient = [0, -0.5], hessian = [[0.5, 0], [0, 0.5]]
    sol.update_gradient_hessian(X=X, y=y, sample_weight=None)
    sol.coef_newton = np.asarray(coef_newton, dtype=float)
    sol.gradient_times_newton = sol.gradient @ sol.coef_newton
    return X, y, sol


def test_newton_solver_line_search_huge_step():
    """Test that line search copes with non-finite and huge loss values.

    The Newton step is a descent direction, but way too large. For step size
    alpha=1, the loss is exp(1000) = inf, for alpha=1/2 it is exp(500) ~ 1e217.
    The minimum along this direction is at alpha = log(2) / 1000 ~ 0.0007.
    Note: This can happens in the first Newton step with a log-link.
    """
    coef_newton = np.array([0.0, 1000])
    X, y, sol = _newton_solver_before_line_search(coef_newton=coef_newton)
    loss_old = sol.loss_value
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        # Non-finite pointwise gradients may trigger "invalid value in matmul".
        warnings.simplefilter("ignore", RuntimeWarning)
        sol.line_search(X=X, y=y, sample_weight=None)

    assert not sol.use_fallback_lbfgs_solve
    assert sol.loss_value < loss_old
    # The largest step size 1/2**k that satisfies the Armijo condition is k=10.
    assert_allclose(sol.coef, coef_newton / 2**10)


def test_newton_solver_line_search_l1_excludes_intercept():
    """Test that the L1 term of the Armijo condition does not include the intercept.

    We take a step only for the intercept. It is a descent direction but too large:
    the loss is exp(alpha) - 1.5 * alpha, i.e. 1 for alpha=0, 1.22 for alpha=1 and
    0.90 for alpha=1/2.
    If the change of the absolute value of the intercept is added to the Armijo
    term, weighted with the large L1 penalty strength, then the Armijo term gets
    positive and the full step is accepted despite the increased loss.
    """
    coef_newton = np.array([0.0, 0.0, 1.0])
    X, y, sol = _newton_solver_before_line_search(
        coef_newton=coef_newton, fit_intercept=True, l1_reg_strength=1000
    )
    loss_old = sol.loss_value
    assert sol.gradient_times_newton == pytest.approx(-0.5)
    sol.line_search(X=X, y=y, sample_weight=None)

    assert sol.loss_value < loss_old
    assert_allclose(sol.coef, coef_newton / 2)


@pytest.mark.parametrize("l1_reg_strength", [0, 0.25])
def test_newton_solver_line_search_inexact_step_at_machine_precision(l1_reg_strength):
    """Test line search for an inexact Newton step very close to the minimum.

    Close to the minimum, the change of the loss can be smaller than what floating
    point numbers can resolve. On top, an inexact Newton step, e.g. from an inner
    coordinate descent solver that stopped early, might decrease the loss without
    decreasing the norm of the gradient. The line search must then rely on the
    directional derivative and accept the step.
    """
    # We choose y such that the minimum is at coef = log([2, 4]), also with L1
    # penalty. There, the hessian is diag([1, 2]). We start at a point where the
    # gradient, or the minimum norm subgradient in case of L1, is g = [eps, 0].
    eps = 1e-9
    y = np.array([2.0, 4.0]) + 2 * l1_reg_strength
    coef = np.log([2.0, 4.0]) + np.array([eps, 0])
    # The exact Newton step is [-eps, 0]. Our inexact step has
    #   g @ coef_newton = -0.5 * eps**2
    #   coef_newton @ hessian @ coef_newton = 0.53125 * eps**2
    # The quadratic approximation of the loss, which is very good for such tiny steps,
    # decreases by (-0.5 + 0.53125 / 2) * eps**2 ~ -0.23e-18. This is far below the
    # resolution of the loss value of about -0.5.
    # The gradient at coef + alpha * coef_newton is eps * [1 - alpha/2, 3/4 * alpha].
    # Its 1-norm, eps * (1 + alpha / 4), increases for all step sizes alpha > 0.
    coef_newton = np.array([-eps / 2, 0.375 * eps])
    # We set a tiny tol to avoid that the line search stops because of
    # max|gradient| <= tol.
    X, y, sol = _newton_solver_before_line_search(
        coef_newton=coef_newton,
        coef=coef,
        y=y,
        tol=1e-12,
        l1_reg_strength=l1_reg_strength,
    )
    g = min_norm_subgradient(l1_reg_strength, sol.gradient, sol.coef, sol.linear_loss)
    assert_allclose(g, [eps, 0], rtol=1e-6, atol=1e-15)
    coef_old = sol.coef.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        sol.line_search(X=X, y=y, sample_weight=None)

    assert not sol.use_fallback_lbfgs_solve
    # The full step is accepted.
    assert_array_equal(sol.coef, coef_old + coef_newton)


@pytest.mark.parametrize(
    "coef_newton",
    [
        [1, -1],  # not a descent direction
        [0, np.nan],
        [0, np.inf],
    ],
)
def test_newton_solver_line_search_failure_restores_state(coef_newton):
    """Test that a failed line search restores coef, loss and gradient.

    The fallback solver (lbfgs) should not start from a failed, possibly non-finite,
    trial point of the line search.
    """
    X, y, sol = _newton_solver_before_line_search(coef_newton=coef_newton)
    coef_old = sol.coef.copy()
    loss_old = sol.loss_value
    gradient_old = sol.gradient.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        with pytest.warns(ConvergenceWarning, match="Line search of Newton solver"):
            sol.line_search(X=X, y=y, sample_weight=None)

    assert sol.use_fallback_lbfgs_solve
    assert_array_equal(sol.coef, coef_old)
    assert sol.loss_value == loss_old
    assert_array_equal(sol.gradient, gradient_old)

    # The fallback solver then finds the solution exp(coef) = y.
    sol.fallback_lbfgs_solve(X=X, y=y, sample_weight=None)
    assert sol.converged
    assert_allclose(sol.coef, np.log(y), atol=1e-3)


@pytest.mark.parametrize("l1_reg_strength", [0, 0.25])
def test_newton_solver_line_search_rejects_null_step(l1_reg_strength):
    """Test that the line search does not accept a step that leaves coef unchanged.

    If the Newton step is below the floating point resolution of coef, loss and
    gradient do not change at all. Far away from the optimum, such a step must not
    pass as converged line search.
    """
    coef = np.array([3.0, 3.0])  # far away from the minimum
    X, y, sol = _newton_solver_before_line_search(
        coef_newton=[0, 0], coef=coef.copy(), l1_reg_strength=l1_reg_strength
    )
    sol.coef_newton = -1e-30 * sol.gradient
    sol.gradient_times_newton = sol.gradient @ sol.coef_newton
    assert_array_equal(coef + sol.coef_newton, coef)
    # The line search stops early, smaller step sizes are not tried.
    msg = "Line search of Newton solver .* did not converge after 1 line search"
    with pytest.warns(ConvergenceWarning, match=msg):
        sol.line_search(X=X, y=y, sample_weight=None)
    assert sol.use_fallback_lbfgs_solve


@pytest.mark.parametrize("fit_intercept", [False, True])
@pytest.mark.parametrize("with_sample_weight", [False, True])
def test_newton_cd_gram_multinomial_y_norm2(
    fit_intercept, with_sample_weight, monkeypatch
):
    """Test that NewtonCDGramSolver uses the same y_norm2 as NewtonCDSolver.

    The inner solver of NewtonCDSolver computes y_norm2 = ||b||_2^2 itself. Both inner
    solvers return their tolerance multiplied by y_norm2.
    """
    rng = np.random.RandomState(42)
    n_samples, n_features, n_classes = 30, 4, 3
    X = np.asfortranarray(rng.standard_normal((n_samples, n_features)))
    y = rng.randint(n_classes, size=n_samples).astype(np.float64)
    sw = rng.uniform(0.5, 2, size=n_samples) if with_sample_weight else None
    linear_loss = LinearModelLoss(
        base_loss=HalfMultinomialLoss(n_classes=n_classes), fit_intercept=fit_intercept
    )
    coef = rng.standard_normal(n_classes * (n_features + fit_intercept))

    y_norm2 = {}
    for Solver, cd_name in [
        (NewtonCDGramSolver, "enet_coordinate_descent_gram"),
        (NewtonCDSolver, "enet_coordinate_descent_multinomial"),
    ]:
        cd = getattr(_newton_solver, cd_name)

        def cd_spy(*, tol, cd=cd, Solver=Solver, **kwargs):
            result = cd(tol=tol, **kwargs)
            y_norm2[Solver] = result[2] / tol
            return result

        monkeypatch.setattr(_newton_solver, cd_name, cd_spy)
        sol = Solver(
            coef=coef.copy(),
            linear_loss=linear_loss,
            l1_reg_strength=0.01,
            l2_reg_strength=0.01,
        )
        sol.setup(X=X, y=y, sample_weight=sw)
        sol.update_gradient_hessian(X=X, y=y, sample_weight=sw)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            sol.inner_solve(X=X, y=y, sample_weight=sw)

    assert y_norm2[NewtonCDSolver] > 1
    assert y_norm2[NewtonCDGramSolver] == pytest.approx(y_norm2[NewtonCDSolver])


@pytest.mark.parametrize("solver", ["newton-cd", "newton-cd-gram"])
def test_newton_cd_tightens_inner_tol(solver):
    """Test that newton-cd tightens the inner tolerance after early inner stops.

    On this data, the inner coordinate descent solver stops at its first periodic
    check of the dual gap, i.e. after GAP_CHECK_FREQ iterations. Without tightening
    the inner tolerance in this case, the Newton iterations stall.
    """
    X, y = make_classification(
        n_samples=6, n_features=20, n_informative=3, random_state=42
    )
    X, y = X[:3], y[:3]
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        clf = LogisticRegression(solver=solver, alpha=1, l1_ratio=1).fit(X, y)
    assert clf.n_iter_[0] < 10


@pytest.mark.skipif(
    sp_version < parse_version("1.17"),
    reason="scipy version 1.17 required for sparse slicing",
)
@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("sparse_X", [False, True])
@pytest.mark.parametrize("alpha", [0, 0.1, 1])
@pytest.mark.parametrize("max_iter", [1, 5, 20])
def test_cd_multinomial(sparse_X, alpha, max_iter):
    """Test that enet_coordinate_descent_multinomial is equivalent to
    enet_coordinate_descent_gram."""
    n_samples, n_features, n_classes = 5, 2, 3
    beta = 1
    W = np.zeros((n_classes, n_features), dtype=np.float64, order="F")
    y = np.arange(n_samples, dtype=np.float64) % n_classes
    X = np.zeros((n_samples, n_features), order="F")

    W.flat = np.arange(n_classes * n_features)
    W -= np.mean(W, axis=0)[None, :]
    X[:, 0] = np.arange(n_samples)
    X[:, 1] = 1
    raw = np.asfortranarray(X @ W.T)
    proba = np.asfortranarray(softmax(raw))
    lin_loss = LinearModelLoss(
        HalfMultinomialLoss(n_classes=n_classes), fit_intercept=False
    )
    grad_pointwise = lin_loss.base_loss.gradient(y_true=y, raw_prediction=raw)
    grad_pointwise /= n_samples
    LDL = Multinomial_LDL_Decomposition(proba=proba)
    sqrt_D_Lt_raw = LDL.sqrt_D_Lt_matmul(raw.copy()) / np.sqrt(n_samples)
    b = sqrt_D_Lt_raw - LDL.inverse_L_sqrt_D_matmul(grad_pointwise.copy()) * np.sqrt(
        n_samples
    )

    # As in NewtonCDGramSolver, but correct y=b.
    wflat = W.flatten(order="F")  # returns copy
    G, H, _ = lin_loss.gradient_hessian(coef=wflat, X=X, y=y, l2_reg_strength=0)
    # Note that we need to change the order of features and classes to mimic
    # the CD loop order in enet_coordinate_descent_multinomial: first classes, then
    # innermost features. Therefore we need to rearrange/reshape w, q and Q from F-
    # to C-order.
    w_gram, gap_gram, tol, n_iter = enet_coordinate_descent_gram(
        w=wflat.reshape(n_classes, -1, order="F").ravel(order="C"),
        alpha=alpha,
        beta=beta,
        Q=H.reshape(n_classes, n_features, n_classes, n_features, order="F").reshape(
            n_classes * n_features, n_classes * n_features, order="C"
        ),
        q=(H @ wflat - G).reshape(n_classes, -1, order="F").ravel(order="C"),
        y_norm2=np.sum(b**2),  # used in dual gap
        max_iter=max_iter,
        tol=1e-20,
        rng=np.random.RandomState(0),
        random=False,
        positive=False,
        early_stopping=False,
    )
    # As in NewtonCDSolver
    w_cd, gap_cd, tol, n_iter = enet_coordinate_descent_multinomial(
        W=W.copy(order="F"),
        alpha=alpha,
        beta=beta,
        X=sparse.csc_array(X) if sparse_X else X,
        sample_weight=None,
        raw_prediction=raw,
        grad_pointwise=grad_pointwise,
        proba=proba,
        fit_intercept=False,
        max_iter=max_iter,
        tol=1e-20,
        early_stopping=False,
    )
    assert_allclose(w_cd, w_gram.reshape(n_classes, -1, order="C"))
    assert gap_cd == pytest.approx(gap_gram, abs=5e-9)

    if max_iter == 1:
        # With intercept, only the solutions agree, not the iterates. For the latter,
        # see test_cd_multinomial_intercept_naive.
        return

    # Now the same, but WITH INTERCEPT, such that we have the same raw_prediction and
    # same proba as above.
    X = np.asfortranarray(X[:, 0:1])
    assert_allclose(X @ W[:, :-1].T + W[:, -1], raw)
    # A0 = sqrt(D) L' 1
    A0 = np.zeros((n_samples, n_classes, n_classes))
    for k in range(n_classes):
        A0[:, k, k] = LDL.sqrt_d[:, k]
        for l in range(k + 1, n_classes):
            A0[:, k, l] = -LDL.sqrt_d[:, k] * LDL.p[:, l] * LDL.q_inv[:, k]
    A0 /= np.sqrt(n_samples)
    A0tA0 = np.einsum("ijk,ijl->kl", A0, A0)
    # is the same as
    # A0tA0 = np.tensordot(A0, A0, axes=([0, 1], [0, 1]))
    lin_loss = LinearModelLoss(
        HalfMultinomialLoss(n_classes=n_classes), fit_intercept=True
    )
    G, H, _ = lin_loss.gradient_hessian(
        coef=W.ravel(order="F"), X=X, y=y, l2_reg_strength=0
    )
    Hcoef = H @ W.ravel(order="F")
    H0 = H[-n_classes:, :-n_classes]  # shape (n_classes, n_classes * n_features)
    H00 = H[-n_classes:, -n_classes:]
    H00_inv = np.linalg.pinv(H00)
    H = H[:-n_classes, :-n_classes]  # only the part without intercepts
    q = Hcoef[:-n_classes] - G[:-n_classes]
    q0 = Hcoef[-n_classes:] - G[-n_classes:]
    H_centered = H - H0.T @ H00_inv @ H0
    q_centered = q - H0.T @ H00_inv @ q0

    assert_allclose(A0tA0, H00)

    H00_pinv_H0 = H00_inv @ H0
    raw_centered = raw - W[:, -1] - (H00_pinv_H0 @ W[:, :-1].ravel(order="F"))[None, :]
    sqrt_D_Lt_raw = LDL.sqrt_D_Lt_matmul(raw_centered) / np.sqrt(n_samples)
    t = H00_inv @ grad_pointwise.sum(axis=0)  # H00^(-1) 1' g
    g_pointwise_centered = grad_pointwise.copy()
    for k in range(n_classes):
        h = proba[:, k] * (1 - proba[:, k]) / n_samples
        g_pointwise_centered[:, k] -= h * t[k]
        for l in range(k + 1, n_classes):
            h = -proba[:, k] * proba[:, l] / n_samples
            g_pointwise_centered[:, k] -= h * t[l]
            g_pointwise_centered[:, l] -= h * t[k]
    b = sqrt_D_Lt_raw - LDL.inverse_L_sqrt_D_matmul(g_pointwise_centered) * np.sqrt(
        n_samples
    )

    # residual
    R = b - sqrt_D_Lt_raw
    # rotated residual
    LD_R = LDL.L_sqrt_D_matmul(R / np.sqrt(n_samples))
    # With fit_intercept, if should sum to zero over samples.
    assert_allclose(np.sum(LD_R, axis=0), 0, atol=1e-14)

    w_gram, gap_gram, tol, n_iter = enet_coordinate_descent_gram(
        w=W[:, :-1].ravel(order="F").copy(),
        alpha=alpha,
        beta=beta,
        Q=H_centered,  # only 1 feature, so no reshaping
        q=q_centered,
        y_norm2=np.sum(b**2),  # used in dual gap
        max_iter=max_iter,
        tol=1e-20,
        rng=np.random.RandomState(0),
        random=False,
        positive=False,
        early_stopping=False,
    )
    w_cd, gap_cd, tol, n_iter = enet_coordinate_descent_multinomial(
        W=W.copy(order="F"),
        alpha=alpha,
        beta=beta,
        X=sparse.csc_array(X) if sparse_X else X,
        sample_weight=None,
        raw_prediction=raw,
        grad_pointwise=grad_pointwise,
        proba=proba,
        fit_intercept=True,
        max_iter=max_iter,
        tol=1e-20,
        early_stopping=False,
    )
    assert_allclose(w_cd[:, :-1], w_gram.reshape(n_classes, -1, order="F"))
    assert gap_cd == pytest.approx(gap_gram, abs=5e-9)


@pytest.mark.parametrize("sparse_X", [False, True])
@pytest.mark.parametrize("fit_intercept", [False, True])
def test_cd_multinomial_screening(sparse_X, fit_intercept):
    """Test that screening does not change enet_coordinate_descent_multinomial.

    We start close to the solution, but with a non-zero value for a coefficient that
    is zero at the solution. This coefficient gets screened right at the start.
    """
    n_samples, n_features, n_classes = 10, 3, 4
    alpha, l1_ratio = 0.5, 0.9
    y = np.arange(n_samples) % n_classes
    X = np.zeros((n_samples, n_features), order="F")
    X[:, 0] = np.arange(n_samples) / n_samples
    X[:, 1] = np.arange(n_samples) % 3
    X[:, 2] = np.arange(n_samples) % 2
    clf = LogisticRegression(
        solver="newton-cd-gram",
        alpha=alpha,
        l1_ratio=l1_ratio,
        fit_intercept=fit_intercept,
        tol=1e-10,
    ).fit(X, y)
    k, j = 0, 0
    assert clf.coef_[k, j] == 0
    W = np.c_[clf.coef_, clf.intercept_] if fit_intercept else clf.coef_
    W = np.asfortranarray(W)
    W[k, j] = 1e-4
    raw = X @ W[:, :n_features].T
    if fit_intercept:
        raw += W[:, -1]
    raw = np.asfortranarray(raw)
    grad_pointwise, proba = HalfMultinomialLoss(n_classes=n_classes).gradient_proba(
        y_true=y.astype(np.float64), raw_prediction=raw
    )
    grad_pointwise /= n_samples

    w = {}
    for do_screening in [False, True]:
        w[do_screening], _, _, _ = enet_coordinate_descent_multinomial(
            W=W.copy(order="F"),
            alpha=l1_ratio * alpha / n_samples,
            beta=(1 - l1_ratio) * alpha / n_samples,
            X=sparse.csc_array(X) if sparse_X else X,
            sample_weight=None,
            raw_prediction=raw,
            grad_pointwise=grad_pointwise.copy(),
            proba=np.asfortranarray(proba),
            fit_intercept=fit_intercept,
            max_iter=100,
            tol=1e-12,
            do_screening=do_screening,
            early_stopping=False,
        )
    assert w[True][k, j] == 0
    assert_allclose(w[True], w[False], atol=1e-12)


def test_cd_multinomial_stops_at_periodic_gap_check():
    """Test that enet_coordinate_descent_multinomial stops at a periodic gap check.

    Same as test_cython_solver_stops_at_periodic_gap_check for the other solvers.
    """
    n_samples, n_features, n_classes = 50, 200, 3
    X = make_low_rank_matrix(n_samples, n_features, effective_rank=5, random_state=0)
    X = np.asfortranarray(X / X.std())
    y = np.random.RandomState(0).permutation(np.arange(n_samples) % n_classes)
    raw = np.zeros((n_samples, n_classes), order="F")
    grad_pointwise, proba = HalfMultinomialLoss(n_classes=n_classes).gradient_proba(
        y_true=y.astype(np.float64), raw_prediction=raw
    )
    grad_pointwise /= n_samples
    alpha_max = np.abs((X - X.mean(axis=0)).T @ grad_pointwise).max()

    n_iter = {}
    for do_screening in [True, False]:
        W = np.zeros((n_classes, n_features + 1), order="F")
        _, gap, tol, n_iter[do_screening] = enet_coordinate_descent_multinomial(
            W=W,
            alpha=alpha_max / 2,
            beta=0,
            X=X,
            sample_weight=None,
            raw_prediction=raw.copy(order="F"),
            grad_pointwise=np.asfortranarray(grad_pointwise),
            proba=np.asfortranarray(proba),
            fit_intercept=True,
            max_iter=100,
            tol=1e-4,
            do_screening=do_screening,
            early_stopping=False,
        )
        assert gap <= tol
        # Assert meaningful test setup by avoiding that all coef are zero.
        assert np.sum(W[:, :-1] != 0) > 2
    assert n_iter[True] == GAP_CHECK_FREQ
    assert n_iter[False] > GAP_CHECK_FREQ


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("fit_intercept", [False, True])
@pytest.mark.parametrize("alpha, beta", [(1e-2, 0.0), (1e-2, 1e-2), (0.0, 1e-2)])
@pytest.mark.parametrize("seed", [21, 48, 50, 58])
def test_cd_multinomial_dual_gap_extreme_proba(fit_intercept, alpha, beta, seed):
    """Test the dual gap of enet_coordinate_descent_multinomial for extreme proba.

    With coefficients far away from the optimum, many predicted probabilities are
    close to 0 or 1. The entries of sqrt(D) of the LDL decomposition are then tiny,
    the entries of b = A coef - (L sqrt(D))^-1 g huge, and recovering the residual R
    from the tracked L sqrt(D) R is very ill-conditioned. The dual gap must still be
    non-negative and accurate.

    Non-regression test: for the given seeds and beta=0, the dual gap used to be
    negative.
    """
    rng = np.random.RandomState(seed)
    n_samples, n_features, n_classes = 200, 10, 4
    X = np.asfortranarray(rng.standard_normal((n_samples, n_features)))
    y = rng.randint(n_classes, size=n_samples).astype(np.float64)
    coef = rng.standard_normal((n_classes, n_features + fit_intercept))
    coef = np.asfortranarray(coef)
    lin_loss = LinearModelLoss(
        HalfMultinomialLoss(n_classes=n_classes), fit_intercept=fit_intercept
    )
    raw = np.asfortranarray(lin_loss.weight_intercept_raw(coef, X)[2])
    grad_pointwise, proba = lin_loss.base_loss.gradient_proba(
        y_true=y, raw_prediction=raw
    )
    grad_pointwise /= n_samples
    proba = np.asfortranarray(proba)

    tol = 1e-10
    W, gap, scaled_tol, _ = enet_coordinate_descent_multinomial(
        W=coef.copy(order="F"),
        alpha=alpha,
        beta=beta,
        X=X,
        sample_weight=None,
        raw_prediction=raw,
        grad_pointwise=grad_pointwise.copy(),
        proba=proba.copy(order="F"),
        fit_intercept=fit_intercept,
        max_iter=1000,
        tol=tol,
        do_screening=False,
        early_stopping=False,
    )
    assert gap >= 0

    # Reference value of the dual gap, computed from the full gradient G and hessian H
    # of the loss at coef. With d = W - coef (intercepts included), we have
    #   A'R = -(G + H d)
    #   ||R||^2 = ||R_0||^2 + d'Hd + 2 G'd    with R_0 = -(L sqrt(D))^-1 g
    G, H, _ = lin_loss.gradient_hessian(coef.ravel(order="F"), X, y)
    d = (np.asarray(W) - coef).ravel(order="F")
    R_0 = np.asfortranarray(-grad_pointwise * np.sqrt(n_samples))
    Multinomial_LDL_Decomposition(proba=proba.copy(order="F")).inverse_L_sqrt_D_matmul(
        R_0
    )
    R_norm2 = np.sum(R_0**2) + d @ H @ d + 2 * G @ d
    w = np.asarray(W)[:, :n_features].ravel(order="F")
    XtA = -(G + H @ d)[: n_classes * n_features] - beta * w
    if alpha == 0:
        gap_ref = XtA @ XtA / (2 * beta)
    else:
        scale = min(1.0, alpha / np.max(np.abs(XtA)))
        gap_ref = (
            0.5 * (1 - scale) ** 2 * (R_norm2 + beta * w @ w)
            + alpha * np.sum(np.abs(w))
            - scale * w @ XtA
        )
    y_norm2 = scaled_tol / tol
    eps = np.finfo(np.float64).eps
    assert gap == pytest.approx(gap_ref, rel=1e-6, abs=1000 * eps * y_norm2)


def _naive_cd_multinomial(X, sw, proba, grad, W, alpha, beta, max_iter):
    """Naive version of enet_coordinate_descent_multinomial with intercept.

    It uses the full hessian and tracks the gradient G. The k-th intercept is updated
    after each coordinate update of class k, all intercepts at the beginning and end.
    """
    n_samples, n_classes = proba.shape
    m = X.shape[1]
    sw = sw / sw.sum()
    X1 = np.c_[X, np.ones(n_samples)]  # the last column is the intercept
    H = np.zeros((n_classes, m + 1, n_classes, m + 1))
    for k in range(n_classes):
        for l in range(n_classes):
            h = sw * (proba[:, k] * (k == l) - proba[:, k] * proba[:, l])
            H[k, :, l, :] = X1.T @ (h[:, None] * X1)
    W = W.copy()
    G = (X1.T @ grad).T

    def step(k, j, d):
        W[k, j] += d
        G[:] += d * H[k, j]

    def update_all_intercepts():
        d = np.linalg.pinv(H[:-1, m, :-1, m], hermitian=True) @ G[:-1, m]
        for k in range(n_classes - 1):
            step(k, m, -d[k])

    update_all_intercepts()
    for _ in range(max_iter):
        for k in range(n_classes):
            step(k, m, -G[k, m] / H[k, m, k, m])
            for j in range(m):
                q = H[k, j, k, j] - H[k, j, k, m] ** 2 / H[k, m, k, m]
                tmp = W[k, j] * q - G[k, j]
                w = np.sign(tmp) * max(abs(tmp) - alpha, 0) / (q + beta)
                step(k, j, w - W[k, j])
                step(k, m, -G[k, m] / H[k, m, k, m])
    update_all_intercepts()
    W[:, m] -= W[-1, m]
    return W


def _cd_multinomial_problem(seed, sample_weight=True, n_zero_weights=0):
    """Random data and non-zero W for enet_coordinate_descent_multinomial."""
    rng = np.random.default_rng(seed)
    n_samples, m, n_classes = (
        rng.integers(30, 80),
        rng.integers(1, 6),
        rng.integers(3, 6),
    )
    X = np.asfortranarray(rng.standard_normal((n_samples, m)) + rng.integers(-3, 4))
    y = np.r_[np.arange(n_classes), rng.integers(0, n_classes, n_samples - n_classes)]
    W = np.asfortranarray(0.2 * rng.standard_normal((n_classes, m + 1)))
    sw = rng.uniform(0.1, 2, n_samples) if sample_weight else np.ones(n_samples)
    sw[n_samples - n_zero_weights :] = 0
    raw = np.asfortranarray(X @ W[:, :-1].T + W[:, -1])
    proba = np.asfortranarray(softmax(raw))
    grad = proba.copy(order="F")
    grad[np.arange(n_samples), y] -= 1
    grad *= (sw / sw.sum())[:, None]
    return X, sw, raw, proba, grad, W


def _cd_multinomial_with_intercept(
    X, sw, raw, proba, grad, W, alpha, beta, max_iter, do_screening=False
):
    return enet_coordinate_descent_multinomial(
        W=W.copy(order="F"),
        alpha=alpha,
        beta=beta,
        X=X,
        sample_weight=sw,
        raw_prediction=raw.copy(order="F"),
        grad_pointwise=grad.copy(order="F"),
        proba=proba,
        fit_intercept=True,
        max_iter=max_iter,
        tol=0.0,
        early_stopping=False,
        do_screening=do_screening,
    )[0]


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("sparse_X", [False, True])
@pytest.mark.parametrize("alpha", [0, 0.01, 0.1])
@pytest.mark.parametrize("max_iter", [1, 2, 7])
@pytest.mark.parametrize("seed", range(4))
def test_cd_multinomial_intercept_naive(sparse_X, alpha, max_iter, seed):
    """Test that the iterates with intercept agree with a naive implementation."""
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(
        seed, sample_weight=seed % 2 == 0
    )
    expected = _naive_cd_multinomial(X, sw, proba, grad, W, alpha, 0.1, max_iter)
    X_ = sparse.csc_array(X) if sparse_X else X
    res = _cd_multinomial_with_intercept(
        X_, sw, raw, proba, grad, W, alpha, 0.1, max_iter
    )
    assert_allclose(res, expected, atol=1e-10)


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("seed", range(5))
def test_cd_multinomial_intercept_shift_invariance(seed):
    """Test that shifting features by a constant does not change the coefficients."""
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(seed)
    shift = 100.0 * np.arange(1, X.shape[1] + 1)
    W_s = W.copy(order="F")
    W_s[:, -1] -= W[:, :-1] @ shift
    r1 = _cd_multinomial_with_intercept(X, sw, raw, proba, grad, W, 0.01, 0.1, 3)
    r2 = _cd_multinomial_with_intercept(
        np.asfortranarray(X + shift), sw, raw, proba, grad, W_s, 0.01, 0.1, 3
    )
    assert_allclose(r2[:, :-1], r1[:, :-1], atol=1e-8)
    # The intercepts absorb the shift; the last one is fixed at zero.
    intercept = r2[:, -1] + r2[:, :-1] @ shift
    assert_allclose(intercept - intercept[-1], r1[:, -1], atol=1e-8)


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("max_iter", [1, 50])
def test_cd_multinomial_last_intercept_nonzero(max_iter):
    """Test that adding a constant to all intercepts of W has no effect."""
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(0)
    W_s = W.copy(order="F")
    W_s[:, -1] += 3
    r1 = _cd_multinomial_with_intercept(X, sw, raw, proba, grad, W, 0.01, 0.1, max_iter)
    r2 = _cd_multinomial_with_intercept(
        X, sw, raw + 3, proba, grad, W_s, 0.01, 0.1, max_iter
    )
    assert_allclose(r2, r1, atol=1e-10)
    assert r1[-1, -1] == 0


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("value", [0.0, 2.0])
@pytest.mark.parametrize("sparse_X", [False, True])
@pytest.mark.parametrize(
    "alpha, do_screening", [(0, False), (0.01, False), (0.01, True)]
)
def test_cd_multinomial_constant_column_nonzero_coef(
    sparse_X, alpha, do_screening, value
):
    """Test that the intercepts take over a non-zero coefficient of a constant column.

    The penalized coefficients of a constant column are set to zero at the start. This
    changes the first iterates, but not the solution. With value=0 and sparse X, the
    column has no stored values.
    """
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(0)
    n_samples, n_classes = raw.shape
    X = np.asfortranarray(np.c_[X, np.full(n_samples, value)])
    w_constant = np.arange(1, n_classes + 1) / 10
    # W_1 and W_2 give the same raw_prediction.
    W_1 = np.c_[W[:, :-1], w_constant, W[:, -1] - value * w_constant]
    W_2 = np.c_[W[:, :-1], np.zeros(n_classes), W[:, -1]]
    if sparse_X:
        X = sparse.csc_array(X)
    r1, r2 = [
        _cd_multinomial_with_intercept(
            X, sw, raw, proba, grad, W_, alpha, 0.1, 50, do_screening=do_screening
        )
        for W_ in (W_1, W_2)
    ]
    assert_array_equal(r1[:, -2], 0)
    assert_allclose(r1, r2, atol=1e-10)


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("value", [0.0, 2.0])
@pytest.mark.parametrize("sparse_X", [False, True])
@pytest.mark.parametrize(
    "alpha, do_screening", [(0, False), (0.01, False), (0.01, True)]
)
def test_cd_multinomial_constant_column_zero_weights(
    sparse_X, alpha, do_screening, value
):
    """Test a column that is constant only on the samples with non-zero weight.

    The samples with zero weight don't contribute, so the intercepts take over the
    coefficient of this column, as for a constant column.
    """
    n_zero_weights = 5
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(
        0, n_zero_weights=n_zero_weights
    )
    n_samples, n_classes = raw.shape
    column = np.full(n_samples, value)
    column[-n_zero_weights:] = np.arange(1, n_zero_weights + 1)
    X = np.asfortranarray(np.c_[X, column])
    w_constant = np.arange(1, n_classes + 1) / 10
    # W_1 and W_2 give the same raw_prediction on the samples with non-zero weight.
    W_1 = np.c_[W[:, :-1], w_constant, W[:, -1] - value * w_constant]
    W_2 = np.c_[W[:, :-1], np.zeros(n_classes), W[:, -1]]
    raw_1 = np.asfortranarray(raw + np.outer(column - value, w_constant))
    proba_1 = np.asfortranarray(softmax(raw_1))
    if sparse_X:
        X = sparse.csc_array(X)
    r1, r2 = [
        _cd_multinomial_with_intercept(
            X, sw, raw_, proba_, grad, W_, alpha, 0.1, 50, do_screening=do_screening
        )
        for W_, raw_, proba_ in ((W_1, raw_1, proba_1), (W_2, raw, proba))
    ]
    assert_array_equal(r1[:, -2], 0)
    assert_allclose(r1, r2, atol=1e-10)


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("n_zero_weights", [0, 5])
def test_cd_multinomial_explicit_zeros_column(n_zero_weights):
    """Test that a sparse column of explicitly stored zeros counts as constant."""
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(
        0, n_zero_weights=n_zero_weights
    )
    n_samples, n_classes = raw.shape
    column = np.zeros(n_samples)
    column[:5] = 1
    X = sparse.csc_array(np.c_[X, column])
    # The last column stores 5 values. Setting them to zero keeps them stored.
    X.data[X.indptr[-2] :] = 0
    assert X.indptr[-1] - X.indptr[-2] == 5
    w_constant = np.arange(1, n_classes + 1) / 10
    # W_1 and W_2 give the same raw_prediction because the column is zero.
    W_1 = np.c_[W[:, :-1], w_constant, W[:, -1]]
    W_2 = np.c_[W[:, :-1], np.zeros(n_classes), W[:, -1]]
    r1, r2 = [
        _cd_multinomial_with_intercept(X, sw, raw, proba, grad, W_, 0, 0.1, 50)
        for W_ in (W_1, W_2)
    ]
    assert_array_equal(r1[:, -2], 0)
    assert_allclose(r1, r2, atol=1e-10)


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
@pytest.mark.parametrize("sparse_X", [False, True])
@pytest.mark.parametrize("seed", range(4))
def test_cd_multinomial_large_mean_keeps_coef(sparse_X, seed):
    """Test that non-constant features keep their coefficients if their norm rounds
    to zero.

    With intercepts, the norm of a feature with a large mean is the difference of two
    large numbers and rounding can give zero. Such a feature is not constant, so its
    coefficient must not be set to zero like the one of a constant feature. With
    max_iter=0, there are no coordinate updates and the coefficients must stay as
    they are.
    """
    X, sw, raw, proba, grad, W = _cd_multinomial_problem(seed)
    shift = 1e9 * np.arange(1, X.shape[1] + 1)
    W_s = W.copy(order="F")
    W_s[:, -1] -= W[:, :-1] @ shift
    X = np.asfortranarray(X + shift)
    if sparse_X:
        X = sparse.csc_array(X)
    res = _cd_multinomial_with_intercept(X, sw, raw, proba, grad, W_s, 0, 0.1, 0)
    assert_array_equal(res[:, :-1], W_s[:, :-1])
