"""Test the graphical_lasso module."""

import sys
import warnings
from io import StringIO
from types import SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy import linalg

from sklearn import config_context, datasets
from sklearn.covariance import (
    GraphicalLasso,
    GraphicalLassoCV,
    _graph_lasso,
    empirical_covariance,
    graphical_lasso,
)
from sklearn.datasets import make_sparse_spd_matrix
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import _cd_fast as cd_fast
from sklearn.model_selection import GroupKFold
from sklearn.utils import check_random_state
from sklearn.utils._testing import (
    _convert_container,
    assert_array_almost_equal,
    assert_array_less,
)


def _make_emp_cov(n_features, n_samples, alpha_ratio, random_state):
    """Empirical covariance of data from a sparse multivariate normal.

    Returns the empirical covariance and alpha, which is `alpha_ratio` times the
    largest absolute off-diagonal element of the empirical covariance.
    """
    random_state = check_random_state(random_state)
    prec = make_sparse_spd_matrix(n_features, alpha=0.95, random_state=random_state)
    cov = linalg.inv(prec)
    X = random_state.multivariate_normal(np.zeros(n_features), cov, size=n_samples)
    emp_cov = empirical_covariance(X)
    alpha = alpha_ratio * np.max(np.abs(emp_cov - np.diag(np.diag(emp_cov))))
    return emp_cov, alpha


def test_graphical_lassos(global_random_seed):
    """Test the graphical lasso solvers."""
    # Sample data from a sparse multivariate normal
    dim = 10
    n_samples = 100
    random_state = check_random_state(global_random_seed)
    prec = make_sparse_spd_matrix(dim, alpha=0.95, random_state=random_state)
    cov = linalg.inv(prec)
    X = random_state.multivariate_normal(np.zeros(dim), cov, size=n_samples)
    emp_cov = empirical_covariance(X)

    for alpha in (0.0, 0.1, 0.25):
        covs = dict()
        icovs = dict()
        for method in ("cd", "lars"):
            cov_, icov_, costs = graphical_lasso(
                emp_cov,
                return_costs=True,
                alpha=alpha,
                mode=method,
                tol=1e-7,
                enet_tol=1e-11,
                max_iter=100,
            )
            covs[method] = cov_
            icovs[method] = icov_
            costs, dual_gap = np.array(costs).T
            # Check that the costs always decrease (doesn't hold if alpha == 0)
            if not alpha == 0:
                # use 1e-10 since the cost can be exactly 0
                assert_array_less(np.diff(costs), 1e-10)
        # Check that the 2 approaches give similar results
        assert_allclose(covs["cd"], covs["lars"], atol=2e-3)
        assert_allclose(icovs["cd"], icovs["lars"], atol=2e-3)

    # Smoke test the estimator
    model = GraphicalLasso(alpha=0.25, tol=1e-7, enet_tol=1e-11, max_iter=100).fit(X)
    model.score(X)
    assert_allclose(model.covariance_, covs["cd"], rtol=1e-6)

    # For a centered matrix, assume_centered could be chosen True or False
    # Check that this returns indeed the same result for centered data
    Z = X - X.mean(0)
    precs = list()
    for assume_centered in (False, True):
        prec_ = GraphicalLasso(assume_centered=assume_centered).fit(Z).precision_
        precs.append(prec_)
    assert_array_almost_equal(precs[0], precs[1])


def test_graphical_lasso_when_alpha_equals_0(global_random_seed):
    """Test graphical_lasso's early return condition when alpha=0."""
    X = np.random.RandomState(global_random_seed).randn(100, 10)
    emp_cov = empirical_covariance(X, assume_centered=True)

    model = GraphicalLasso(alpha=0, covariance="precomputed").fit(emp_cov)
    assert_allclose(model.precision_, np.linalg.inv(emp_cov))

    _, precision = graphical_lasso(emp_cov, alpha=0)
    assert_allclose(precision, np.linalg.inv(emp_cov))


@pytest.mark.parametrize("mode", ["cd", "lars"])
@pytest.mark.filterwarnings("ignore::sklearn.exceptions.ConvergenceWarning")
def test_graphical_lasso_n_iter(mode):
    X, _ = datasets.make_classification(n_samples=5_000, n_features=20, random_state=0)
    emp_cov = empirical_covariance(X)

    _, _, n_iter = graphical_lasso(
        emp_cov, 0.2, mode=mode, max_iter=2, return_n_iter=True
    )
    assert n_iter == 2


def test_graphical_lasso_iris():
    # Hard-coded solution from R glasso package for alpha=1.0
    # (need to set penalize.diagonal to FALSE)
    cov_R = np.array(
        [
            [0.68112222, 0.0000000, 0.265820, 0.02464314],
            [0.00000000, 0.1887129, 0.000000, 0.00000000],
            [0.26582000, 0.0000000, 3.095503, 0.28697200],
            [0.02464314, 0.0000000, 0.286972, 0.57713289],
        ]
    )
    icov_R = np.array(
        [
            [1.5190747, 0.000000, -0.1304475, 0.0000000],
            [0.0000000, 5.299055, 0.0000000, 0.0000000],
            [-0.1304475, 0.000000, 0.3498624, -0.1683946],
            [0.0000000, 0.000000, -0.1683946, 1.8164353],
        ]
    )
    X = datasets.load_iris().data
    emp_cov = empirical_covariance(X)
    for method in ("cd", "lars"):
        cov, icov = graphical_lasso(emp_cov, alpha=1.0, return_costs=False, mode=method)
        assert_array_almost_equal(cov, cov_R)
        assert_array_almost_equal(icov, icov_R)


def test_graph_lasso_2D():
    # Hard-coded solution from Python skggm package
    # obtained by calling `quic(emp_cov, lam=.1, tol=1e-8)`
    cov_skggm = np.array([[3.09550269, 1.186972], [1.186972, 0.57713289]])

    icov_skggm = np.array([[1.52836773, -3.14334831], [-3.14334831, 8.19753385]])
    X = datasets.load_iris().data[:, 2:]
    emp_cov = empirical_covariance(X)
    for method in ("cd", "lars"):
        cov, icov = graphical_lasso(emp_cov, alpha=0.1, return_costs=False, mode=method)
        assert_array_almost_equal(cov, cov_skggm)
        assert_array_almost_equal(icov, icov_skggm)


@pytest.mark.parametrize("method", ["cd", "lars"])
def test_graphical_lasso_iris_singular(method):
    # Small subset of rows to test the rank-deficient case
    # Need to choose samples such that none of the variances are zero
    indices = np.arange(10, 13)

    # Hard-coded solution from R glasso package for alpha=0.01
    # library(glasso)
    # X = t(array(c(
    #   5.4, 3.7, 1.5, 0.2,
    #   4.8, 3.4, 1.6, 0.2,
    #   4.8, 3. , 1.4, 0.1),
    #   dim = c(4, 3)
    # ))
    # n = nrow(X)
    # emp_cov = cov(X) * (n - 1)/n  # without Bessel correction
    # sol = glasso(emp_cov, 0.01, penalize.diagonal = FALSE)
    # # print cov_R
    # print(noquote(format(sol$w, scientific=FALSE, digits = 10)))
    cov_R = np.array(
        [
            [0.08, 0.056666662595, 0.00229729713223, 0.00153153142149],
            [0.056666662595, 0.082222222222, 0.00333333333333, 0.00222222222222],
            [0.002297297132, 0.003333333333, 0.00666666666667, 0.00009009009009],
            [0.001531531421, 0.002222222222, 0.00009009009009, 0.00222222222222],
        ]
    )
    icov_R = np.array(
        [
            [24.42244057, -16.831679593, 0.0, 0.0],
            [-16.83168201, 24.351841681, -6.206896552, -12.5],
            [0.0, -6.206896171, 153.103448276, 0.0],
            [0.0, -12.499999143, 0.0, 462.5],
        ]
    )
    X = datasets.load_iris().data[indices, :]
    emp_cov = empirical_covariance(X)
    cov, icov = graphical_lasso(emp_cov, alpha=0.01, return_costs=False, mode=method)
    assert_allclose(cov, cov_R, atol=1e-6)
    assert_allclose(icov, icov_R, atol=1e-5)


@pytest.mark.parametrize("scale", [1e-2, 1e2])
def test_graphical_lasso_cd_scale_equivariance(scale, global_random_seed):
    """Check that mode="cd" is equivariant under a rescaling of the data.

    Multiplying the data by `scale` multiplies the empirical covariance by
    `scale**2`. With alpha multiplied by `scale**2`, the covariance is multiplied by
    `scale**2`, the precision is divided by it and the number of iterations stays
    the same.

    Non-regression test: The tolerance of the coordinate descent solver used to
    depend on the scale of the data.
    """
    emp_cov, alpha = _make_emp_cov(
        n_features=20, n_samples=100, alpha_ratio=0.1, random_state=global_random_seed
    )
    cov, prec, n_iter = graphical_lasso(
        emp_cov, alpha=alpha, mode="cd", return_n_iter=True
    )
    cov_scaled, prec_scaled, n_iter_scaled = graphical_lasso(
        scale**2 * emp_cov, alpha=scale**2 * alpha, mode="cd", return_n_iter=True
    )
    assert n_iter_scaled == n_iter
    rtol = 1e-7
    assert_allclose(
        cov_scaled / scale**2, cov, rtol=rtol, atol=rtol * np.abs(cov).max()
    )
    assert_allclose(
        prec_scaled * scale**2, prec, rtol=rtol, atol=rtol * np.abs(prec).max()
    )


def test_graphical_lasso_cd_convergence_iris():
    """Check that mode="cd" converges fast with default tolerances.

    Non-regression test: The tolerance of the coordinate descent solver used to be
    too loose compared to `tol`. The iterations then made no progress while the dual
    gap was still larger than `tol`.
    """
    emp_cov = empirical_covariance(datasets.load_iris().data)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        _, _, costs, n_iter = graphical_lasso(
            emp_cov, alpha=0.1, mode="cd", return_costs=True, return_n_iter=True
        )
    assert n_iter <= 5
    assert abs(costs[-1][1]) < 1e-4


@pytest.mark.parametrize("enet_tol", [1e-12, 1e-4, np.inf])
def test_graphical_lasso_cd_enet_tol_upper_bound(enet_tol, monkeypatch):
    """Check that enet_tol is an upper bound for the tolerance of the CD solver."""
    cd_tols = []

    def enet_coordinate_descent_gram(**kwargs):
        cd_tols.append(kwargs["tol"])
        return cd_fast.enet_coordinate_descent_gram(**kwargs)

    monkeypatch.setattr(
        _graph_lasso,
        "cd_fast",
        SimpleNamespace(enet_coordinate_descent_gram=enet_coordinate_descent_gram),
    )
    emp_cov = empirical_covariance(datasets.load_iris().data)
    graphical_lasso(emp_cov, alpha=0.1, mode="cd", enet_tol=enet_tol)

    assert len(cd_tols) > 0
    assert np.all(np.isfinite(cd_tols))
    assert np.max(cd_tols) <= enet_tol
    if enet_tol == 1e-12:
        # The tolerance derived from tol is much larger.
        assert np.max(cd_tols) == enet_tol


def test_graphical_lasso_lars_solves_lasso(global_random_seed):
    """Check that mode="lars" and mode="cd" agree for small alpha.

    Non-regression test: mode="lars" used to solve the lasso problem of each column
    by least angle regression without the lasso modification. This is not the lasso
    solution if a coefficient changes its sign along the regularization path, which
    is more likely for small alpha.
    """
    emp_cov, alpha = _make_emp_cov(
        n_features=20, n_samples=100, alpha_ratio=0.005, random_state=global_random_seed
    )
    params = dict(alpha=alpha, tol=1e-8, max_iter=100)
    cov_cd, prec_cd = graphical_lasso(emp_cov, mode="cd", **params)
    cov_lars, prec_lars = graphical_lasso(emp_cov, mode="lars", **params)
    rtol = 1e-6
    assert_allclose(cov_lars, cov_cd, rtol=rtol, atol=rtol * np.abs(cov_cd).max())
    assert_allclose(prec_lars, prec_cd, rtol=rtol, atol=rtol * np.abs(prec_cd).max())


@pytest.mark.parametrize("seed", [22, 75])
def test_graphical_lasso_cd_no_stalling(seed):
    """Check that mode="cd" does not stall at a dual gap slightly above tol.

    Non-regression test: For these data, the coordinate descent solver accepted its
    warm start for every column such that the dual gap stayed at about -1.1e-4 and
    -1.7e-4, respectively, which is larger than tol=1e-4 in absolute value.
    """
    emp_cov, alpha = _make_emp_cov(
        n_features=20, n_samples=100, alpha_ratio=0.3, random_state=seed
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        _, _, n_iter = graphical_lasso(
            emp_cov, alpha=alpha, mode="cd", return_n_iter=True
        )
    assert n_iter <= 10


@pytest.mark.filterwarnings("error::sklearn.exceptions.ConvergenceWarning")
def test_graphical_lasso_cd_no_inner_convergence_warning():
    """Check that mode="cd" does not warn if only the inner solver hits max_iter.

    For these data, coordinate descent does not reach its tolerance within its
    maximum number of iterations for several columns, while the graphical lasso
    itself converges.
    """
    emp_cov, alpha = _make_emp_cov(
        n_features=20, n_samples=100, alpha_ratio=0.01, random_state=10
    )
    _, _, costs, n_iter = graphical_lasso(
        emp_cov,
        alpha=alpha,
        mode="cd",
        max_iter=20,
        return_costs=True,
        return_n_iter=True,
    )
    assert n_iter < 20
    assert abs(costs[-1][1]) < 1e-4


def test_graphical_lasso_cv(global_random_seed):
    # Sample data from a sparse multivariate normal
    dim = 5
    n_samples = 20
    random_state = np.random.RandomState(global_random_seed)
    prec = make_sparse_spd_matrix(dim, alpha=0.96, random_state=random_state)
    cov = linalg.inv(prec)
    X = random_state.multivariate_normal(np.zeros(dim), cov, size=n_samples)
    # Capture stdout, to smoke test the verbose mode
    orig_stdout = sys.stdout
    try:
        sys.stdout = StringIO()
        # We need verbose very high so that Parallel prints on stdout
        GraphicalLassoCV(verbose=100, alphas=5, tol=1e-1).fit(X)
    finally:
        sys.stdout = orig_stdout


@pytest.mark.parametrize("alphas_container_type", ["list", "tuple", "array"])
def test_graphical_lasso_cv_alphas_iterable(alphas_container_type):
    """Check that we can pass an array-like to `alphas`.

    Non-regression test for:
    https://github.com/scikit-learn/scikit-learn/issues/22489
    """
    true_cov = np.array(
        [
            [0.8, 0.0, 0.2, 0.0],
            [0.0, 0.4, 0.0, 0.0],
            [0.2, 0.0, 0.3, 0.1],
            [0.0, 0.0, 0.1, 0.7],
        ]
    )
    rng = np.random.RandomState(0)
    X = rng.multivariate_normal(mean=[0, 0, 0, 0], cov=true_cov, size=200)
    alphas = _convert_container([0.02, 0.03], alphas_container_type)
    GraphicalLassoCV(alphas=alphas, tol=1e-1, n_jobs=1).fit(X)


@pytest.mark.parametrize(
    "alphas,err_type,err_msg",
    [
        ([-0.02, 0.03], ValueError, "must be > 0"),
        ([0, 0.03], ValueError, "must be > 0"),
        (["not_number", 0.03], TypeError, "must be an instance of float"),
    ],
)
def test_graphical_lasso_cv_alphas_invalid_array(alphas, err_type, err_msg):
    """Check that if an array-like containing a value
    outside of (0, inf] is passed to `alphas`, a ValueError is raised.
    Check if a string is passed, a TypeError is raised.
    """
    true_cov = np.array(
        [
            [0.8, 0.0, 0.2, 0.0],
            [0.0, 0.4, 0.0, 0.0],
            [0.2, 0.0, 0.3, 0.1],
            [0.0, 0.0, 0.1, 0.7],
        ]
    )
    rng = np.random.RandomState(0)
    X = rng.multivariate_normal(mean=[0, 0, 0, 0], cov=true_cov, size=200)

    with pytest.raises(err_type, match=err_msg):
        GraphicalLassoCV(alphas=alphas, tol=1e-1, n_jobs=1).fit(X)


def test_graphical_lasso_cv_scores(global_random_seed):
    splits = 4
    n_alphas = 5
    n_refinements = 3
    true_cov = np.array(
        [
            [0.8, 0.0, 0.2, 0.0],
            [0.0, 0.4, 0.0, 0.0],
            [0.2, 0.0, 0.3, 0.1],
            [0.0, 0.0, 0.1, 0.7],
        ]
    )
    rng = np.random.RandomState(global_random_seed)
    X = rng.multivariate_normal(mean=[0, 0, 0, 0], cov=true_cov, size=200)
    cov = GraphicalLassoCV(cv=splits, alphas=n_alphas, n_refinements=n_refinements).fit(
        X
    )

    _assert_graphical_lasso_cv_scores(
        cov=cov,
        n_splits=splits,
        n_refinements=n_refinements,
        n_alphas=n_alphas,
    )


@config_context(enable_metadata_routing=True)
def test_graphical_lasso_cv_scores_with_routing(global_random_seed):
    """Check that `GraphicalLassoCV` internally dispatches metadata to
    the splitter.
    """
    splits = 5
    n_alphas = 5
    n_refinements = 3
    true_cov = np.array(
        [
            [0.8, 0.0, 0.2, 0.0],
            [0.0, 0.4, 0.0, 0.0],
            [0.2, 0.0, 0.3, 0.1],
            [0.0, 0.0, 0.1, 0.7],
        ]
    )
    rng = np.random.RandomState(global_random_seed)
    X = rng.multivariate_normal(mean=[0, 0, 0, 0], cov=true_cov, size=300)
    n_samples = X.shape[0]
    groups = rng.randint(0, 5, n_samples)
    params = {"groups": groups}
    cv = GroupKFold(n_splits=splits)
    cv.set_split_request(groups=True)

    cov = GraphicalLassoCV(cv=cv, alphas=n_alphas, n_refinements=n_refinements).fit(
        X, **params
    )

    _assert_graphical_lasso_cv_scores(
        cov=cov,
        n_splits=splits,
        n_refinements=n_refinements,
        n_alphas=n_alphas,
    )


def _assert_graphical_lasso_cv_scores(cov, n_splits, n_refinements, n_alphas):
    cv_results = cov.cv_results_
    # alpha and one for each split

    total_alphas = n_refinements * n_alphas + 1
    keys = ["alphas"]
    split_keys = [f"split{i}_test_score" for i in range(n_splits)]
    for key in keys + split_keys:
        assert key in cv_results
        assert len(cv_results[key]) == total_alphas

    cv_scores = np.asarray([cov.cv_results_[key] for key in split_keys])
    expected_mean = cv_scores.mean(axis=0)
    expected_std = cv_scores.std(axis=0)

    assert_allclose(cov.cv_results_["mean_test_score"], expected_mean)
    assert_allclose(cov.cv_results_["std_test_score"], expected_std)
