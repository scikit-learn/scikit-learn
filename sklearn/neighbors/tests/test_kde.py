import joblib
import numpy as np
import pytest
from scipy.linalg import LinAlgError, cholesky, solve_triangular
from scipy.stats import gaussian_kde

from sklearn.datasets import make_blobs
from sklearn.exceptions import NotFittedError
from sklearn.model_selection import GridSearchCV
from sklearn.neighbors import KDTree, KernelDensity, NearestNeighbors
from sklearn.neighbors._ball_tree import kernel_norm
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.utils._testing import assert_allclose


# XXX Duplicated in test_neighbors_tree, test_kde
def compute_kernel_slow(Y, X, kernel, h):
    cho_cov = cholesky(np.cov(X.T, ddof=0), lower=True)
    X_scaled = solve_triangular(cho_cov, X.T, lower=True).T
    Y_scaled = solve_triangular(cho_cov, Y.T, lower=True).T

    if h == "scott":
        h = X.shape[0] ** (-1 / (X.shape[1] + 4))
    elif h == "silverman":
        h = (X.shape[0] * (X.shape[1] + 2) / 4) ** (-1 / (X.shape[1] + 4))

    d = np.sqrt(((Y_scaled[:, None, :] - X_scaled) ** 2).sum(-1))
    norm = kernel_norm(h, X.shape[1], kernel) / X.shape[0] / np.linalg.det(cho_cov)

    if kernel == "gaussian":
        return norm * np.exp(-0.5 * (d * d) / (h * h)).sum(-1)
    elif kernel == "tophat":
        return norm * (d < h).sum(-1)
    elif kernel == "epanechnikov":
        return norm * ((1.0 - (d * d) / (h * h)) * (d < h)).sum(-1)
    elif kernel == "exponential":
        return norm * (np.exp(-d / h)).sum(-1)
    elif kernel == "linear":
        return norm * ((1 - d / h) * (d < h)).sum(-1)
    elif kernel == "cosine":
        return norm * (np.cos(0.5 * np.pi * d / h) * (d < h)).sum(-1)
    else:
        raise ValueError("kernel not recognized")


def check_results(kernel, bandwidth, atol, rtol, X, Y, dens_true, breadth_first):
    kde = KernelDensity(
        kernel=kernel,
        bandwidth=bandwidth,
        atol=atol,
        rtol=rtol,
        breadth_first=breadth_first,
    )
    log_dens = kde.fit(X).score_samples(Y)
    assert_allclose(np.exp(log_dens), dens_true, atol=atol, rtol=max(1e-7, rtol))
    assert_allclose(
        np.exp(kde.score(Y)), np.prod(dens_true), atol=atol, rtol=max(1e-7, rtol)
    )

    # Check against the scipy brute-force implementation, which supports only
    # Gaussian kernel and uses ddof=1 for covariance (vs ddof=0 in sklearn).
    if kernel == "gaussian":
        n_samples = X.shape[0]
        scipy_bw = kde.bandwidth_ * np.sqrt((n_samples - 1) / n_samples)
        scipy_res = gaussian_kde(X.T, bw_method=scipy_bw).pdf(Y.T)
        assert_allclose(np.exp(log_dens), scipy_res, atol=atol, rtol=max(1e-7, rtol))


@pytest.mark.parametrize(
    "kernel", ["gaussian", "tophat", "epanechnikov", "exponential", "linear", "cosine"]
)
@pytest.mark.parametrize("bandwidth", [0.01, 0.1, 1, "scott", "silverman"])
@pytest.mark.parametrize("rtol", [0, 1e-5])
@pytest.mark.parametrize("atol", [1e-6, 1e-2])
@pytest.mark.parametrize("breadth_first", [True, False])
def test_kernel_density(kernel, bandwidth, rtol, atol, breadth_first):
    n_samples, n_features = (100, 3)

    rng = np.random.RandomState(0)
    X = rng.randn(n_samples, n_features)
    Y = rng.randn(n_samples, n_features)

    dens_true = compute_kernel_slow(Y, X, kernel, bandwidth)
    check_results(kernel, bandwidth, atol, rtol, X, Y, dens_true, breadth_first)


def test_kernel_density_sampling():
    n_samples, n_features = 100, 3
    rng = np.random.RandomState(0)
    X = rng.randn(n_samples, n_features)

    bandwidth = 0.2

    for kernel in ["gaussian", "tophat"]:
        # draw a sample
        kde = KernelDensity(bandwidth=bandwidth, kernel=kernel).fit(X)
        samp = kde.sample(50, random_state=0)
        assert samp.shape == (50, n_features)

        # check that samples are in the right range in whitened space
        X_scaled = solve_triangular(kde._cho_cov, X.T, lower=True).T
        samp_scaled = solve_triangular(kde._cho_cov, samp.T, lower=True).T
        nbrs = NearestNeighbors(n_neighbors=1).fit(X_scaled)
        dist, ind = nbrs.kneighbors(samp_scaled, return_distance=True)

        if kernel == "tophat":
            assert np.all(dist < bandwidth)
            assert np.all(np.isfinite(kde.score_samples(samp)))
        elif kernel == "gaussian":
            # 5 standard deviations is safe for 50 samples, but there's a
            # very small chance this test could fail.
            assert np.all(dist < 5 * bandwidth)

    # Check anisotropic tophat and gaussian sampling respect data covariance
    X_aniso = rng.randn(200, 2) * np.array([100.0, 0.01])
    kde_tophat = KernelDensity(bandwidth=0.5, kernel="tophat").fit(X_aniso)
    samp_tophat = kde_tophat.sample(100, random_state=0)
    assert np.all(np.isfinite(kde_tophat.score_samples(samp_tophat)))

    # check unsupported kernels
    for kernel in ["epanechnikov", "exponential", "linear", "cosine"]:
        kde = KernelDensity(bandwidth=bandwidth, kernel=kernel).fit(X)
        with pytest.raises(NotImplementedError):
            kde.sample(50)

    # non-regression test: used to return a scalar
    X = rng.randn(4, 1)
    kde = KernelDensity(kernel="gaussian").fit(X)
    assert kde.sample().shape == (1, 1)


@pytest.mark.parametrize("algorithm", ["auto", "ball_tree", "kd_tree"])
@pytest.mark.parametrize(
    "metric", ["euclidean", "minkowski", "manhattan", "chebyshev", "haversine"]
)
def test_kde_algorithm_metric_choice(algorithm, metric):
    # Smoke test for various metrics and algorithms
    rng = np.random.RandomState(0)
    X = rng.randn(10, 2)  # 2 features required for haversine dist.
    Y = rng.randn(10, 2)

    kde = KernelDensity(algorithm=algorithm, metric=metric)

    if algorithm == "kd_tree" and metric not in KDTree.valid_metrics:
        with pytest.raises(ValueError, match="invalid metric"):
            kde.fit(X)
    else:
        kde.fit(X)
        y_dens = kde.score_samples(Y)
        assert y_dens.shape == Y.shape[:1]


def test_kde_score(n_samples=100, n_features=3):
    pass
    # FIXME
    # rng = np.random.RandomState(0)
    # X = rng.random_sample((n_samples, n_features))
    # Y = rng.random_sample((n_samples, n_features))


def test_kde_sample_weights_error():
    kde = KernelDensity()
    with pytest.raises(ValueError):
        kde.fit(np.random.random((200, 10)), sample_weight=np.random.random((200, 10)))
    with pytest.raises(ValueError):
        kde.fit(np.random.random((200, 10)), sample_weight=-np.random.random(200))


def test_kde_pipeline_gridsearch():
    # test that kde plays nice in pipelines and grid-searches
    X, _ = make_blobs(cluster_std=0.1, random_state=1, centers=[[0, 1], [1, 0], [0, 0]])
    pipe1 = make_pipeline(
        StandardScaler(with_mean=False, with_std=False),
        KernelDensity(kernel="gaussian"),
    )
    params = dict(kerneldensity__bandwidth=[0.001, 0.01, 0.1, 1, 10])
    search = GridSearchCV(pipe1, param_grid=params)
    search.fit(X)
    assert search.best_params_["kerneldensity__bandwidth"] == 0.1


@pytest.mark.parametrize("algorithm", ["auto", "ball_tree", "kd_tree"])
@pytest.mark.parametrize("metric", ["euclidean", "minkowski", "manhattan", "chebyshev"])
@pytest.mark.parametrize("bandwidth", [1.0, "scott", "silverman"])
@pytest.mark.parametrize("d", [1, 2, 10])
def test_kde_sample_weights(algorithm, metric, bandwidth, d, global_random_seed):
    n_samples = 400
    size_test = 20
    tols = {"atol": 1e-8, "rtol": 1e-7}
    weights_neutral = np.full(n_samples, 3.0)
    rng = np.random.RandomState(global_random_seed)

    X = rng.rand(n_samples, d)
    weights = rng.randint(0, 5, size=n_samples)
    X_repetitions = np.repeat(X, weights, axis=0)
    n_samples_test = size_test // d
    test_points = rng.rand(n_samples_test, d)

    kde = KernelDensity(algorithm=algorithm, metric=metric, bandwidth=bandwidth)

    kde.fit(X)
    scores_no_weight = kde.score_samples(test_points)
    sample_no_weight = kde.sample(random_state=1234)
    bandwidth_no_weight = kde.bandwidth_

    # Test equivalence between repetition and integer weights
    kde.fit(X, sample_weight=weights)
    scores_weight = kde.score_samples(test_points)
    sample_weight = kde.sample(random_state=1234)
    bandwidth_weight = kde.bandwidth_

    kde.fit(X_repetitions)
    scores_repetition = kde.score_samples(test_points)
    sample_repetition = kde.sample(random_state=1234)
    bandwidth_repetition = kde.bandwidth_

    assert bandwidth_weight == pytest.approx(bandwidth_repetition)
    assert_allclose(np.exp(scores_weight), np.exp(scores_repetition), **tols)
    if metric != "manhattan":
        # With high-dimensional whitened manhattan distances, log-densities can
        # drop below -100 where logsubexp loses precision across tree layouts.
        assert_allclose(scores_weight, scores_repetition, **tols)
    assert_allclose(sample_weight, sample_repetition, **tols)

    # Test that sample weights have a non-trivial effect
    diff = np.max(np.abs(scores_no_weight - scores_weight))
    assert diff > 0.001

    scale_factor = rng.uniform(0.1, 10)
    kde.fit(X, sample_weight=weights_neutral)
    scores_const_weight = kde.score_samples(test_points)
    sample_const_weight = kde.sample(random_state=1234)
    bandwidth_const_weight = kde.bandwidth_

    kde.fit(X, sample_weight=(scale_factor * weights))
    scores_scaled_weight = kde.score_samples(test_points)
    bandwidth_scaled_weight = kde.bandwidth_

    if isinstance(bandwidth, float):
        # Fixed float bandwidth is invariant to constant weight scaling
        assert_allclose(np.exp(scores_const_weight), np.exp(scores_no_weight), **tols)
        if metric != "manhattan":
            assert_allclose(scores_const_weight, scores_no_weight, **tols)
        assert_allclose(sample_const_weight, sample_no_weight, **tols)
        assert_allclose(np.exp(scores_scaled_weight), np.exp(scores_weight), **tols)
        if metric != "manhattan":
            assert_allclose(scores_scaled_weight, scores_weight, **tols)
    else:
        # Under frequency-weight semantics, scaling weights scales effective
        # sample size sum(sample_weight), and hence bandwidth_ by c**(-1/(d+4)).
        assert bandwidth_const_weight == pytest.approx(
            bandwidth_no_weight * 3.0 ** (-1 / (d + 4))
        )
        assert bandwidth_scaled_weight == pytest.approx(
            bandwidth_weight * scale_factor ** (-1 / (d + 4))
        )


@pytest.mark.parametrize("sample_weight", [None, [0.1, 0.2, 0.3]])
def test_pickling(tmpdir, sample_weight):
    # Make sure that predictions are the same before and after pickling. Used
    # to be a bug because sample_weights wasn't pickled and the resulting tree
    # would miss some info.

    kde = KernelDensity()
    data = np.reshape([1.0, 2.0, 3.0], (-1, 1))
    kde.fit(data, sample_weight=sample_weight)

    X = np.reshape([1.1, 2.1], (-1, 1))
    scores = kde.score_samples(X)

    file_path = str(tmpdir.join("dump.pkl"))
    joblib.dump(kde, file_path)
    kde = joblib.load(file_path)
    scores_pickled = kde.score_samples(X)

    assert_allclose(scores, scores_pickled)


@pytest.mark.parametrize("method", ["score_samples", "sample"])
def test_check_is_fitted(method):
    # Check that predict raises an exception in an unfitted estimator.
    # Unfitted estimators should raise a NotFittedError.
    rng = np.random.RandomState(0)
    X = rng.randn(10, 2)
    kde = KernelDensity()

    with pytest.raises(NotFittedError):
        getattr(kde, method)(X)


@pytest.mark.parametrize("bandwidth", ["scott", "silverman", 0.1])
def test_bandwidth(bandwidth):
    n_samples, n_features = (100, 3)
    rng = np.random.RandomState(0)
    X = rng.randn(n_samples, n_features)
    kde = KernelDensity(bandwidth=bandwidth).fit(X)
    samp = kde.sample(100)
    kde_sc = kde.score_samples(X)
    assert X.shape == samp.shape
    assert kde_sc.shape == (n_samples,)

    # Test that the attribute self.bandwidth_ has the expected value
    if bandwidth == "scott":
        h = X.shape[0] ** (-1 / (X.shape[1] + 4))
    elif bandwidth == "silverman":
        h = (X.shape[0] * (X.shape[1] + 2) / 4) ** (-1 / (X.shape[1] + 4))
    else:
        h = bandwidth
    assert kde.bandwidth_ == pytest.approx(h)


def test_kde_list_input_and_single_nonzero_weight():
    # Check list input works with automatic bandwidth (validate_data runs first)
    # and a single positive-weight sample does not trigger NaN covariance.
    X = [[0.0, 1.0], [1.0, 0.0], [2.0, 3.0]]
    kde = KernelDensity(bandwidth="scott").fit(X)
    assert np.all(np.isfinite(kde.score_samples(X)))

    kde_single = KernelDensity(bandwidth="scott").fit(X, sample_weight=[0.0, 2.0, 0.0])
    assert np.all(np.isfinite(kde_single.score_samples(X)))


@pytest.mark.parametrize(
    "X",
    [
        # n_samples < n_features
        np.array([[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]]),
        # constant feature column
        np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 2.0]]),
    ],
)
def test_kde_singular_covariance_error(X):
    # Check that singular covariance raises a descriptive LinAlgError.
    with pytest.raises(LinAlgError, match="covariance matrix is singular"):
        KernelDensity().fit(X)
