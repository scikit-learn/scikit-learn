"""
Kernel Density Estimation
"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import itertools
from numbers import Integral, Real

import numpy as np
from scipy.linalg import LinAlgError, cholesky, solve_triangular
from scipy.special import gammainc

from sklearn.base import BaseEstimator, _fit_context
from sklearn.neighbors._ball_tree import BallTree
from sklearn.neighbors._base import VALID_METRICS
from sklearn.neighbors._kd_tree import KDTree
from sklearn.utils import check_random_state
from sklearn.utils._param_validation import Interval, StrOptions
from sklearn.utils.extmath import row_norms
from sklearn.utils.validation import (
    _check_sample_weight,
    check_is_fitted,
    validate_data,
)

VALID_KERNELS = [
    "gaussian",
    "tophat",
    "epanechnikov",
    "exponential",
    "linear",
    "cosine",
]

TREE_DICT = {"ball_tree": BallTree, "kd_tree": KDTree}


def _is_euclidean_metric(metric, metric_params):
    """Return whether `(metric, metric_params)` corresponds to Euclidean distance."""
    if metric in ("euclidean", "l2"):
        return True
    if metric in ("minkowski", "p"):
        return metric_params.get("p", 2) == 2 and metric_params.get("w") is None
    return False


# TODO: implement a brute force version for testing purposes
# TODO: create a density estimation base class?
class KernelDensity(BaseEstimator):
    """Kernel Density Estimation.

    Read more in the :ref:`User Guide <kernel_density>`.

    Parameters
    ----------
    bandwidth : float or {"scott", "silverman"}, default=1.0
        The bandwidth of the kernel. If `bandwidth` is a float, it defines
        the isotropic bandwidth directly in the units of `metric`. If
        `bandwidth` is `"scott"` or `"silverman"`, a multivariate bandwidth
        matrix `bandwidth_ ** 2 * cov(X)` is estimated from the data
        covariance (similar to :class:`scipy.stats.gaussian_kde`); this
        requires Euclidean distance.

        .. versionchanged:: 1.11
            `"scott"` and `"silverman"` now scale by the data covariance
            matrix (`bandwidth_matrix_`) and require Euclidean distance.

    algorithm : {'kd_tree', 'ball_tree', 'auto'}, default='auto'
        The tree algorithm to use.

    kernel : {'gaussian', 'tophat', 'epanechnikov', 'exponential', 'linear', \
                 'cosine'}, default='gaussian'
        The kernel to use.

    metric : str, default='euclidean'
        Metric to use for distance computation. See the
        documentation of `scipy.spatial.distance
        <https://docs.scipy.org/doc/scipy/reference/spatial.distance.html>`_ and
        the metrics listed in
        :class:`~sklearn.metrics.pairwise.distance_metrics` for valid metric
        values.

        Not all metrics are valid with all algorithms: refer to the
        documentation of :class:`BallTree` and :class:`KDTree`. Note that the
        normalization of the density output is correct only for the Euclidean
        distance metric.

    atol : float, default=0
        The desired absolute tolerance of the result.  A larger tolerance will
        generally lead to faster execution.

    rtol : float, default=0
        The desired relative tolerance of the result.  A larger tolerance will
        generally lead to faster execution.

    breadth_first : bool, default=True
        If true (default), use a breadth-first approach to the problem.
        Otherwise use a depth-first approach.

    leaf_size : int, default=40
        Specify the leaf size of the underlying tree.  See :class:`BallTree`
        or :class:`KDTree` for details.

    metric_params : dict, default=None
        Additional parameters to be passed to the tree for use with the
        metric.  For more information, see the documentation of
        :class:`BallTree` or :class:`KDTree`.

    Attributes
    ----------
    n_features_in_ : int
        Number of features seen during :term:`fit`.

    tree_ : ``BinaryTree`` instance
        The tree algorithm for fast generalized N-point problems.

    feature_names_in_ : ndarray of shape (`n_features_in_`,)
        Names of features seen during :term:`fit`. Defined only when `X`
        has feature names that are all strings.

    bandwidth_ : float
        Value of the bandwidth when `bandwidth` is a float, or the
        dimensionless scaling factor estimated by the `"scott"` or
        `"silverman"` method (which multiplies the matrix square root or
        Cholesky factor of the data covariance matrix).

        .. versionadded:: 1.0

        .. versionchanged:: 1.11
            For `"scott"` and `"silverman"`, `bandwidth_` is now applied
            together with the data covariance matrix (see `bandwidth_matrix_`).

    bandwidth_matrix_ : ndarray of shape (n_features, n_features) or None
        Symmetric positive-definite bandwidth matrix
        `bandwidth_ ** 2 * cov(X)` estimated when `bandwidth` is `"scott"`
        or `"silverman"`, where `cov(X)` is the (weighted, `ddof=0`) sample
        covariance matrix. `None` when `bandwidth` is a float.

        .. versionadded:: 1.11

    See Also
    --------
    sklearn.neighbors.KDTree : K-dimensional tree for fast generalized N-point
        problems.
    sklearn.neighbors.BallTree : Ball tree for fast generalized N-point
        problems.

    Examples
    --------
    Compute a gaussian kernel density estimate with a fixed bandwidth.

    >>> from sklearn.neighbors import KernelDensity
    >>> import numpy as np
    >>> rng = np.random.RandomState(42)
    >>> X = rng.random_sample((100, 3))
    >>> kde = KernelDensity(kernel='gaussian', bandwidth=0.5).fit(X)
    >>> log_density = kde.score_samples(X[:3])
    >>> log_density
    array([-1.52955942, -1.51462041, -1.60244657])
    """

    _parameter_constraints: dict = {
        "bandwidth": [
            Interval(Real, 0, None, closed="neither"),
            StrOptions({"scott", "silverman"}),
        ],
        "algorithm": [StrOptions(set(TREE_DICT.keys()) | {"auto"})],
        "kernel": [StrOptions(set(VALID_KERNELS))],
        "metric": [
            StrOptions(
                set(itertools.chain(*[VALID_METRICS[alg] for alg in TREE_DICT.keys()]))
            )
        ],
        "atol": [Interval(Real, 0, None, closed="left")],
        "rtol": [Interval(Real, 0, None, closed="left")],
        "breadth_first": ["boolean"],
        "leaf_size": [Interval(Integral, 1, None, closed="left")],
        "metric_params": [None, dict],
    }

    def __init__(
        self,
        *,
        bandwidth=1.0,
        algorithm="auto",
        kernel="gaussian",
        metric="euclidean",
        atol=0,
        rtol=0,
        breadth_first=True,
        leaf_size=40,
        metric_params=None,
    ):
        self.algorithm = algorithm
        self.bandwidth = bandwidth
        self.kernel = kernel
        self.metric = metric
        self.atol = atol
        self.rtol = rtol
        self.breadth_first = breadth_first
        self.leaf_size = leaf_size
        self.metric_params = metric_params

    def _choose_algorithm(self, algorithm, metric):
        # given the algorithm string + metric string, choose the optimal
        # algorithm to compute the result.
        if algorithm == "auto":
            # use KD Tree if possible
            if metric in KDTree.valid_metrics:
                return "kd_tree"
            elif metric in BallTree.valid_metrics:
                return "ball_tree"
        else:  # kd_tree or ball_tree
            if metric not in TREE_DICT[algorithm].valid_metrics:
                raise ValueError(
                    "invalid metric for {0}: '{1}'".format(TREE_DICT[algorithm], metric)
                )
            return algorithm

    @_fit_context(
        # KernelDensity.metric is not validated yet
        prefer_skip_nested_validation=False
    )
    def fit(self, X, y=None, sample_weight=None):
        """Fit the Kernel Density model on the data.

        Parameters
        ----------
        X : array-like of shape (n_samples, n_features)
            List of n_features-dimensional data points.  Each row
            corresponds to a single data point.

        y : None
            Ignored. This parameter exists only for compatibility with
            :class:`~sklearn.pipeline.Pipeline`.

        sample_weight : array-like of shape (n_samples,), default=None
            List of sample weights attached to the data X.
            Follows frequency-weight semantics: integer weights are equivalent
            to repeating samples. Consequently, `"scott"` and `"silverman"` use
            `sum(sample_weight)` as the effective sample size and are not
            invariant to weight scaling (for example, normalized weights
            summing to 1 yield an effective sample size of 1), whereas fixed
            float `bandwidth` is scale-invariant.

        Returns
        -------
        self : object
            Returns the instance itself.
        """
        algorithm = self._choose_algorithm(self.algorithm, self.metric)

        kwargs = self.metric_params
        if kwargs is None:
            kwargs = {}

        if isinstance(self.bandwidth, str) and not _is_euclidean_metric(
            self.metric, kwargs
        ):
            raise ValueError(
                f"bandwidth={self.bandwidth!r} is only supported with Euclidean "
                f"distance; got metric={self.metric!r} with "
                f"metric_params={self.metric_params!r}."
            )

        X = validate_data(self, X, order="C", dtype=np.float64)

        if sample_weight is not None:
            sample_weight = _check_sample_weight(
                sample_weight, X, dtype=np.float64, ensure_non_negative=True
            )
            # Zero-weighted samples do not contribute to density, covariance, or
            # sampling; filtering them avoids log(0) warnings in BinaryTree and
            # 0/0 NaN centroids in BallTree
            positive_mask = sample_weight > 0
            if not np.all(positive_mask):
                X = X[positive_mask]
                sample_weight = sample_weight[positive_mask]
            n_effective_samples = sample_weight.sum()
        else:
            n_effective_samples = X.shape[0]

        if isinstance(self.bandwidth, str):
            if self.bandwidth == "scott":
                bandwidth = n_effective_samples ** (-1 / (X.shape[1] + 4))
            elif self.bandwidth == "silverman":
                bandwidth = (n_effective_samples * (X.shape[1] + 2) / 4) ** (
                    -1 / (X.shape[1] + 4)
                )

            # The formula is:
            #   1 / (sum(w_i) * |H|^{1/2}) * sum_i [ w_i * K(H^{-1/2} (x - x_i)) ],
            # where H = bandwidth_^2 * cov(X) is the bandwidth matrix and
            # `self._cho_cov` is the lower Cholesky factor of cov(X).
            singular_err_msg = (
                "The data covariance matrix is singular (e.g. n_samples <= "
                "n_features, constant features, or collinear features). "
                "Consider removing constant features, applying "
                "dimensionality reduction (e.g. PCA), or passing a numeric "
                "bandwidth."
            )
            if X.shape[0] <= X.shape[1]:
                raise LinAlgError(singular_err_msg)

            # Use ddof=0 so integer sample weights match repeated samples and
            # fractional weights with sum(sample_weight) <= 1 remain valid
            cov = np.atleast_2d(np.cov(X.T, aweights=sample_weight, ddof=0))
            try:
                cho_cov = cholesky(cov, lower=True)
            except LinAlgError as e:
                raise LinAlgError(singular_err_msg) from e
            mean = np.average(X, axis=0, weights=sample_weight)
            log_det_cho_cov = np.sum(np.log(np.diag(cho_cov)))
            bandwidth_matrix = bandwidth**2 * cov
            # Center and scale data by cov^{-1/2} before passing to the tree;
            # the scalar factor `bandwidth_` is applied by the tree
            X_tree = solve_triangular(cho_cov, (X - mean).T, lower=True).T
        else:
            bandwidth = self.bandwidth
            bandwidth_matrix = None
            cho_cov = None
            log_det_cho_cov = None
            mean = None
            X_tree = X

        tree = TREE_DICT[algorithm](
            X_tree,
            metric=self.metric,
            leaf_size=self.leaf_size,
            sample_weight=sample_weight,
            **kwargs,
        )

        self.bandwidth_ = bandwidth
        self.bandwidth_matrix_ = bandwidth_matrix
        self._cho_cov = cho_cov
        self._log_det_cho_cov = log_det_cho_cov
        self._mean = mean
        self.tree_ = tree
        return self

    def score_samples(self, X):
        """Compute the log-likelihood of each sample under the model.

        Parameters
        ----------
        X : array-like of shape (n_samples, n_features)
            An array of points to query.  Last dimension should match dimension
            of training data (n_features).

        Returns
        -------
        density : ndarray of shape (n_samples,)
            Log-likelihood of each sample in `X`. These are normalized to be
            probability densities, so values will be low for high-dimensional
            data.
        """
        check_is_fitted(self, "tree_")
        # The returned density is normalized to the number of points (and by
        # |cov|^{1/2} when whitened). For it to be a probability, we must scale
        # it; for this reason we also scale atol.
        X = validate_data(self, X, order="C", dtype=np.float64, reset=False)
        if self.tree_.sample_weight is None:
            N = self.tree_.data.shape[0]
        else:
            N = self.tree_.sum_weight

        atol_N = self.atol * N
        if self._cho_cov is not None:
            X = solve_triangular(self._cho_cov, (X - self._mean).T, lower=True).T
            if atol_N > 0:
                atol_N = np.exp(np.log(atol_N) + self._log_det_cho_cov)

        log_density = self.tree_.kernel_density(
            X,
            h=self.bandwidth_,
            kernel=self.kernel,
            atol=atol_N,
            rtol=self.rtol,
            breadth_first=self.breadth_first,
            return_log=True,
        )

        # Normalize by N (and by |cov|^{1/2} when data was whitened)
        log_density -= np.log(N)
        if self._cho_cov is not None:
            log_density -= self._log_det_cho_cov
        return log_density

    def score(self, X, y=None):
        """Compute the total log-likelihood under the model.

        Parameters
        ----------
        X : array-like of shape (n_samples, n_features)
            List of n_features-dimensional data points.  Each row
            corresponds to a single data point.

        y : None
            Ignored. This parameter exists only for compatibility with
            :class:`~sklearn.pipeline.Pipeline`.

        Returns
        -------
        logprob : float
            Total log-likelihood of the data in X. This is normalized to be a
            probability density, so the value will be low for high-dimensional
            data.
        """
        return np.sum(self.score_samples(X))

    def sample(self, n_samples=1, random_state=None):
        """Generate random samples from the model.

        Currently, this is implemented only for gaussian and tophat kernels.

        Parameters
        ----------
        n_samples : int, default=1
            Number of samples to generate.

        random_state : int, RandomState instance or None, default=None
            Determines random number generation used to generate
            random samples. Pass an int for reproducible results
            across multiple function calls.
            See :term:`Glossary <random_state>`.

        Returns
        -------
        X : array-like of shape (n_samples, n_features)
            List of samples.
        """
        check_is_fitted(self, "tree_")
        # TODO: implement sampling for other valid kernel shapes
        if self.kernel not in ["gaussian", "tophat"]:
            raise NotImplementedError()

        data = np.asarray(self.tree_.data)

        rng = check_random_state(random_state)
        u = rng.uniform(0, 1, size=n_samples)
        if self.tree_.sample_weight is None:
            i = (u * data.shape[0]).astype(np.int64)
        else:
            cumsum_weight = np.cumsum(np.asarray(self.tree_.sample_weight))
            sum_weight = cumsum_weight[-1]
            i = np.searchsorted(cumsum_weight, u * sum_weight)

        if self.kernel == "gaussian":
            if self._cho_cov is None:
                return np.atleast_2d(rng.normal(data[i], self.bandwidth_))
            # Transform selected whitened samples and normal draws together with
            # the already-computed Cholesky factor; this avoids a redundant
            # matrix decomposition, keeps draws deterministic (unique Cholesky
            # factor), and scales with n_samples (rather than n_train)
            norm = rng.normal(scale=self.bandwidth_, size=(n_samples, data.shape[1]))
            return self._mean + (data[i] + norm) @ self._cho_cov.T

        elif self.kernel == "tophat":
            # we first draw points from a d-dimensional normal distribution,
            # then use an incomplete gamma function to map them to a uniform
            # d-dimensional tophat distribution.
            dim = data.shape[1]
            X = rng.normal(size=(n_samples, dim))
            s_sq = row_norms(X, squared=True)
            correction = (
                gammainc(0.5 * dim, 0.5 * s_sq) ** (1.0 / dim)
                * self.bandwidth_
                / np.sqrt(s_sq)
            )
            perturbation = X * correction[:, np.newaxis]
            if self._cho_cov is None:
                return data[i] + perturbation
            return self._mean + (data[i] + perturbation) @ self._cho_cov.T
