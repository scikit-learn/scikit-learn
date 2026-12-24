"""
Robust location and covariance estimators.

Here are implemented estimators that are resistant to outliers.

"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import warnings
from numbers import Integral, Real

import numpy as np
from scipy.stats import chi2

from sklearn.base import _fit_context
from sklearn.covariance._empirical_covariance import (
    EmpiricalCovariance,
    empirical_covariance,
)
from sklearn.externals import array_api_extra as xpx
from sklearn.utils import check_array, check_random_state
from sklearn.utils._array_api import (
    _bincount,
    _is_numpy_namespace,
    _max_precision_float_dtype,
    _ravel,
    get_namespace,
    get_namespace_and_device,
)
from sklearn.utils._param_validation import Interval
from sklearn.utils.extmath import fast_logdet
from sklearn.utils.validation import validate_data


# Minimum Covariance Determinant
#   Implementing of an algorithm by Rousseeuw & Van Driessen described in
#   (A Fast Algorithm for the Minimum Covariance Determinant Estimator,
#   1999, American Statistical Association and the American Society
#   for Quality, TECHNOMETRICS)
# XXX Is this really a public function? It's not listed in the docs or
# exported by sklearn.covariance. Deprecate?
def c_step(
    X,
    n_support,
    remaining_iterations=30,
    initial_estimates=None,
    verbose=False,
    cov_computation_method=empirical_covariance,
    random_state=None,
):
    """C_step procedure described in [Rouseeuw1984]_ aiming at computing MCD.

    Parameters
    ----------
    X : array-like of shape (n_samples, n_features)
        Data set in which we look for the n_support observations whose
        scatter matrix has minimum determinant.

    n_support : int
        Number of observations to compute the robust estimates of location
        and covariance from. This parameter must be greater than
        `n_samples / 2`.

    remaining_iterations : int, default=30
        Number of iterations to perform.
        According to [Rouseeuw1999]_, two iterations are sufficient to get
        close to the minimum, and we never need more than 30 to reach
        convergence.

    initial_estimates : tuple of shape (2,), default=None
        Initial estimates of location and shape from which to run the c_step
        procedure:
        - initial_estimates[0]: an initial location estimate
        - initial_estimates[1]: an initial covariance estimate

    verbose : bool, default=False
        Verbose mode.

    cov_computation_method : callable, \
            default=:func:`sklearn.covariance.empirical_covariance`
        The function which will be used to compute the covariance.
        Must return array of shape (n_features, n_features).

    random_state : int, RandomState instance or None, default=None
        Determines the pseudo random number generator for shuffling the data.
        Pass an int for reproducible results across multiple function calls.
        See :term:`Glossary <random_state>`.

    Returns
    -------
    location : ndarray of shape (n_features,)
        Robust location estimates.

    covariance : ndarray of shape (n_features, n_features)
        Robust covariance estimates.

    support : ndarray of shape (n_samples,)
        A mask for the `n_support` observations whose scatter matrix has
        minimum determinant.

    References
    ----------
    .. [Rouseeuw1999] A Fast Algorithm for the Minimum Covariance Determinant
        Estimator, 1999, American Statistical Association and the American
        Society for Quality, TECHNOMETRICS
    """
    X = np.asarray(X)
    random_state = check_random_state(random_state)
    return _c_step(
        X,
        n_support,
        remaining_iterations=remaining_iterations,
        initial_estimates=initial_estimates,
        verbose=verbose,
        cov_computation_method=cov_computation_method,
        random_state=random_state,
    )


def _c_step(
    X,
    n_support,
    random_state,
    remaining_iterations=30,
    initial_estimates=None,
    verbose=False,
    cov_computation_method=empirical_covariance,
):
    xp, _, device = get_namespace_and_device(X)
    n_samples, n_features = X.shape
    dist = np.inf

    # Initialisation
    if initial_estimates is None:
        # compute initial robust estimates from a random subset
        support_indices = xp.asarray(
            random_state.permutation(n_samples)[:n_support], device=device
        )
    else:
        # get initial robust estimates from the function parameters
        location = initial_estimates[0]
        covariance = initial_estimates[1]
        # run a special iteration for that case (to get an initial support_indices)
        precision = xp.linalg.pinv(covariance)
        X_centered = X - location
        dist = xp.sum((X_centered @ precision) * X_centered, axis=1)
        # compute new estimates
        # TODO: use `xpx.argpartition` for all namespaces once
        # https://github.com/data-apis/array-api-extra/pull/1162 is released and
        # the vendored array-api-extra is updated.
        if _is_numpy_namespace(xp):
            support_indices = np.argpartition(dist, n_support - 1)[:n_support]
        else:
            support_indices = xp.argsort(dist)[:n_support]

    X_support = xp.take(X, support_indices, axis=0)
    location = xp.mean(X_support, axis=0)
    covariance = cov_computation_method(X_support)

    # Iterative procedure for Minimum Covariance Determinant computation
    det = float(fast_logdet(covariance))
    # If the data already has singular covariance, calculate the precision,
    # as the loop below will not be entered.
    if np.isinf(det):
        precision = xp.linalg.pinv(covariance)

    previous_det = np.inf
    while det < previous_det and remaining_iterations > 0 and not np.isinf(det):
        # save old estimates values
        previous_location = location
        previous_covariance = covariance
        previous_det = det
        previous_support_indices = support_indices
        # compute a new support_indices from the full data set mahalanobis distances
        precision = xp.linalg.pinv(covariance)
        X_centered = X - location
        dist = xp.sum((X_centered @ precision) * X_centered, axis=1)
        # compute new estimates
        # TODO: use `xpx.argpartition` for all namespaces, see above.
        if _is_numpy_namespace(xp):
            support_indices = np.argpartition(dist, n_support - 1)[:n_support]
        else:
            support_indices = xp.argsort(dist)[:n_support]
        X_support = xp.take(X, support_indices, axis=0)
        location = xp.mean(X_support, axis=0)
        covariance = cov_computation_method(X_support)
        det = float(fast_logdet(covariance))
        # update remaining iterations for early stopping
        remaining_iterations -= 1

    previous_dist = dist
    dist = xp.sum(((X - location) @ precision) * (X - location), axis=1)
    # Check if best fit already found (det => 0, logdet => -inf)
    if np.isinf(det):
        results = location, covariance, det, support_indices, dist
    # Check convergence
    # If the support did not change, the estimates are mathematically the same and
    # any difference of the determinants is numerical noise, e.g. for singular
    # covariance matrices.
    support_unchanged = np.isfinite(previous_det) and xp.all(
        xp.sort(support_indices) == xp.sort(previous_support_indices)
    )
    if np.allclose(det, previous_det) or support_unchanged:
        # c_step procedure converged
        if verbose:
            print(
                "Optimal couple (location, covariance) found before"
                " ending iterations (%d left)" % (remaining_iterations)
            )
        results = location, covariance, det, support_indices, dist
    elif det > previous_det:
        # determinant has increased (should not happen)
        warnings.warn(
            "Determinant has increased; this should not happen: "
            "log(det) > log(previous_det) (%.15f > %.15f). "
            "You may want to try with a higher value of "
            "support_fraction (current value: %.3f)."
            % (det, previous_det, n_support / n_samples),
            RuntimeWarning,
        )
        results = (
            previous_location,
            previous_covariance,
            previous_det,
            previous_support_indices,
            previous_dist,
        )

    # Check early stopping
    if remaining_iterations == 0:
        if verbose:
            print("Maximum number of iterations reached")
        results = location, covariance, det, support_indices, dist

    location, covariance, det, support_indices, dist = results
    # Convert from list of indices to boolean mask.
    support = xp.astype(_bincount(support_indices, minlength=n_samples, xp=xp), xp.bool)
    return location, covariance, det, support, dist


def _consistency_factor(n_features, alpha):
    """Multiplicative factor to make covariance estimate consistent
    at the normal distribution, as described in [Pison2002]_.

    Parameters
    ----------
    n_features : int
        Number of features.

    alpha : float
        Parameter related to the proportion of discarded points.
        This parameter must be in the range (0, 1).

    Returns
    -------
    c_alpha : float
        Scaling factor to make covariance matrix consistent.

    References
    ----------
    .. [Butler1993] R. W. Butler. P. L. Davies. M. Jhun. "Asymptotics for the
        Minimum Covariance Determinant Estimator." Ann. Statist. 21 (3)
        1385 - 1400, September, 1993. https://doi.org/10.1214/aos/1176349264]

    .. [Croux1999] Croux, C., Haesbroeck, G. "Influence Function and
        Efficiency of the Minimum Covariance Determinant Scatter Matrix
        Estimator" Journal of Multivariate Analysis 71(2) (1999) 161-190

    .. [Pison2002] Pison, G., Van Aelst, S., Willems, G., "Small sample
        corrections for LTS and MCD" Metrika 55(1) (2002) 111-123
    """
    # Formulas as in Sec 3 of Pison 2002, derived from Eq 4.2 in Croux 1999
    q_alpha = chi2.ppf(alpha, df=n_features)
    c_alpha = alpha / chi2.cdf(q_alpha, n_features + 2)
    return float(c_alpha)


def select_candidates(
    X,
    n_support,
    n_trials,
    select=1,
    n_iter=30,
    verbose=False,
    cov_computation_method=empirical_covariance,
    random_state=None,
):
    """Finds the best pure subset of observations to compute MCD from it.

    The purpose of this function is to find the best sets of n_support
    observations with respect to a minimization of their covariance
    matrix determinant. Equivalently, it removes n_samples-n_support
    observations to construct what we call a pure data set (i.e. not
    containing outliers). The list of the observations of the pure
    data set is referred to as the `support`.

    Starting from a random support, the pure data set is found by the
    c_step procedure introduced by Rousseeuw and Van Driessen in
    [RV]_.

    Parameters
    ----------
    X : array-like of shape (n_samples, n_features)
        Data (sub)set in which we look for the n_support purest observations.

    n_support : int
        The number of samples the pure data set must contain.
        This parameter must be in the range `[(n + p + 1)/2] < n_support < n`.

    n_trials : int or tuple of shape (2,)
        Number of different initial sets of observations from which to
        run the algorithm. This parameter should be a strictly positive
        integer.
        Instead of giving a number of trials to perform, one can provide a
        list of initial estimates that will be used to iteratively run
        c_step procedures. In this case:
        - n_trials[0]: array-like, shape (n_trials, n_features)
          is the list of `n_trials` initial location estimates
        - n_trials[1]: array-like, shape (n_trials, n_features, n_features)
          is the list of `n_trials` initial covariances estimates

    select : int, default=1
        Number of best candidates results to return. This parameter must be
        a strictly positive integer.

    n_iter : int, default=30
        Maximum number of iterations for the c_step procedure.
        (2 is enough to be close to the final solution. "Never" exceeds 20).
        This parameter must be a strictly positive integer.

    verbose : bool, default=False
        Control the output verbosity.

    cov_computation_method : callable, \
            default=:func:`sklearn.covariance.empirical_covariance`
        The function which will be used to compute the covariance.
        Must return an array of shape (n_features, n_features).

    random_state : int, RandomState instance or None, default=None
        Determines the pseudo random number generator for shuffling the data.
        Pass an int for reproducible results across multiple function calls.
        See :term:`Glossary <random_state>`.

    See Also
    ---------
    c_step

    Returns
    -------
    best_locations : ndarray of shape (select, n_features)
        The `select` location estimates computed from the `select` best
        supports found in the data set (`X`).

    best_covariances : ndarray of shape (select, n_features, n_features)
        The `select` covariance estimates computed from the `select`
        best supports found in the data set (`X`).

    best_supports : ndarray of shape (select, n_samples)
        The `select` best supports found in the data set (`X`).

    References
    ----------
    .. [RV] A Fast Algorithm for the Minimum Covariance Determinant
        Estimator, 1999, American Statistical Association and the American
        Society for Quality, TECHNOMETRICS
    """
    xp, _ = get_namespace(X)
    random_state = check_random_state(random_state)

    if isinstance(n_trials, Integral):
        run_from_estimates = False
    elif isinstance(n_trials, tuple):
        run_from_estimates = True
        estimates_list = n_trials
        n_trials = estimates_list[0].shape[0]
    else:
        raise TypeError(
            "Invalid 'n_trials' parameter, expected tuple or  integer, got %s (%s)"
            % (n_trials, type(n_trials))
        )

    # compute `n_trials` location and shape estimates candidates in the subset
    all_estimates = []
    if not run_from_estimates:
        # perform `n_trials` computations from random initial supports
        for j in range(n_trials):
            all_estimates.append(
                _c_step(
                    X,
                    n_support,
                    remaining_iterations=n_iter,
                    verbose=verbose,
                    cov_computation_method=cov_computation_method,
                    random_state=random_state,
                )
            )
    else:
        # perform computations from every given initial estimates
        for j in range(n_trials):
            initial_estimates = (estimates_list[0][j, ...], estimates_list[1][j, ...])
            all_estimates.append(
                _c_step(
                    X,
                    n_support,
                    remaining_iterations=n_iter,
                    initial_estimates=initial_estimates,
                    verbose=verbose,
                    cov_computation_method=cov_computation_method,
                    random_state=random_state,
                )
            )
    all_locs_sub, all_covs_sub, all_dets_sub, all_supports_sub, all_ds_sub = zip(
        *all_estimates
    )
    # find the `n_best` best results among the `n_trials` ones
    index_best = np.argsort(all_dets_sub)[:select]
    best_locations = xp.stack([all_locs_sub[i] for i in index_best])
    best_covariances = xp.stack([all_covs_sub[i] for i in index_best])
    best_supports = xp.stack([all_supports_sub[i] for i in index_best])
    best_ds = xp.stack([all_ds_sub[i] for i in index_best])

    return best_locations, best_covariances, best_supports, best_ds


def fast_mcd(
    X,
    support_fraction=None,
    cov_computation_method=empirical_covariance,
    random_state=None,
):
    """Estimate the Minimum Covariance Determinant matrix.

    Read more in the :ref:`User Guide <robust_covariance>`.

    Parameters
    ----------
    X : array-like of shape (n_samples, n_features)
        The data matrix, with p features and n samples.

    support_fraction : float, default=None
        The proportion of points to be included in the support of the raw
        MCD estimate. Default is `None`, which implies that the minimum
        value of `support_fraction` will be used within the algorithm:
        `(n_samples + n_features + 1) / 2 * n_samples`. This parameter must be
        in the range (0, 1).

    cov_computation_method : callable, \
            default=:func:`sklearn.covariance.empirical_covariance`
        The function which will be used to compute the covariance.
        Must return an array of shape (n_features, n_features).

    random_state : int, RandomState instance or None, default=None
        Determines the pseudo random number generator for shuffling the data.
        Pass an int for reproducible results across multiple function calls.
        See :term:`Glossary <random_state>`.

    Returns
    -------
    location : ndarray of shape (n_features,)
        Robust location of the data.

    covariance : ndarray of shape (n_features, n_features)
        Robust covariance of the features.

    support : ndarray of shape (n_samples,), dtype=bool
        A mask of the observations that have been used to compute
        the robust location and covariance estimates of the data set.

    Notes
    -----
    The FastMCD algorithm has been introduced by Rousseuw and Van Driessen
    in "A Fast Algorithm for the Minimum Covariance Determinant Estimator,
    1999, American Statistical Association and the American Society
    for Quality, TECHNOMETRICS".
    The principle is to compute robust estimates and random subsets before
    pooling them into a larger subsets, and finally into the full data set.
    Depending on the size of the initial sample, we have one, two or three
    such computation levels.

    Note that only raw estimates are returned. If one is interested in
    the correction and reweighting steps described in [RouseeuwVan]_,
    see the MinCovDet object.

    References
    ----------

    .. [RouseeuwVan] A Fast Algorithm for the Minimum Covariance
        Determinant Estimator, 1999, American Statistical Association
        and the American Society for Quality, TECHNOMETRICS

    .. [Butler1993] R. W. Butler, P. L. Davies and M. Jhun,
        Asymptotics For The Minimum Covariance Determinant Estimator,
        The Annals of Statistics, 1993, Vol. 21, No. 3, 1385-1400
    """
    random_state = check_random_state(random_state)

    xp, _, device = get_namespace_and_device(X)
    dtype = _max_precision_float_dtype(xp, device)
    X = check_array(X, dtype=dtype, ensure_min_samples=2, estimator="fast_mcd")
    n_samples, n_features = X.shape

    # minimum breakdown value
    if support_fraction is None:
        n_support = min(int(np.ceil(0.5 * (n_samples + n_features + 1))), n_samples)
    else:
        n_support = int(support_fraction * n_samples)

    # 1-dimensional case quick computation
    # (Rousseeuw, P. J. and Leroy, A. M. (2005) References, in Robust
    #  Regression and Outlier Detection, John Wiley & Sons, chapter 4)
    if n_features == 1:
        if n_support < n_samples:
            # find the sample shortest halves
            X_sorted = xp.sort(_ravel(X, xp=xp))
            diff = X_sorted[n_support:] - X_sorted[: (n_samples - n_support)]
            halves_start = xp.nonzero(diff == xp.min(diff))[0]
            # take the middle points' mean to get the robust location estimate
            location = 0.5 * xp.mean(
                X_sorted[n_support + halves_start] + X_sorted[halves_start]
            )
            X_centered = X - location
            # stable=False to keep the tie-breaking of `np.argsort`
            support = xp.argsort(xp.abs(X_centered[:, 0]), stable=False)[:n_support]
            support = xp.astype(_bincount(support, minlength=n_samples, xp=xp), xp.bool)
            covariance = xp.reshape(xp.var(X[support]), (1, 1))
            location = xp.reshape(location, (1,))
            # get precision matrix in an optimized way
            precision = xp.linalg.pinv(covariance)
            dist = xp.sum((X_centered @ precision) * X_centered, axis=1)
        else:
            support = xp.ones(n_samples, dtype=xp.bool, device=device)
            covariance = xp.reshape(xp.var(X), (1, 1))
            location = xp.reshape(xp.mean(X), (1,))
            X_centered = X - location
            # get precision matrix in an optimized way
            precision = xp.linalg.pinv(covariance)
            dist = xp.sum((X_centered @ precision) * X_centered, axis=1)
    # Starting FastMCD algorithm for p-dimensional case
    if (n_samples > 500) and (n_features > 1):
        # 1. Find candidate supports on subsets
        # a. split the set in subsets of size ~ 300
        n_subsets = n_samples // 300
        n_samples_subsets = n_samples // n_subsets
        samples_shuffle = xp.asarray(random_state.permutation(n_samples), device=device)
        h_subset = int(np.ceil(n_samples_subsets * (n_support / float(n_samples))))
        # b. perform a total of 500 trials
        n_trials_tot = 500
        # c. select 10 best (location, covariance) for each subset
        n_best_sub = 10
        n_trials = max(10, n_trials_tot // n_subsets)
        n_best_tot = n_subsets * n_best_sub
        all_best_locations = xp.zeros(
            (n_best_tot, n_features), dtype=dtype, device=device
        )
        try:
            all_best_covariances = xp.zeros(
                (n_best_tot, n_features, n_features), dtype=dtype, device=device
            )
        except MemoryError:
            # The above is too big. Let's try with something much small
            # (and less optimal)
            n_best_tot = 10
            all_best_covariances = xp.zeros(
                (n_best_tot, n_features, n_features), dtype=dtype, device=device
            )
            n_best_sub = 2
        for i in range(n_subsets):
            low_bound = i * n_samples_subsets
            high_bound = low_bound + n_samples_subsets
            current_subset = xp.take(X, samples_shuffle[low_bound:high_bound], axis=0)
            best_locations_sub, best_covariances_sub, _, _ = select_candidates(
                current_subset,
                h_subset,
                n_trials,
                select=n_best_sub,
                n_iter=2,
                cov_computation_method=cov_computation_method,
                random_state=random_state,
            )
            subset_slice = slice(i * n_best_sub, (i + 1) * n_best_sub)
            all_best_locations[subset_slice, ...] = best_locations_sub
            all_best_covariances[subset_slice, ...] = best_covariances_sub
        # 2. Pool the candidate supports into a merged set
        # (possibly the full dataset)
        n_samples_merged = min(1500, n_samples)
        h_merged = int(np.ceil(n_samples_merged * (n_support / float(n_samples))))
        if n_samples > 1500:
            n_best_merged = 10
        else:
            n_best_merged = 1
        # find the best couples (location, covariance) on the merged set
        selection = xp.asarray(
            random_state.permutation(n_samples)[:n_samples_merged], device=device
        )
        locations_merged, covariances_merged, supports_merged, d = select_candidates(
            xp.take(X, selection, axis=0),
            h_merged,
            n_trials=(all_best_locations, all_best_covariances),
            select=n_best_merged,
            cov_computation_method=cov_computation_method,
            random_state=random_state,
        )
        # 3. Finally get the overall best (locations, covariance) couple
        if n_samples < 1500:
            # directly get the best couple (location, covariance)
            location = locations_merged[0, ...]
            covariance = covariances_merged[0, ...]
            # `selection` is a permutation of all the samples: invert it.
            inverse_selection = xp.argsort(selection)
            support = xp.take(supports_merged[0, ...], inverse_selection)
            dist = xp.take(d[0, ...], inverse_selection)
        else:
            # select the best couple on the full dataset
            locations_full, covariances_full, supports_full, d = select_candidates(
                X,
                n_support,
                n_trials=(locations_merged, covariances_merged),
                select=1,
                cov_computation_method=cov_computation_method,
                random_state=random_state,
            )
            location = locations_full[0, ...]
            covariance = covariances_full[0, ...]
            support = supports_full[0, ...]
            dist = d[0, ...]
    elif n_features > 1:
        # 1. Find the 10 best couples (location, covariance)
        # considering two iterations
        n_trials = 30
        n_best = 10
        locations_best, covariances_best, _, _ = select_candidates(
            X,
            n_support,
            n_trials=n_trials,
            select=n_best,
            n_iter=2,
            cov_computation_method=cov_computation_method,
            random_state=random_state,
        )
        # 2. Select the best couple on the full dataset amongst the 10
        locations_full, covariances_full, supports_full, d = select_candidates(
            X,
            n_support,
            n_trials=(locations_best, covariances_best),
            select=1,
            cov_computation_method=cov_computation_method,
            random_state=random_state,
        )
        location = locations_full[0, ...]
        covariance = covariances_full[0, ...]
        support = supports_full[0, ...]
        dist = d[0, ...]

    return location, covariance, support, dist


class MinCovDet(EmpiricalCovariance):
    """Minimum Covariance Determinant (MCD): robust estimator of covariance.

    The Minimum Covariance Determinant covariance estimator is to be applied
    on Gaussian-distributed data, but could still be relevant on data
    drawn from a unimodal, symmetric distribution. It is not meant to be used
    with multi-modal data (the algorithm used to fit a MinCovDet object is
    likely to fail in such a case).
    One should consider projection pursuit methods to deal with multi-modal
    datasets.

    Read more in the :ref:`User Guide <robust_covariance>`.

    Parameters
    ----------
    store_precision : bool, default=True
        Specify if the estimated precision is stored.

    assume_centered : bool, default=False
        If True, the support of the robust location and the covariance
        estimates is computed, and a covariance estimate is recomputed from
        it, without centering the data.
        Useful to work with data whose mean is significantly equal to
        zero but is not exactly zero.
        If False, the robust location and covariance are directly computed
        with the FastMCD algorithm without additional treatment.

    support_fraction : float, default=None
        The proportion of points to be included in the support of the raw
        MCD estimate. Default is None, which implies that the minimum
        value of support_fraction will be used within the algorithm:
        `(n_samples + n_features + 1) / 2 * n_samples`. The parameter must be
        in the range (0, 1].

    random_state : int, RandomState instance or None, default=None
        Determines the pseudo random number generator for shuffling the data.
        Pass an int for reproducible results across multiple function calls.
        See :term:`Glossary <random_state>`.

    Attributes
    ----------
    raw_location_ : ndarray of shape (n_features,)
        The raw robust estimated location before correction and re-weighting.

    raw_covariance_ : ndarray of shape (n_features, n_features)
        The raw robust estimated covariance before correction and re-weighting.

    raw_support_ : ndarray of shape (n_samples,)
        A mask of the observations that have been used to compute
        the raw robust estimates of location and shape, before correction
        and re-weighting.

    location_ : ndarray of shape (n_features,)
        Estimated robust location.

        For an example of comparing raw robust estimates with
        the true location and covariance, refer to
        :ref:`sphx_glr_auto_examples_covariance_plot_robust_vs_empirical_covariance.py`.

    covariance_ : ndarray of shape (n_features, n_features)
        Estimated robust covariance matrix.

    precision_ : ndarray of shape (n_features, n_features)
        Estimated pseudo inverse matrix.
        (stored only if store_precision is True)

    support_ : ndarray of shape (n_samples,)
        A mask of the observations that have been used to compute
        the robust estimates of location and shape.

    dist_ : ndarray of shape (n_samples,)
        Mahalanobis distances of the training set (on which :meth:`fit` is
        called) observations.

    n_features_in_ : int
        Number of features seen during :term:`fit`.

    feature_names_in_ : ndarray of shape (`n_features_in_`,)
        Names of features seen during :term:`fit`. Defined only when `X`
        has feature names that are all strings.

        .. versionadded:: 1.0

    See Also
    --------
    EllipticEnvelope : An object for detecting outliers in
        a Gaussian distributed dataset.
    EmpiricalCovariance : Maximum likelihood covariance estimator.
    GraphicalLasso : Sparse inverse covariance estimation
        with an l1-penalized estimator.
    GraphicalLassoCV : Sparse inverse covariance with cross-validated
        choice of the l1 penalty.
    LedoitWolf : LedoitWolf Estimator.
    OAS : Oracle Approximating Shrinkage Estimator.
    ShrunkCovariance : Covariance estimator with shrinkage.

    References
    ----------

    .. [Rouseeuw1984] P. J. Rousseeuw. Least median of squares regression.
        J. Am Stat Ass, 79:871, 1984.
    .. [Rousseeuw] A Fast Algorithm for the Minimum Covariance Determinant
        Estimator, 1999, American Statistical Association and the American
        Society for Quality, TECHNOMETRICS
    .. [ButlerDavies] R. W. Butler, P. L. Davies and M. Jhun,
        Asymptotics For The Minimum Covariance Determinant Estimator,
        The Annals of Statistics, 1993, Vol. 21, No. 3, 1385-1400

    Examples
    --------
    >>> import numpy as np
    >>> from sklearn.covariance import MinCovDet
    >>> from sklearn.datasets import make_gaussian_quantiles
    >>> real_cov = np.array([[.8, .3],
    ...                      [.3, .4]])
    >>> rng = np.random.RandomState(0)
    >>> X = rng.multivariate_normal(mean=[0, 0],
    ...                                   cov=real_cov,
    ...                                   size=500)
    >>> cov = MinCovDet(random_state=0).fit(X)
    >>> cov.covariance_
    array([[0.8102, 0.2736],
           [0.2736, 0.3330]])
    >>> cov.location_
    array([0.0769 , 0.0397])
    """

    _parameter_constraints: dict = {
        **EmpiricalCovariance._parameter_constraints,
        "support_fraction": [Interval(Real, 0, 1, closed="right"), None],
        "random_state": ["random_state"],
    }
    _nonrobust_covariance = staticmethod(empirical_covariance)

    def __init__(
        self,
        *,
        store_precision=True,
        assume_centered=False,
        support_fraction=None,
        random_state=None,
    ):
        self.store_precision = store_precision
        self.assume_centered = assume_centered
        self.support_fraction = support_fraction
        self.random_state = random_state

    def __sklearn_tags__(self):
        tags = super().__sklearn_tags__()
        tags.array_api_support = True
        return tags

    @_fit_context(prefer_skip_nested_validation=True)
    def fit(self, X, y=None):
        """Fit a Minimum Covariance Determinant with the FastMCD algorithm.

        Parameters
        ----------
        X : array-like of shape (n_samples, n_features)
            Training data, where `n_samples` is the number of samples
            and `n_features` is the number of features.

        y : Ignored
            Not used, present for API consistency by convention.

        Returns
        -------
        self : object
            Returns the instance itself.
        """
        xp, _, device = get_namespace_and_device(X)
        dtype = _max_precision_float_dtype(xp, device)
        X = validate_data(
            self, X, dtype=dtype, ensure_min_samples=2, estimator="MinCovDet"
        )
        random_state = check_random_state(self.random_state)
        n_samples, n_features = X.shape
        # check that the empirical covariance is full rank
        if not xp.all(xp.linalg.svdvals(X.T @ X) > 1e-8):
            warnings.warn(
                "The covariance matrix associated to your dataset is not full rank"
            )
        # compute and store raw estimates
        raw_location, raw_covariance, raw_support, raw_dist = fast_mcd(
            X,
            support_fraction=self.support_fraction,
            cov_computation_method=self._nonrobust_covariance,
            random_state=random_state,
        )
        if self.assume_centered:
            raw_location = xp.zeros_like(raw_location)
            raw_covariance = self._nonrobust_covariance(
                X[raw_support], assume_centered=True
            )
            # get precision matrix in an optimized way
            precision = xp.linalg.pinv(raw_covariance)
            raw_dist = xp.sum((X @ precision) * X, axis=1)
        self.raw_location_ = raw_location
        self.raw_covariance_ = raw_covariance
        self.raw_support_ = raw_support
        self.location_ = raw_location
        self.support_ = raw_support
        self.dist_ = raw_dist
        # obtain consistency at normal models
        self.correct_covariance(X)
        # re-weight estimator
        self.reweight_covariance(X)

        return self

    def correct_covariance(self, data):
        """Apply a correction to raw Minimum Covariance Determinant estimates.

        Correction using the asymptotic correction factor derived by [Croux1999]_.

        Parameters
        ----------
        data : array-like of shape (n_samples, n_features)
            The data matrix, with p features and n samples.
            The data set must be the one which was used to compute
            the raw estimates.

        Returns
        -------
        covariance_corrected : ndarray of shape (n_features, n_features)
            Corrected robust covariance estimate.

        References
        ----------
        .. [Croux1999] Influence Function and Efficiency of the Minimum
            Covariance Determinant Scatter Matrix Estimator, 1999, Journal of
            Multivariate Analysis, Volume 71, Issue 2, Pages 161-190
        """

        # Check that the covariance of the support data is not equal to 0.
        # Otherwise self.dist_ = 0 and thus correction = 0.
        xp, _ = get_namespace(self.raw_covariance_)
        n_samples = self.dist_.shape[0]
        n_support = int(xp.count_nonzero(self.support_))
        n_features = self.raw_covariance_.shape[0]
        if n_support < n_samples and xp.all(xpx.isclose(self.raw_covariance_, 0.0)):
            raise ValueError(
                "The covariance matrix of the support data "
                "is equal to 0, try to increase support_fraction"
            )
        consistency_factor = _consistency_factor(n_features, n_support / n_samples)
        covariance_corrected = self.raw_covariance_ * consistency_factor
        self.dist_ /= consistency_factor
        return covariance_corrected

    def reweight_covariance(self, data):
        """Re-weight raw Minimum Covariance Determinant estimates.

        Re-weight observations using Rousseeuw's method (equivalent to
        deleting outlying observations from the data set before
        computing location and covariance estimates) described
        in [RVDriessen]_.

        Corrects the re-weighted covariance to be consistent at the normal
        distribution, following [Croux1999]_.

        Parameters
        ----------
        data : array-like of shape (n_samples, n_features)
            The data matrix, with p features and n samples.
            The data set must be the one which was used to compute
            the raw estimates.

        Returns
        -------
        location_reweighted : ndarray of shape (n_features,)
            Re-weighted robust location estimate.

        covariance_reweighted : ndarray of shape (n_features, n_features)
            Re-weighted robust covariance estimate.

        support_reweighted : ndarray of shape (n_samples,), dtype=bool
            A mask of the observations that have been used to compute
            the re-weighted robust location and covariance estimates.

        References
        ----------

        .. [RVDriessen] A Fast Algorithm for the Minimum Covariance
            Determinant Estimator, 1999, American Statistical Association
            and the American Society for Quality, TECHNOMETRICS

        .. [Croux1999] Influence Function and Efficiency of the Minimum
            Covariance Determinant Scatter Matrix Estimator, 1999, Journal of
            Multivariate Analysis, Volume 71, Issue 2, Pages 161-190
        """
        xp, _ = get_namespace(data)
        n_samples, n_features = data.shape
        quantile_threshold = 0.025
        mask = self.dist_ < float(chi2(n_features).isf(quantile_threshold))
        if self.assume_centered:
            location_reweighted = xp.zeros_like(self.location_)
        else:
            location_reweighted = xp.mean(data[mask], axis=0)
        covariance_reweighted = self._nonrobust_covariance(
            data[mask], assume_centered=self.assume_centered
        )
        support_reweighted = mask
        # Parameter alpha as in [Croux1999] Eq. 4.2
        consistency_factor = _consistency_factor(
            n_features=n_features, alpha=1 - quantile_threshold
        )
        self._set_covariance(covariance_reweighted * consistency_factor)
        self.location_ = location_reweighted
        self.support_ = support_reweighted
        X_centered = data - self.location_
        if _is_numpy_namespace(xp):
            self.dist_ = np.sum(
                np.dot(X_centered, self.get_precision()) * X_centered, 1
            )
        else:
            self.dist_ = xp.sum(
                (X_centered @ self.get_precision()) * X_centered, axis=1
            )
        return location_reweighted, covariance_reweighted, support_reweighted
