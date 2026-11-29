"""Solvers for Ridge and LogisticRegression using SAG algorithm"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import warnings

import numpy as np

from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model._base import make_dataset
from sklearn.linear_model._sag_fast import sag32, sag64
from sklearn.utils import check_array, check_random_state
from sklearn.utils.extmath import row_norms
from sklearn.utils.validation import _check_sample_weight


def _build_alias_tables(sample_weight, dtype):
    """Build Walker-Vose alias tables for sampling proportional to weights.

    SAG/SAGA draw one sample per inner iteration. A uniform draw ignores
    ``sample_weight`` when choosing the row and only uses it to scale that
    row's gradient, which has high variance when the weights are heavy-tailed
    and is the remaining cause of non-convergence in issue #21305.

    Because the weights are fixed for a solver run, an O(n_samples) alias
    table lets each iteration draw index ``i`` with probability proportional
    to ``sample_weight[i]`` in O(1).

    Returns
    -------
    alias_index : ndarray of shape (n_samples,), dtype=np.int32
    prob_threshold : ndarray of shape (n_samples,), dtype=dtype
        Draw a bucket ``b`` uniformly, then return ``b`` with probability
        ``prob_threshold[b]`` and ``alias_index[b]`` otherwise.
    """
    n_samples = sample_weight.shape[0]
    total_weight = float(sample_weight.sum())
    # Mean of scaled_prob is 1, as required by Vose's algorithm.
    scaled_prob = (sample_weight.astype(np.float64, copy=False) / total_weight) * n_samples

    alias_index = np.arange(n_samples, dtype=np.int32)
    prob_threshold = np.empty(n_samples, dtype=np.float64)

    small = [i for i in range(n_samples) if scaled_prob[i] < 1.0]
    large = [i for i in range(n_samples) if scaled_prob[i] >= 1.0]

    while small and large:
        s = small.pop()
        l = large.pop()
        prob_threshold[s] = scaled_prob[s]
        alias_index[s] = l
        scaled_prob[l] = scaled_prob[l] + scaled_prob[s] - 1.0
        if scaled_prob[l] < 1.0:
            small.append(l)
        else:
            large.append(l)

    # Leftover buckets differ from 1 only by floating-point error.
    for i in large:
        prob_threshold[i] = 1.0
    for i in small:
        prob_threshold[i] = 1.0

    # Zero-weight rows must never be drawn. If a zero-weight bucket is left
    # unpaired when ``large`` is empty, the leftover handling above would
    # set its threshold to 1 and the alias draw could return it.
    zero = sample_weight == 0
    if np.any(zero):
        fallback = int(np.argmax(sample_weight))
        alias_index[zero] = fallback
        prob_threshold[zero] = 0.0

    return alias_index, prob_threshold.astype(dtype, copy=False)


def get_auto_step_size(
    max_squared_sum, alpha_scaled, loss, n_samples=None, is_saga=False
):
    """Compute automatic step size for SAG solver.

    The step size is set to 1 / L for SAG, where L = c * max_squared_sum + alpha_scaled
    is the maximum gradient Lipschitz constant of the loss of any sample, with c = 1 for
    the squared loss and c = 1/4 for the log and multinomial loss.

    Parameters
    ----------
    max_squared_sum : float
        Maximum over samples of `sample_weight[i] * (||X[i]||^2 + fit_intercept)`,
        i.e. the weighted squared norm of a row of X, including the constant 1 for
        the intercept if one is fit. The sample weights must be normalized to have
        a mean of 1.

    alpha_scaled : float
        Constant that multiplies the regularization term, scaled by
        1. / sum(sample_weight), which equals 1. / n_samples without sample weights.

    loss : {'log', 'squared', 'multinomial'}
        The loss function used in SAG solver.

    n_samples : int, default=None
        Number of rows in X. Useful if is_saga=True.

    is_saga : bool, default=False
        Whether to return step size for the SAGA algorithm or the SAG
        algorithm.

    Returns
    -------
    step_size : float
        Step size used in SAG solver.

    References
    ----------
    Schmidt, M., Roux, N. L., & Bach, F. (2013).
    Minimizing finite sums with the stochastic average gradient
    https://hal.inria.fr/hal-00860051/document

    :arxiv:`Defazio, A., Bach F. & Lacoste-Julien S. (2014).
    "SAGA: A Fast Incremental Gradient Method With Support
    for Non-Strongly Convex Composite Objectives" <1407.0202>`
    """
    if loss in ("log", "multinomial"):
        L = 0.25 * max_squared_sum + alpha_scaled
    elif loss == "squared":
        # inverse Lipschitz constant for squared loss
        L = max_squared_sum + alpha_scaled
    else:
        raise ValueError(
            "Unknown loss function for SAG solver, got %s instead of 'log' or 'squared'"
            % loss
        )
    if is_saga:
        # SAGA theoretical step size is 1/3L or 1 / (2 * (L + mu n))
        # See Defazio et al. 2014
        mun = min(2 * n_samples * alpha_scaled, L)
        step = 1.0 / (2 * L + mun)
    else:
        # SAG theoretical step size is 1/16L but it is recommended to use 1 / L
        # see http://www.birs.ca//workshops//2014/14w5003/files/schmidt.pdf,
        # slide 65
        step = 1.0 / L
    return step


def sag_solver(
    X,
    y,
    sample_weight=None,
    loss="log",
    alpha=1.0,
    beta=0.0,
    max_iter=1000,
    tol=0.001,
    verbose=0,
    random_state=None,
    check_input=True,
    warm_start_mem=None,
    is_saga=False,
):
    """SAG solver for Ridge and LogisticRegression.

    SAG stands for Stochastic Average Gradient: the gradient of the loss is
    estimated each sample at a time and the model is updated along the way with
    a constant learning rate.

    IMPORTANT NOTE: 'sag' solver converges faster on columns that are on the
    same scale. You can normalize the data by using
    sklearn.preprocessing.StandardScaler on your data before passing it to the
    fit method.

    This implementation works with data represented as dense numpy arrays or
    sparse scipy arrays of floating point values for the features. It will
    fit the data according to squared loss or log loss.

    The regularizer is a penalty added to the loss function that shrinks model
    parameters towards the zero vector using the squared euclidean norm L2.

    Parameters
    ----------
    X : {array-like, sparse matrix} of shape (n_samples, n_features)
        Training data.

    y : ndarray of shape (n_samples,)
        Target values. With loss='multinomial', y must be label encoded
        (see preprocessing.LabelEncoder). For loss='log' it must be in [0, 1].

    sample_weight : array-like of shape (n_samples,), default=None
        Weights applied to individual samples (1. for unweighted).

    loss : {'log', 'squared', 'multinomial'}, default='log'
        Loss function that will be optimized:
        -'log' is the binary logistic loss, as used in LogisticRegression.
        -'squared' is the squared loss, as used in Ridge.
        -'multinomial' is the multinomial logistic loss, as used in
         LogisticRegression.

    alpha : float, default=1.
        L2 regularization term in the objective function
        ``(0.5 * alpha * || W ||_F^2)``.

    beta : float, default=0.
        L1 regularization term in the objective function
        ``(beta * || W ||_1)``. Only applied if ``is_saga`` is set to True.

    max_iter : int, default=1000
        The max number of passes over the training data if the stopping
        criteria is not reached.

    tol : float, default=0.001
        The stopping criteria for the weights. The iterations will stop when
        max(change in weights) / max(weights) < tol.

    verbose : int, default=0
        The verbosity level.

    random_state : int, RandomState instance or None, default=None
        Used when shuffling the data. Pass an int for reproducible output
        across multiple function calls.
        See :term:`Glossary <random_state>`.

    check_input : bool, default=True
        If False, the input arrays X and y will not be checked.

    warm_start_mem : dict, default=None
        The initialization parameters used for warm starting. Warm starting is
        currently used in LogisticRegression but not in Ridge.
        It contains:
            - 'coef': the weight vector, with the intercept in last line
                if the intercept is fitted.
            - 'gradient_memory': the scalar gradient for all seen samples.
            - 'sum_gradient': the sum of gradient over all seen samples,
                for each feature.
            - 'intercept_sum_gradient': the sum of gradient over all seen
                samples, for the intercept.
            - 'seen': array of boolean describing the seen samples.
            - 'num_seen': the number of seen samples.

    is_saga : bool, default=False
        Whether to use the SAGA algorithm or the SAG algorithm. SAGA behaves
        better in the first epochs, and allow for l1 regularisation.

    Returns
    -------
    coef_ : ndarray of shape (n_features,)
        Weight vector.

    n_iter_ : int
        The number of full pass on all samples.

    warm_start_mem : dict
        Contains a 'coef' key with the fitted result, and possibly the
        fitted intercept at the end of the array. Contains also other keys
        used for warm starting.

    Examples
    --------
    >>> import numpy as np
    >>> from sklearn import linear_model
    >>> n_samples, n_features = 10, 5
    >>> rng = np.random.RandomState(0)
    >>> X = rng.randn(n_samples, n_features)
    >>> y = rng.randn(n_samples)
    >>> clf = linear_model.Ridge(solver='sag')
    >>> clf.fit(X, y)
    Ridge(solver='sag')

    >>> X = np.array([[-1, -1], [-2, -1], [1, 1], [2, 1]])
    >>> y = np.array([1, 1, 2, 2])
    >>> clf = linear_model.LogisticRegression(solver='sag')
    >>> clf.fit(X, y)
    LogisticRegression(solver='sag')

    References
    ----------
    Schmidt, M., Roux, N. L., & Bach, F. (2013).
    Minimizing finite sums with the stochastic average gradient
    https://hal.inria.fr/hal-00860051/document

    :arxiv:`Defazio, A., Bach F. & Lacoste-Julien S. (2014).
    "SAGA: A Fast Incremental Gradient Method With Support
    for Non-Strongly Convex Composite Objectives" <1407.0202>`

    See Also
    --------
    Ridge, SGDRegressor, ElasticNet, Lasso, SVR,
    LogisticRegression, SGDClassifier, LinearSVC, Perceptron
    """
    if warm_start_mem is None:
        warm_start_mem = {}
    # Ridge default max_iter is None
    if max_iter is None:
        max_iter = 1000

    if check_input:
        _dtype = [np.float64, np.float32]
        X = check_array(X, dtype=_dtype, accept_sparse="csr", order="C")
        y = check_array(y, dtype=_dtype, ensure_2d=False, order="C")

    n_samples, n_features = X.shape[0], X.shape[1]
    # if loss == 'multinomial', y should be label encoded.
    n_classes = int(y.max()) + 1 if loss == "multinomial" else 1

    # initialization
    sample_weight = _check_sample_weight(sample_weight, X, dtype=X.dtype)
    # SAG(A) minimizes an average over samples. We therefore divide the objective
    #     sum_i sample_weight[i] * loss_i + alpha/2 * ||w||^2 + beta * ||w||_1
    # by sum(sample_weight). This gives the average of the losses weighted with sample
    # weights of mean 1, and makes the solver, in particular its step size, invariant
    # under a rescaling of sample_weight.
    sw_sum = sample_weight.sum()
    sample_weight = sample_weight * (n_samples / sw_sum)
    alpha_scaled = float(alpha) / sw_sum
    beta_scaled = float(beta) / sw_sum

    if "coef" in warm_start_mem.keys():
        coef_init = warm_start_mem["coef"]
    else:
        # assume fit_intercept is False
        coef_init = np.zeros((n_features, n_classes), dtype=X.dtype, order="C")

    # coef_init contains possibly the intercept_init at the end.
    # Note that Ridge centers the data before fitting, so fit_intercept=False.
    fit_intercept = coef_init.shape[0] == (n_features + 1)
    if fit_intercept:
        intercept_init = coef_init[-1, :]
        coef_init = coef_init[:-1, :]
    else:
        intercept_init = np.zeros(n_classes, dtype=X.dtype)

    if "intercept_sum_gradient" in warm_start_mem.keys():
        intercept_sum_gradient = warm_start_mem["intercept_sum_gradient"]
    else:
        intercept_sum_gradient = np.zeros(n_classes, dtype=X.dtype)

    if "gradient_memory" in warm_start_mem.keys():
        gradient_memory_init = warm_start_mem["gradient_memory"]
    else:
        gradient_memory_init = np.zeros(
            (n_samples, n_classes), dtype=X.dtype, order="C"
        )
    if "sum_gradient" in warm_start_mem.keys():
        sum_gradient_init = warm_start_mem["sum_gradient"]
    else:
        sum_gradient_init = np.zeros((n_features, n_classes), dtype=X.dtype, order="C")

    if "seen" in warm_start_mem.keys():
        seen_init = warm_start_mem["seen"]
    else:
        seen_init = np.zeros(n_samples, dtype=np.int32, order="C")

    if "num_seen" in warm_start_mem.keys():
        num_seen_init = warm_start_mem["num_seen"]
    else:
        num_seen_init = 0

    dataset, intercept_decay = make_dataset(X, y, sample_weight, random_state)

    # The loss of sample i, sample_weight[i] * loss_i, has a gradient Lipschitz
    # constant proportional to sample_weight[i] * ||(x_i, 1)||^2, where the 1 accounts
    # for the intercept.
    squared_norm = row_norms(X, squared=True) + int(fit_intercept)
    max_squared_sum = np.max(sample_weight * squared_norm)

    # When weights are not uniform, draw rows with probability proportional
    # to their weight (alias method). Uniform weights keep the historical
    # path, including the random_state stream. See issue #21305.
    #
    # Under this sampling, SAGA's usual "direct" variance-reduction term is
    # not applied: with a single gradient-memory slot per unique row, that
    # term is unstable when a few weights are very large (it diverges on
    # the example in gh-21305). The average of stored gradients (SAG) plus
    # the SAGA proximal operator for L1 remains well-behaved, and the
    # automatic step size can use a Lipschitz bound that is no longer
    # inflated by max(weight).
    # Mildly uneven weights already work with uniform sampling (after #35417).
    # Importance sampling is reserved for heavy tails, where max(weight)/mean
    # is large enough that the uniform-draw step size would be crushed.
    # Using a threshold also keeps existing tight tests and the random_state
    # stream unchanged for nearly-uniform weights.
    positive = sample_weight[sample_weight > 0]
    weight_skew = (
        float(positive.max() / positive.mean()) if positive.size else 1.0
    )
    use_weighted_sampling = weight_skew > 8.0
    if use_weighted_sampling:
        alias_index, prob_threshold = _build_alias_tables(sample_weight, X.dtype)
        alias_seed = check_random_state(random_state).randint(
            1, np.iinfo(np.int32).max, dtype=np.int32
        )
        # The stored gradients already include sample_weight, but rows are
        # drawn with probability proportional to that weight, so the relevant
        # Lipschitz bounds are max(||x_i||^2) and mean_i sample_weight[i] *
        # ||x_i||^2, not max(sample_weight * ||x||^2). The latter is what made
        # the automatic step size too small in #21305. A modest 1.5 factor is
        # applied for SAG (which uses a step of 1/L) so the iterate-change
        # stopping rule at typical tolerances still reaches a tight neighborhood
        # of the optimum; SAGA already uses a smaller 1/(2L+mu n) step.
        lipschitz = max(
            float(np.max(squared_norm)),
            float(np.mean(sample_weight * squared_norm)),
        )
        max_squared_sum = lipschitz if is_saga else 1.5 * lipschitz
    else:
        alias_index = np.zeros(1, dtype=np.int32)
        prob_threshold = np.zeros(1, dtype=X.dtype)
        alias_seed = 1

    step_size = get_auto_step_size(
        max_squared_sum,
        alpha_scaled,
        loss,
        n_samples=n_samples,
        is_saga=is_saga,
    )
    if step_size * alpha_scaled == 1:
        raise ZeroDivisionError(
            "Current sag implementation does not handle "
            "the case step_size * alpha_scaled == 1"
        )

    sag = sag64 if X.dtype == np.float64 else sag32
    num_seen, n_iter_ = sag(
        dataset,
        coef_init,
        intercept_init,
        n_samples,
        n_features,
        n_classes,
        tol,
        max_iter,
        loss,
        step_size,
        alpha_scaled,
        beta_scaled,
        sum_gradient_init,
        gradient_memory_init,
        seen_init,
        num_seen_init,
        fit_intercept,
        intercept_sum_gradient,
        intercept_decay,
        is_saga,
        use_weighted_sampling,
        alias_index,
        prob_threshold,
        alias_seed,
        verbose,
    )

    if n_iter_ == max_iter:
        warnings.warn(
            "The max_iter was reached which means the coef_ did not converge",
            ConvergenceWarning,
        )

    if fit_intercept:
        coef_init = np.vstack((coef_init, intercept_init))

    warm_start_mem = {
        "coef": coef_init,
        "sum_gradient": sum_gradient_init,
        "intercept_sum_gradient": intercept_sum_gradient,
        "gradient_memory": gradient_memory_init,
        "seen": seen_init,
        "num_seen": num_seen,
    }

    if loss == "multinomial":
        coef_ = coef_init.T
    else:
        coef_ = coef_init[:, 0]

    return coef_, n_iter_, warm_start_mem
