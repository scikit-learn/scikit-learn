# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

from libc.math cimport fabs, sqrt
from libc.string cimport memset
import numpy as np

from cython cimport floating
import warnings
from scipy import sparse
from sklearn.exceptions import ConvergenceWarning

# Note: The use of BLAS can cause random results within floating point
# arithmetic, e.g. the summation order is not deterministic.
from sklearn.utils._cython_blas cimport (
    _axpy, _dot, _asum, _gemv, _nrm2, _copy, _scal
)
from sklearn.utils._cython_blas cimport ColMajor, Trans, NoTrans
from sklearn.utils._typedefs cimport int32_t, uint8_t, uint32_t
from sklearn.utils._random cimport our_rand_r

from sklearn.linear_model._linear_loss import Multinomial_LDL_Decomposition


cdef extern from "<float.h>":
    const float FLT_EPSILON
    const double DBL_EPSILON

# The following two functions are shamelessly copied from the tree code.

cdef enum:
    # Max value for our rand_r replacement (near the bottom).
    # We don't use RAND_MAX because it's different across platforms and
    # particularly tiny on Windows/MSVC.
    # It corresponds to the maximum representable value for
    # 32-bit signed integers (i.e. 2^31 - 1).
    RAND_R_MAX = 2147483647
    # With gap safe screening, coordinate descent computes the duality gap and screens
    # at the latest every GAP_CHECK_FREQ-th iteration (epoch).
    # Note that these periodic computations never stop the solver, they only screen.
    # This is a trade-off: Lasso could return a few iterations earlier if it also
    # checked for convergence. For the Newton-CD solvers, the inner convergence
    # criterion (currently the gap) is not the outer one that counts ultimately, and
    # returning early can stall the outer iterations.
    GAP_CHECK_FREQ = 10


cdef inline uint32_t rand_int(uint32_t end, uint32_t* random_state) noexcept nogil:
    """Generate a random integer in [0; end)."""
    return our_rand_r(random_state) % end


cdef inline floating fmax(floating x, floating y) noexcept nogil:
    if x > y:
        return x
    return y


cdef inline floating fsign(floating f) noexcept nogil:
    if f == 0:
        return 0
    elif f > 0:
        return 1.0
    else:
        return -1.0


cdef inline floating abs_max(int n, const floating* a) noexcept nogil:
    """np.max(np.abs(a))"""
    cdef int i
    cdef floating m = fabs(a[0])
    cdef floating d
    for i in range(1, n):
        d = fabs(a[i])
        if d > m:
            m = d
    return m


cdef inline floating max(int n, floating* a) noexcept nogil:
    """np.max(a)"""
    cdef int i
    cdef floating m = a[0]
    cdef floating d
    for i in range(1, n):
        d = a[i]
        if d > m:
            m = d
    return m


cdef inline floating diff_abs_max(int n, const floating* a, floating* b) noexcept nogil:
    """np.max(np.abs(a - b))"""
    cdef int i
    cdef floating m = fabs(a[0] - b[0])
    cdef floating d
    for i in range(1, n):
        d = fabs(a[i] - b[i])
        if d > m:
            m = d
    return m


cdef inline floating sparse_dot(
    int32_t j,
    const floating[::1] X_data,  # in
    const int32_t[::1] X_indices,  # in
    const int32_t[::1] X_indptr,  # in
    const floating[::1] y,
) noexcept nogil:
    """BLAS X[:, j] @ y for sparse CSC X."""
    cdef int32_t i, i_ind
    cdef int32_t startptr = X_indptr[j]
    cdef int32_t endptr = X_indptr[j + 1]
    cdef floating result = 0

    for i_ind in range(startptr, endptr):
        i = X_indices[i_ind]
        result += X_data[i_ind] * y[i]
    return result


cdef inline floating sparse_axpy(
    int32_t j,
    floating a,
    const floating[::1] X_data,  # in
    const int32_t[::1] X_indices,  # in
    const int32_t[::1] X_indptr,  # in
    floating[::1] y,  # out
) noexcept nogil:
    """BLAS y += a * X[:, j] for sparse CSC X."""
    cdef int32_t i, i_ind
    cdef int32_t startptr = X_indptr[j]
    cdef int32_t endptr = X_indptr[j + 1]

    for i_ind in range(startptr, endptr):
        i = X_indices[i_ind]
        y[i] += a * X_data[i_ind]


message_conv = (
    "Objective did not converge. You might want to increase "
    "the number of iterations, check the scale of the "
    "features or consider increasing regularisation."
)


message_ridge = (
    "Linear regression models with a zero l1 penalization "
    "strength are more efficiently fitted using one of the "
    "solvers implemented in "
    "sklearn.linear_model.Ridge/RidgeCV instead."
)


cdef inline void R_plus_shift(
    unsigned int n_samples,
    floating[::1] R,  # out
    const floating[::1] sample_weight,
    bint no_sample_weights,
    floating shift,
) noexcept nogil:
    """R += shift or, with sample weights, R += shift * sample_weight

    This applies the accumulated shift of lazy centering, see
    enet_coordinate_descent.
    """
    cdef unsigned int i
    if shift == 0:
        return
    if no_sample_weights:
        for i in range(n_samples):
            R[i] += shift
    else:
        _axpy(n_samples, shift, &sample_weight[0], 1, &R[0], 1)


cdef inline bint is_constant_column(
    const floating[::1, :] X,
    unsigned int j,
    unsigned int n_samples,
) noexcept nogil:
    """Return whether X[:, j] is a column of a single value."""
    cdef unsigned int i

    for i in range(1, n_samples):
        if X[i, j] != X[0, j]:
            return False
    return True


cdef inline floating R_plus_wj_Xj_dense(
    unsigned int n_samples,
    floating[::1] R,  # out
    const floating[::1, :] X,
    const floating[::1] X_mean,
    bint center,
    const floating[::1] sample_weight,
    bint no_sample_weights,
    floating w_j,
    unsigned int j,
) noexcept nogil:
    """R += w_j * X[:,j] without the centering of X, which is returned as shift.

    Same as R_plus_wj_Xj, but for dense X.
    """
    cdef unsigned int i
    if no_sample_weights:
        _axpy(n_samples, w_j, &X[0, j], 1, &R[0], 1)
    else:
        for i in range(n_samples):
            R[i] += sample_weight[i] * X[i, j] * w_j
    if center:
        return -w_j * X_mean[j]
    return 0.0


def R_and_X_colnorm2(
    const floating[::1] w,
    const floating[::1, :] X,
    const floating[::1] y,
    const floating[::1] sample_weight,
    const floating[::1] X_mean,
):
    """Compute residuals and squared column norms of X.

    Z = X - X_mean
    sw = sample_weight

    Returns
    -------
    R : memoryview of shape (n_samples,)
        Residuals:
        - unweighted: R = y - Z @ w
        - weighted:   R = sw * (y - Z @ w)

    norm2_cols_X : memoryview of shape (n_features,)
        Column norms of X:
        - unweighted: norm2_cols_X = np.sum((X - X_mean)**2, axis=0)
        - weighted:   norm2_cols_X = np.sum(sw * (X - X_mean)**2, axis=0)
    """
    if floating is float:
        dtype = np.float32
    else:
        dtype = np.float64
    cdef unsigned int n_samples = y.shape[0]
    cdef unsigned int n_features = w.shape[0]
    cdef floating X_mean_j = 0.0
    cdef floating normalize_sum
    cdef unsigned int i, j
    cdef bint center = False
    cdef bint no_sample_weights = sample_weight is None

    cdef floating[::1] R = np.empty_like(y)
    cdef floating[::1] norm2_cols_X

    if X_mean is not None:
        # center = (X_mean != 0).any()
        for j in range(n_features):
            if X_mean[j]:
                center = True
                break

    # R = y - np.dot(X, w)
    _copy(n_samples, &y[0], 1, &R[0], 1)
    _gemv(ColMajor, NoTrans, n_samples, n_features, -1.0, &X[0, 0],
          n_samples, &w[0], 1, 1.0, &R[0], 1)
    if not no_sample_weights:
        for i in range(n_samples):
            R[i] *= sample_weight[i]

    if no_sample_weights and not center:
        norm2_cols_X = np.einsum("ij,ij->j", X, X, dtype=dtype, order="C")
    else:
        norm2_cols_X = np.empty_like(w)
        for j in range(n_features):
            if center:
                X_mean_j = X_mean[j]
            normalize_sum = 0.0
            if no_sample_weights:
                for i in range(n_samples):
                    normalize_sum += (X[i, j] - X_mean_j) ** 2
            else:
                for i in range(n_samples):
                    normalize_sum += sample_weight[i] * (X[i, j] - X_mean_j) ** 2
            # A centered constant column has a tiny norm instead of 0 because of
            # rounding errors, see R_and_X_colnorm2_sparse.
            if center and is_constant_column(X, j, n_samples):
                normalize_sum = 0.0
            norm2_cols_X[j] = normalize_sum

    if center:
        # The centering of X is the same for all samples: R += (sw *) X_mean @ w
        R_plus_shift(
            n_samples,
            R,
            sample_weight,
            no_sample_weights,
            _dot(n_features, &X_mean[0], 1, &w[0], 1),
        )

    return R, norm2_cols_X


cdef inline floating gap_safe_radius(
    floating gap,
    floating alpha,  # L1 penalty
    floating y_norm2,  # y @ y
) noexcept nogil:
    """Compute the radius of the gap safe sphere: sqrt(2 * gap) / alpha.

    The dual gap is computed from the residual R, which is tracked over many
    coordinate updates. In floating point arithmetic, it is therefore only accurate
    up to an error of the order of eps * y_norm2. Close to the optimum, e.g. with a
    very good warm start, this error dominates and the computed gap might even be
    exactly zero.
    A too small (or nan) radius would then wrongly screen out features with non-zero
    coefficients. Therefore, we add an upper bound of this error to the absolute
    value of the gap.
    """
    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON
    # The additional factor of 4 is a reasonable choice, not magic, not random.
    return sqrt(2 * (fabs(gap) + 4 * eps * y_norm2)) / alpha


cdef inline floating dual_gap_formulation_A(
    floating alpha,  # L1 penalty
    floating beta,  # L1 penalty
    floating w_l1_norm,
    floating w_l2_norm2,
    floating R_norm2,  # R @ R
    floating w_XtA,  # w @ XtA with XtA = X.T @ R - beta * w
    floating dual_norm_XtA,
    bint gap_smaller_eps,
) noexcept nogil:
    """Compute dual gap according to formulation A.

    With the dual feasible point theta = scale * R, primal and dual objective are

        primal = 1/2 * (R_norm2 + beta * w_l2_norm2) + alpha * w_l1_norm
        dual = -1/2 * scale^2 * (R_norm2 + beta * w_l2_norm2) + scale * R @ y

    Computing gap = primal - dual literally subtracts two numbers of the order of
    y @ y. This is only accurate up to eps * y @ y, at best, and the result can even
    be negative. We instead insert y = R + X @ w, i.e.
    R @ y = R_norm2 + beta * w_l2_norm2 + w @ XtA, and obtain

        gap = 1/2 * (1 - scale)^2 * (R_norm2 + beta * w_l2_norm2)
              + alpha * w_l1_norm - scale * w @ XtA

    Both terms are non-negative, the 2nd one because of
    scale * |w @ XtA| <= scale * dual_norm_XtA * w_l1_norm <= alpha * w_l1_norm.
    For the multi task case, replace w_l1_norm by the L21 norm of W.
    """
    cdef floating gap, primal
    cdef floating scale  # Scaling factor to achieve dual feasible point.

    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON

    primal = 0.5 * (R_norm2 + beta * w_l2_norm2) + alpha * w_l1_norm

    if dual_norm_XtA > alpha:
        scale = alpha / dual_norm_XtA
    else:
        scale = 1.0
    gap = (
        0.5 * (1 - scale) ** 2 * (R_norm2 + beta * w_l2_norm2)
        # The 2nd term can only be negative because of rounding errors.
        + fmax(alpha * w_l1_norm - scale * w_XtA, 0)
    )
    if gap_smaller_eps and abs(gap) <= 2 * eps * primal:
        gap = 0.0
    return gap


cdef (floating, floating, floating) gap_enet(
    unsigned int n_samples,
    unsigned int n_features,
    const floating[::1] w,
    floating alpha,  # L1 penalty
    floating beta,  # L2 penalty
    const floating[::1, :] X,
    const floating[::1] sample_weight,
    bint no_sample_weights,
    const floating[::1] X_mean,
    bint center,
    const floating[::1] R,  # current residuals = y - X @ w
    floating R_sum,
    floating[::1] XtA,  # XtA = X.T @ R - beta * w is calculated inplace
    bint positive,
    bint gap_smaller_eps,
) noexcept nogil:
    """Compute dual gap for use in enet_coordinate_descent.

    alpha > 0:            formulation A of the duality gap
    alpha = 0 & beta > 0: formulation B of the duality gap
    alpha = beta = 0:     OLS first order condition (=gradient)

    gap_smaller_eps: If 1 (True), set the dual gap to zero when the gap is around
        machine precision compared to primal. We might get gap != 0 in floating
        point arithmetic, while exact arithmetic would yield gap = 0.

    Returns
    -------
    gap : floating
        The dual gap.
    dual_norm_XtA : floating
        The dual norm of XtA.
    R_norm2 : floating
        The squared norm of the residuals, with sample weights sum(R**2 / sw).
    """
    cdef floating gap, primal
    cdef floating dual_norm_XtA
    cdef floating R_norm2
    cdef floating w_XtA
    cdef floating w_l1_norm
    cdef floating w_l2_norm2 = 0.0
    cdef unsigned int i

    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON

    # w_l2_norm2 = w @ w
    if beta > 0:
        w_l2_norm2 = _dot(n_features, &w[0], 1, &w[0], 1)
    # R_norm2 = R @ R
    if no_sample_weights:
        R_norm2 = _dot(n_samples, &R[0], 1, &R[0], 1)
    else:
        R_norm2 = 0.0
        for i in range(n_samples):
            # R is already multiplied by sample_weight
            if sample_weight[i] != 0:
                R_norm2 += (R[i] ** 2) / sample_weight[i]
    # XtA = X.T @ R - beta * w
    _copy(n_features, &w[0], 1, &XtA[0], 1)
    _gemv(ColMajor, Trans, n_samples, n_features, 1.0, &X[0, 0],
          n_samples, &R[0], 1,
          -beta, &XtA[0], 1)
    if center:
        # XtA -= R_sum * X_mean
        _axpy(n_features, -R_sum, &X_mean[0], 1, &XtA[0], 1)

    if alpha == 0:
        # ||X'R - beta * w||_2^2
        dual_norm_XtA = _dot(n_features, &XtA[0], 1, &XtA[0], 1)
        if beta == 0:
            # This is OLS, no dual gap available. Resort to first order condition
            #     X'R = 0
            #     gap = ||X'R||_2^2
            # Compare with stopping criterion of LSQR.
            gap = dual_norm_XtA
            return gap, dual_norm_XtA, R_norm2
        # This is Ridge regression, we use formulation B for the dual gap.
        # With y = R + X w, gap = primal - dual simplifies to a single square:
        #     gap = ||X'R - beta * w||_2^2 / (2 * beta)
        primal = 0.5 * (R_norm2 + beta * w_l2_norm2)
        gap = dual_norm_XtA / (2 * beta)
        if gap_smaller_eps and abs(gap) <= 2 * eps * primal:
            gap = 0.0
        return gap, dual_norm_XtA, R_norm2

    # dual_norm_XtA
    if positive:
        dual_norm_XtA = max(n_features, &XtA[0])
    else:
        dual_norm_XtA = abs_max(n_features, &XtA[0])

    # w_l1_norm = np.sum(np.abs(w))
    w_l1_norm = _asum(n_features, &w[0], 1)

    # w_XtA = w @ XtA
    w_XtA = _dot(n_features, &w[0], 1, &XtA[0], 1)

    gap = dual_gap_formulation_A(
        alpha=alpha,
        beta=beta,
        w_l1_norm=w_l1_norm,
        w_l2_norm2=w_l2_norm2,
        R_norm2=R_norm2,
        w_XtA=w_XtA,
        dual_norm_XtA=dual_norm_XtA,
        gap_smaller_eps=gap_smaller_eps,
    )
    return gap, dual_norm_XtA, R_norm2


def enet_coordinate_descent(
    floating[::1] w,
    floating alpha,
    floating beta,
    const floating[::1, :] X,
    const floating[::1] y,
    const floating[::1] sample_weight,
    const floating[::1] X_mean,
    unsigned int max_iter,
    floating tol,
    object rng,
    bint random=0,
    bint positive=0,
    bint do_screening=1,
    bint early_stopping=1,
    floating[::1] R=None,
    floating[::1] norm2_cols_X=None,
):
    """
    Cython version of the coordinate descent algorithm for Elastic-Net regression.

    The algorithm mostly follows [Friedman 2010].
    We minimize the primal

        P(w) = 1/2 ||y - X w||_2^2 + alpha ||w||_1 + beta/2 ||w||_2^2

    The dual for beta = 0, see e.g. [Fercoq 2015] with v = alpha * theta, is

        D(v) = -1/2 ||v||_2^2 + y' v    (formulation A)

    with dual feasible condition ||X^T v||_inf <= alpha.
    For beta > 0, one uses extended versions of X and y by adding n_features rows

        X -> (           X)    y -> (y)
             (sqrt(beta) I)         (0)

    Note that the residual R = y - X w is an important ingredient for the estimation of
    a dual feasible point v.
    At optimum of primal w* and dual v*, one has

        v* = y - X w*

    The duality gap is

        G(w, v) = P(w) - D(v) <= P(w) - P(w*)

    Strong duality holds: G(w*, v*) = 0.
    For testing convergence, one uses G(w, v) with current w and uses

        v = R                            if ||X^T R||_inf <= alpha
        v = R * alpha / ||X^T R||_inf    else

    The final stopping criterion is based on the duality gap

        G(w, v) <= tol ||y||_2^2

    The tolerance here is multiplied by ||y||_2^2 to have an inequality that scales the
    same on both sides and because one has G(0, 0) = 1/2 ||y||_2^2.

    Note:
    The above dual D(v) and duality gap G require alpha > 0 because of the dual
    feasible condition.
    There is, however, an alternative dual formulation, see [Dünner 2016] 5.2.3 and
    https://github.com/scikit-learn/scikit-learn/issues/22836:

        D(v) = -1/2 ||v||_2^2 + y' v
               -1/(2 beta) sum_j (|X_j' v| - alpha)_+^2    (formulation B)

    The dual feasible set is v element real numbers. It requires beta > 0, but
    alpha = 0 is allowed. Strong duality holds and at optimum, v* = y - X w*.

    If X_mean is given, X is replaced by Z = X - X_mean without ever computing Z. With
    sample weights sw, the squared error becomes 1/2 * sum(sw * (y - Z w)^2), and
    X_mean must be the weighted average of X (per column), see
    enet_coordinate_descent_sparse.

    Further Parameters
    ------------------
    random : bint, default=0 (False)
        If False, uses cyclic coordinate descent. If True, pick features at random.
    positive : bint, default=0 (False)
        If set to True, forces coefficients w to be positive.
    do_screening : bint, default=1 (True)
        If set to True, use gap safe screening rules to screen coefficients
        (exclude early based on dual gap).
    early_stopping : bint, default=1 (True)
        If set to True, check for convergence (with the dual gap) before entering the
        main iteration loop.
    R : memoryview or ndarray of shape (n_samples,) or None, default=None
        Initial value of the residual `R = y - X @ w`. If None, it will be computed.
        See `R_and_X_colnorm2` for how sample_weight and X_mean are taken into
        account.
    norm2_cols_X : memoryview or ndarray of shape (n_features,) or None, default=None
        Squared column norms of X. If None, it will be computed.

    Returns
    -------
    w : ndarray of shape (n_features,)
        ElasticNet coefficients.
    gap : float
        Achieved dual gap.
    tol : float
        Equals input `tol` times `np.dot(y, y)`. The tolerance used for the dual gap.
    n_iter : int
        Number of coordinate descent iterations.

    References
    ----------
    .. [Friedman 2010]
       Jerome H. Friedman, Trevor Hastie, Rob Tibshirani. (2010)
       Regularization Paths for Generalized Linear Models via Coordinate Descent
       https://www.jstatsoft.org/article/view/v033i01

    .. [Fercoq 2015]
       Olivier Fercoq, Alexandre Gramfort, Joseph Salmon. (2015)
       Mind the duality gap: safer rules for the Lasso
       https://arxiv.org/abs/1505.03410

    .. [Dünner 2016]
       Celestine Dünner, Simon Forte, Martin Takác, Martin Jaggi. (2016).
       Primal-Dual Rates and Certificates. In ICML 2016.
       https://arxiv.org/abs/1602.05205
    """

    if floating is float:
        dtype = np.float32
    else:
        dtype = np.float64

    # get the data information into easy vars
    cdef unsigned int n_samples = X.shape[0]
    cdef unsigned int n_features = X.shape[1]

    cdef floating[::1] XtA = np.empty(n_features, dtype=dtype)
    cdef const floating[::1] yw

    cdef floating d_j
    cdef floating Xj_theta
    cdef floating tmp
    cdef floating w_j
    cdef floating d_w_max
    cdef floating w_max
    cdef floating d_w_j
    cdef floating gap = tol + 1.0
    cdef floating d_w_tol = tol
    cdef bint may_stop
    cdef floating dual_norm_XtA
    cdef floating radius
    cdef floating y_norm2
    cdef floating R_sum = 0.0
    cdef floating R_shift = 0.0
    cdef floating R_norm2
    cdef floating sw_sum = n_samples
    cdef unsigned int n_active = n_features
    cdef uint32_t[::1] active_set
    # TODO: use binset instead of array of bools
    cdef uint8_t[::1] excluded_set
    cdef unsigned int j
    cdef unsigned int n_iter = 0
    cdef unsigned int f_iter
    cdef uint32_t rand_r_state_seed = rng.randint(0, RAND_R_MAX)
    cdef uint32_t* rand_r_state = &rand_r_state_seed
    cdef bint center = False
    cdef bint no_sample_weights = sample_weight is None

    if alpha == 0:
        # No screeing without L1-penalty.
        do_screening = False

    if do_screening:
        active_set = np.empty(n_features, dtype=np.uint32)  # map [:n_active] -> j
        excluded_set = np.empty(n_features, dtype=np.uint8)

    if no_sample_weights:
        yw = y
    else:
        yw = np.multiply(sample_weight, y)
        sw_sum = np.sum(sample_weight)

    # center = (X_mean != 0).any()
    if X_mean is not None:
        for j in range(n_features):
            if X_mean[j]:
                center = True
                break

    if R is None:
        # Initial value of the residuals. Will be kept up to date in the iterations.
        R, norm2_cols_X = R_and_X_colnorm2(
            w=w, X=X, y=y, sample_weight=sample_weight, X_mean=X_mean
        )
    if center:
        R_sum = np.sum(R)
    # Note on lazy centering, which is used if X_mean is provided, Z = X - X_mean:
    # - No need to update R_sum from here on because the update terms cancel each
    #   other: w_j * np.sum(X[:,j] - X_mean[j]) = 0.
    # - An update of w[j] is applied to R without the centering, i.e. with X[:,j]
    #   instead of Z[:,j]. The centering part of the update, which is the same for
    #   all samples, is accumulated in R_shift and applied to R before R is needed
    #   as a whole. The true residual is R + sw * R_shift and
    #       Z[:,j] @ (R + sw * R_shift)
    #       = X[:,j] @ R - X_mean[j] * (R_sum - R_shift * sw_sum)
    # - R is stored with the offset -sw * R_shift, and X[:,j] @ R contains the term
    #   -R_shift * sw_sum * X_mean[j], which cancels the last term above. To limit
    #   this loss of precision, R_shift is also applied to R as soon as the norm of
    #   the offset exceeds a tenth of the norm of the true residual:
    #       R_shift**2 * sw_sum > 0.01 * R_norm2
    #   R_norm2 comes from the last gap computation and follows each coordinate
    #   update at a cost of O(1):
    #       ||R - d * Z[:,j]||^2 = ||R||^2 + d * (d * ||Z[:,j]||^2 - 2 * Z[:,j] @ R)
    #   It is not updated by the screening, which is good enough for a bound.
    #   A simpler rule is to bound R_shift by a tenth of the root mean square of y,
    #   which works about as well in practice. But y only serves as a proxy for the
    #   size of the residual there: R = y for w = 0 and ||R|| <= ||y|| at the optimum.

    with nogil:

        # tol *= np.dot(y, y)
        # with sample weights: tol *= y @ (sw * y)
        y_norm2 = _dot(n_samples, &y[0], 1, &yw[0], 1)
        tol *= y_norm2

        # Check convergence before entering the main loop.
        # We want to avoid stopping too early and set gap_smaller_eps=False.
        gap, dual_norm_XtA, R_norm2 = gap_enet(
            n_samples,
            n_features,
            w,
            alpha,
            beta,
            X,
            sample_weight,
            no_sample_weights,
            X_mean,
            center,
            R,
            R_sum,
            XtA,
            positive,
            gap_smaller_eps=False,
        )
        if early_stopping and gap <= tol:
            with gil:
                return np.asarray(w), gap, tol, 0

        # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
        if do_screening:
            radius = gap_safe_radius(gap, alpha, y_norm2)
            n_active = 0
            for j in range(n_features):
                if norm2_cols_X[j] == 0:
                    w[j] = 0
                    excluded_set[j] = 1
                    continue
                Xj_theta = XtA[j] / fmax(alpha, dual_norm_XtA)  # X[:,j] @ dual_theta
                d_j = (1 - fabs(Xj_theta)) / sqrt(norm2_cols_X[j] + beta)
                if d_j <= radius:
                    # include feature j
                    active_set[n_active] = j
                    excluded_set[j] = 0
                    n_active += 1
                else:
                    if w[j] != 0:
                        # R += w[j] * X[:,j]
                        R_shift += R_plus_wj_Xj_dense(
                            n_samples,
                            R,
                            X,
                            X_mean,
                            center,
                            sample_weight,
                            no_sample_weights,
                            w[j],
                            j,
                        )
                        w[j] = 0
                    excluded_set[j] = 1

        for n_iter in range(max_iter):
            w_max = 0.0
            d_w_max = 0.0
            for f_iter in range(n_active):  # Loop over coordinates
                if random:
                    j = rand_int(n_active, rand_r_state)
                else:
                    j = f_iter

                if do_screening:
                    j = active_set[j]

                if norm2_cols_X[j] == 0.0:
                    continue

                # Lazy centering: bound the offset of R, see note above.
                if R_shift ** 2 * sw_sum > 0.01 * R_norm2:
                    R_plus_shift(
                        n_samples, R, sample_weight, no_sample_weights, R_shift
                    )
                    R_shift = 0.0

                w_j = w[j]  # Store previous value

                # tmp = X[:,j] @ (R + w_j * X[:,j])
                tmp = _dot(n_samples, &X[0, j], 1, &R[0], 1) + w_j * norm2_cols_X[j]

                if center:
                    tmp -= (R_sum - R_shift * sw_sum) * X_mean[j]

                if positive and tmp < 0:
                    w[j] = 0.0
                else:
                    w[j] = (fsign(tmp) * fmax(fabs(tmp) - alpha, 0)
                            / (norm2_cols_X[j] + beta))

                if w[j] != w_j:
                    # R -= (w[j] - w_j) * X[:,j] # Update residual
                    R_shift += R_plus_wj_Xj_dense(
                        n_samples,
                        R,
                        X,
                        X_mean,
                        center,
                        sample_weight,
                        no_sample_weights,
                        w_j - w[j],
                        j,
                    )
                    R_norm2 += (w[j] - w_j) * (
                        (w[j] + w_j) * norm2_cols_X[j] - 2 * tmp
                    )

                # update the maximum absolute coefficient update
                d_w_j = fabs(w[j] - w_j)
                d_w_max = fmax(d_w_max, d_w_j)

                w_max = fmax(w_max, fabs(w[j]))

            may_stop = (
                w_max == 0.0
                or d_w_max / w_max <= d_w_tol
                or n_iter == max_iter - 1
                or n_active <= 1  # We have an analytical exact solution.
            )
            if may_stop or (
                do_screening and n_iter % GAP_CHECK_FREQ == GAP_CHECK_FREQ - 1
            ):
                # If may_stop, the biggest coordinate update of this iteration was
                # smaller than the tolerance: check the duality gap as ultimate
                # stopping criterion.
                # Otherwise, this is a periodic computation of the duality gap that
                # only serves the screening further below.
                # We want to stop in case the gap is small enough but not exactly 0
                # only because of floating point arithmetic, and therefore set
                # gap_smaller_eps=True.
                R_plus_shift(n_samples, R, sample_weight, no_sample_weights, R_shift)
                R_shift = 0.0
                gap, dual_norm_XtA, R_norm2 = gap_enet(
                    n_samples,
                    n_features,
                    w,
                    alpha,
                    beta,
                    X,
                    sample_weight,
                    no_sample_weights,
                    X_mean,
                    center,
                    R,
                    R_sum,
                    XtA,
                    positive,
                    gap_smaller_eps=True,
                )
                if may_stop and gap <= tol:
                    # return if we reached desired tolerance
                    break

                # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
                if do_screening:
                    radius = gap_safe_radius(gap, alpha, y_norm2)
                    n_active = 0
                    for j in range(n_features):
                        if excluded_set[j]:
                            continue
                        Xj_theta = XtA[j] / fmax(alpha, dual_norm_XtA)  # X @ dual_theta
                        d_j = (1 - fabs(Xj_theta)) / sqrt(norm2_cols_X[j] + beta)
                        if d_j <= radius:
                            # include feature j
                            active_set[n_active] = j
                            excluded_set[j] = 0
                            n_active += 1
                        else:
                            if w[j] != 0:
                                # R += w[j] * X[:,j]
                                R_shift += R_plus_wj_Xj_dense(
                                    n_samples,
                                    R,
                                    X,
                                    X_mean,
                                    center,
                                    sample_weight,
                                    no_sample_weights,
                                    w[j],
                                    j,
                                )
                                w[j] = 0
                            excluded_set[j] = 1

        else:
            # for/else, runs if for doesn't end with a `break`
            with gil:
                message = (
                    message_conv +
                    f" Duality gap: {gap:.6e}, tolerance: {tol:.3e}"
                )
                if alpha < np.finfo(np.float64).eps:
                    message += "\n" + message_ridge
                warnings.warn(message, ConvergenceWarning)

    # The screening after the last gap computation might have changed R.
    R_plus_shift(n_samples, R, sample_weight, no_sample_weights, R_shift)

    return np.asarray(w), gap, tol, n_iter + 1


cdef inline bint is_constant_sparse_column(
    const floating[::1] X_data,
    int32_t startptr,
    int32_t endptr,
    int32_t n_samples,
) noexcept nogil:
    """Return whether X_data[startptr:endptr] is a full column of a single value."""
    cdef int32_t i_ind

    if endptr - startptr != n_samples:
        return False
    for i_ind in range(startptr + 1, endptr):
        if X_data[i_ind] != X_data[startptr]:
            return False
    return True


def R_and_X_colnorm2_sparse(
    const floating[::1] w,
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1] y,
    const floating[::1] sample_weight,
    const floating[::1] X_mean,
):
    """Compute residuals and squared column norms of X.

    Z = X - X_mean
    sw = sample_weight

    Returns
    -------
    R : memoryview of shape (n_samples,)
        Residuals:
        - unweighted: R = y - Z @ w
        - weighted:   R = sw * (y - Z @ w)

    norm2_cols_X : memoryview of shape (n_samples,)
        Column norms of X:
        - unweighted: norm2_cols_X = np.sum((X - X_mean)**2, axis=0)
        - weighted:   norm2_cols_X = np.sum(sw * (X - X_mean)**2, axis=0)
    """
    cdef unsigned int n_samples = y.shape[0]
    cdef unsigned int n_features = w.shape[0]
    cdef floating tmp
    cdef floating w_j
    cdef floating X_mean_j
    cdef floating X_mean_w = 0.0
    cdef floating normalize_sum
    cdef floating sw_sum
    cdef int32_t i, i_ind
    cdef unsigned int j
    cdef int32_t startptr = X_indptr[0]
    cdef int32_t endptr
    cdef bint center = False
    cdef bint no_sample_weights = sample_weight is None

    cdef floating[::1] R = np.empty_like(y)
    cdef floating[::1] norm2_cols_X = np.empty_like(w)

    if X_mean is not None:
        # center = (X_mean != 0).any()
        for j in range(n_features):
            if X_mean[j]:
                center = True
                break
        if center and not no_sample_weights:
            sw_sum = np.sum(sample_weight)

    _copy(n_samples, &y[0], 1, &R[0], 1)
    if not no_sample_weights:
        for i in range(n_samples):
            R[i] *= sample_weight[i]

    for j in range(n_features):
        endptr = X_indptr[j + 1]
        normalize_sum = 0.0
        w_j = w[j]
        X_mean_j = X_mean[j]

        if no_sample_weights:
            for i_ind in range(startptr, endptr):
                i = X_indices[i_ind]
                normalize_sum += (X_data[i_ind] - X_mean_j) ** 2
                R[i] -= X_data[i_ind] * w_j
            norm2_cols_X[j] = normalize_sum
            if center:
                norm2_cols_X[j] += (n_samples - endptr + startptr) * X_mean_j ** 2
                X_mean_w += X_mean_j * w_j
        else:
            # R = sw * (y - np.dot(X, w))
            for i_ind in range(startptr, endptr):
                i = X_indices[i_ind]
                tmp = sample_weight[i]
                # second term will be subtracted by loop over range(n_samples)
                normalize_sum += (
                    tmp * (X_data[i_ind] - X_mean_j) ** 2 - tmp * X_mean_j ** 2
                )
                R[i] -= tmp * X_data[i_ind] * w_j
            if center:
                normalize_sum += sw_sum * X_mean_j ** 2
                X_mean_w += X_mean_j * w_j
            norm2_cols_X[j] = normalize_sum
        # A centered constant column has a tiny norm instead of 0 because of rounding
        # errors. Coordinate descent only skips a norm of exactly 0: otherwise, it
        # divides rounding errors by each other and diverges.
        if center and is_constant_sparse_column(X_data, startptr, endptr, n_samples):
            norm2_cols_X[j] = 0.0
        startptr = endptr

    if center:
        # The centering of X is the same for all samples: R += (sw *) X_mean @ w
        R_plus_shift(n_samples, R, sample_weight, no_sample_weights, X_mean_w)

    return R, norm2_cols_X


cdef inline floating R_plus_wj_Xj(
    floating[::1] R,  # out
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1] X_mean,
    bint center,
    const floating[::1] sample_weight,
    bint no_sample_weights,
    floating w_j,
    unsigned int j,
) noexcept nogil:
    """R += w_j * X[:,j] without the centering of X, which is returned as shift.

    Only the non-zero elements of X[:,j] are touched. The centering part of the
    update, R -= w_j * X_mean[j], is the same for all samples. The caller is expected
    to accumulate the returned shifts and to apply them later with R_plus_shift.

    Returns
    -------
    shift : floating
        The part of the update that is not applied to R: -w_j * X_mean[j] if center,
        else 0.
    """
    cdef int32_t i, i_ind
    cdef int32_t startptr = X_indptr[j]
    cdef int32_t endptr = X_indptr[j + 1]
    cdef floating sw
    if no_sample_weights:
        for i_ind in range(startptr, endptr):
            i = X_indices[i_ind]
            R[i] += X_data[i_ind] * w_j
    else:
        for i_ind in range(startptr, endptr):
            i = X_indices[i_ind]
            sw = sample_weight[i]
            R[i] += sw * X_data[i_ind] * w_j
    if center:
        return -w_j * X_mean[j]
    return 0.0


cdef (floating, floating, floating) gap_enet_sparse(
    unsigned int n_samples,
    unsigned int n_features,
    const floating[::1] w,
    floating alpha,  # L1 penalty
    floating beta,  # L2 penalty
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1] sample_weight,
    bint no_sample_weights,
    const floating[::1] X_mean,
    bint center,
    const floating[::1] R,  # current residuals = y - X @ w
    floating R_sum,
    floating[::1] XtA,  # XtA = X.T @ R - beta * w is calculated inplace
    bint positive,
    bint gap_smaller_eps,
) noexcept nogil:
    """Compute dual gap for use in enet_coordinate_descent_sparse.

    alpha > 0:            formulation A of the duality gap
    alpha = 0 & beta > 0: formulation B of the duality gap
    alpha = beta = 0:     OLS first order condition (=gradient)

    Returns
    -------
    gap : floating
        The dual gap.
    dual_norm_XtA : floating
        The dual norm of XtA.
    R_norm2 : floating
        The squared norm of the residuals, with sample weights sum(R**2 / sw).
    """
    cdef floating gap, primal
    cdef floating dual_norm_XtA
    cdef floating R_norm2
    cdef floating w_XtA
    cdef floating w_l1_norm
    cdef floating w_l2_norm2 = 0.0
    cdef unsigned int i, j
    cdef int32_t i_ind

    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON

    # w_l2_norm2 = w @ w
    if beta > 0:
        w_l2_norm2 = _dot(n_features, &w[0], 1, &w[0], 1)
    # R_norm2 = R @ R
    if no_sample_weights:
        R_norm2 = _dot(n_samples, &R[0], 1, &R[0], 1)
    else:
        R_norm2 = 0.0
        for i in range(n_samples):
            # R is already multiplied by sample_weight
            if sample_weight[i] != 0:
                R_norm2 += (R[i] ** 2) / sample_weight[i]
    # XtA = X.T @ R - beta * w
    # sparse X.T @ dense R
    for j in range(n_features):
        XtA[j] = 0.0
        for i_ind in range(X_indptr[j], X_indptr[j + 1]):
            XtA[j] += X_data[i_ind] * R[X_indices[i_ind]]

        if center:
            XtA[j] -= X_mean[j] * R_sum
        XtA[j] -= beta * w[j]

    if alpha == 0:
        # ||X'R - beta * w||_2^2
        dual_norm_XtA = _dot(n_features, &XtA[0], 1, &XtA[0], 1)
        if beta == 0:
            # This is OLS, no dual gap available. Resort to first order condition
            #     X'R = 0
            #     gap = ||X'R||_2^2
            # Compare with stopping criterion of LSQR.
            gap = dual_norm_XtA
            return gap, dual_norm_XtA, R_norm2
        # This is Ridge regression, we use formulation B for the dual gap.
        # With y = R + X w, gap = primal - dual simplifies to a single square:
        #     gap = ||X'R - beta * w||_2^2 / (2 * beta)
        primal = 0.5 * (R_norm2 + beta * w_l2_norm2)
        gap = dual_norm_XtA / (2 * beta)
        if gap_smaller_eps and abs(gap) <= 2 * eps * primal:
            gap = 0.0
        return gap, dual_norm_XtA, R_norm2

    # dual_norm_XtA
    if positive:
        dual_norm_XtA = max(n_features, &XtA[0])
    else:
        dual_norm_XtA = abs_max(n_features, &XtA[0])

    # w_l1_norm = np.sum(np.abs(w))
    w_l1_norm = _asum(n_features, &w[0], 1)

    # w_XtA = w @ XtA
    w_XtA = _dot(n_features, &w[0], 1, &XtA[0], 1)

    gap = dual_gap_formulation_A(
        alpha=alpha,
        beta=beta,
        w_l1_norm=w_l1_norm,
        w_l2_norm2=w_l2_norm2,
        R_norm2=R_norm2,
        w_XtA=w_XtA,
        dual_norm_XtA=dual_norm_XtA,
        gap_smaller_eps=gap_smaller_eps,
    )
    return gap, dual_norm_XtA, R_norm2


def enet_coordinate_descent_sparse(
    floating[::1] w,
    floating alpha,
    floating beta,
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1] y,
    const floating[::1] sample_weight,
    const floating[::1] X_mean,
    unsigned int max_iter,
    floating tol,
    object rng,
    bint random=0,
    bint positive=0,
    bint do_screening=1,
    bint early_stopping=1,
    floating[::1] R=None,
    floating[::1] norm2_cols_X=None,
):
    """Cython version of the coordinate descent algorithm for Elastic-Net

    We minimize:

        1/2 * norm(y - Z w, 2)^2 + alpha * norm(w, 1) + (beta/2) * norm(w, 2)^2

    where Z = X - X_mean.
    With sample weights sw, this becomes

        1/2 * sum(sw * (y - Z w)^2, axis=0) + alpha * norm(w, 1)
        + (beta/2) * norm(w, 2)^2

    and X_mean is the weighted average of X (per column).

    The rest is the same as enet_coordinate_descent, but for sparse X.

    Further Parameters
    ------------------
    random : bint, default=0 (False)
        If False, uses cyclic coordinate descent. If True, pick features at random.
    positive : bint, default=0 (False)
        If set to True, forces coefficients w to be positive.
    do_screening : bint, default=1 (True)
        If set to True, use gap safe screening rules to screen coefficients
        (exclude early based on dual gap).
    early_stopping : bint, default=1 (True)
        If set to True, check for convergence (with the dual gap) before entering the
        main iteration loop.
    R : memoryview or ndarray of shape (n_samples,) or None, default=None
        Initial value of the residual `R = y - X @ w`. If None, it will be computed.
        See `R_and_X_colnorm2_sparse` for how sample_weight and X_mean are taken
        into account.
    norm2_cols_X : memoryview or ndarray of shape (n_features,) or None, default=None
        Squared column norms of X. If None, it will be computed.

    Returns
    -------
    w : ndarray of shape (n_features,)
        ElasticNet coefficients.
    gap : float
        Achieved dual gap.
    tol : float
        Equals input `tol` times `np.dot(y, y)`. The tolerance used for the dual gap.
    n_iter : int
        Number of coordinate descent iterations.
    """
    # Notes for sample_weight:
    # For dense X, one centers X and y and then rescales them by sqrt(sample_weight).
    # Here, for sparse X, we get the sample_weight averaged center X_mean. We take care
    # that every calculation results as if we had rescaled y and X (and therefore also
    # X_mean) by sqrt(sample_weight) without actually calculating the square root.
    # We work with:
    #     yw = sample_weight * y
    #     R = sample_weight * residual
    #     norm2_cols_X = np.sum(sample_weight * (X - X_mean)**2, axis=0)

    if floating is float:
        dtype = np.float32
    else:
        dtype = np.float64

    # get the data information into easy vars
    cdef unsigned int n_samples = y.shape[0]
    cdef unsigned int n_features = w.shape[0]

    cdef floating[::1] XtA = np.empty(n_features, dtype=dtype)
    cdef const floating[::1] yw

    cdef floating d_j
    cdef floating Xj_theta
    cdef floating tmp
    cdef floating w_j
    cdef floating d_w_max
    cdef floating w_max
    cdef floating d_w_j
    cdef floating gap = tol + 1.0
    cdef floating d_w_tol = tol
    cdef bint may_stop
    cdef floating dual_norm_XtA
    cdef floating radius
    cdef floating y_norm2
    cdef floating X_mean_j
    cdef floating R_sum = 0.0
    cdef floating R_shift = 0.0
    cdef floating R_norm2
    cdef floating sw_sum = n_samples
    cdef unsigned int n_active = n_features
    cdef uint32_t[::1] active_set
    # TODO: use binset instead of array of bools
    cdef uint8_t[::1] excluded_set
    cdef int32_t i, i_ind
    cdef unsigned int j
    cdef unsigned int n_iter = 0
    cdef unsigned int f_iter
    cdef int32_t startptr = X_indptr[0]
    cdef int32_t endptr
    cdef uint32_t rand_r_state_seed = rng.randint(0, RAND_R_MAX)
    cdef uint32_t* rand_r_state = &rand_r_state_seed
    cdef bint center = False
    cdef bint no_sample_weights = sample_weight is None

    if alpha == 0:
        # No screeing without L1-penalty.
        do_screening = False

    if do_screening:
        active_set = np.empty(n_features, dtype=np.uint32)  # map [:n_active] -> j
        excluded_set = np.empty(n_features, dtype=np.uint8)

    if no_sample_weights:
        yw = y
    else:
        yw = np.multiply(sample_weight, y)
        sw_sum = np.sum(sample_weight)

    # center = (X_mean != 0).any()
    if X_mean is not None:
        for j in range(n_features):
            if X_mean[j]:
                center = True
                break

    if R is None:
        # Initial value of the residuals. Will be kept up to date in the iterations.
        R, norm2_cols_X = R_and_X_colnorm2_sparse(
            w=w,
            X_data=X_data,
            X_indices=X_indices,
            X_indptr=X_indptr,
            y=y,
            sample_weight=sample_weight,
            X_mean=X_mean,
        )
    R_sum = np.sum(R)
    # Note: See enet_coordinate_descent for lazy centering with R_sum, R_shift and
    # R_norm2. For sparse X, an update of w[j] then only touches the non-zero
    # elements of X[:,j] in R.

    with nogil:

        # tol *= np.dot(y, y)
        # with sample weights: tol *= y @ (sw * y)
        y_norm2 = _dot(n_samples, &y[0], 1, &yw[0], 1)
        tol *= y_norm2

        # Check convergence before entering the main loop.
        # We want to avoid stopping too early and set gap_smaller_eps=False.
        gap, dual_norm_XtA, R_norm2 = gap_enet_sparse(
            n_samples,
            n_features,
            w,
            alpha,
            beta,
            X_data,
            X_indices,
            X_indptr,
            sample_weight,
            no_sample_weights,
            X_mean,
            center,
            R,
            R_sum,
            XtA,
            positive,
            gap_smaller_eps=False,
        )
        if early_stopping and gap <= tol:
            with gil:
                return np.asarray(w), gap, tol, 0

        # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
        if do_screening:
            radius = gap_safe_radius(gap, alpha, y_norm2)
            n_active = 0
            for j in range(n_features):
                if norm2_cols_X[j] == 0:
                    w[j] = 0
                    excluded_set[j] = 1
                    continue
                Xj_theta = XtA[j] / fmax(alpha, dual_norm_XtA)  # X[:,j] @ dual_theta
                d_j = (1 - fabs(Xj_theta)) / sqrt(norm2_cols_X[j] + beta)
                if d_j <= radius:
                    # include feature j
                    active_set[n_active] = j
                    excluded_set[j] = 0
                    n_active += 1
                else:
                    if w[j] != 0:
                        # R += w[j] * X[:,j]
                        R_shift += R_plus_wj_Xj(
                            R,
                            X_data,
                            X_indices,
                            X_indptr,
                            X_mean,
                            center,
                            sample_weight,
                            no_sample_weights,
                            w[j],
                            j,
                        )
                        w[j] = 0
                    excluded_set[j] = 1

        for n_iter in range(max_iter):
            w_max = 0.0
            d_w_max = 0.0
            for f_iter in range(n_active):  # Loop over coordinates
                if random:
                    j = rand_int(n_active, rand_r_state)
                else:
                    j = f_iter

                if do_screening:
                    j = active_set[j]

                if norm2_cols_X[j] == 0.0:
                    continue

                # Lazy centering: bound the offset of R.
                if R_shift ** 2 * sw_sum > 0.01 * R_norm2:
                    R_plus_shift(
                        n_samples, R, sample_weight, no_sample_weights, R_shift
                    )
                    R_shift = 0.0

                startptr = X_indptr[j]
                endptr = X_indptr[j + 1]
                w_j = w[j]  # Store previous value
                X_mean_j = X_mean[j]

                # tmp = X[:,j] @ (R + w_j * X[:,j])
                tmp = 0.0
                for i_ind in range(startptr, endptr):
                    i = X_indices[i_ind]
                    tmp += R[i] * X_data[i_ind]
                tmp += w_j * norm2_cols_X[j]

                if center:
                    tmp -= (R_sum - R_shift * sw_sum) * X_mean_j

                if positive and tmp < 0.0:
                    w[j] = 0.0
                else:
                    w[j] = fsign(tmp) * fmax(fabs(tmp) - alpha, 0) \
                            / (norm2_cols_X[j] + beta)

                if w[j] != w_j:
                    # R -=  (w[j] - w_j) * X[:,j] # Update residual
                    R_shift += R_plus_wj_Xj(
                        R,
                        X_data,
                        X_indices,
                        X_indptr,
                        X_mean,
                        center,
                        sample_weight,
                        no_sample_weights,
                        w_j - w[j],
                        j,
                    )
                    R_norm2 += (w[j] - w_j) * (
                        (w[j] + w_j) * norm2_cols_X[j] - 2 * tmp
                    )

                # update the maximum absolute coefficient update
                d_w_j = fabs(w[j] - w_j)
                d_w_max = fmax(d_w_max, d_w_j)

                w_max = fmax(w_max, fabs(w[j]))

            may_stop = (
                w_max == 0.0
                or d_w_max / w_max <= d_w_tol
                or n_iter == max_iter - 1
                or n_active <= 1  # We have an analytical exact solution.
            )
            if may_stop or (
                do_screening and n_iter % GAP_CHECK_FREQ == GAP_CHECK_FREQ - 1
            ):
                # If may_stop, the biggest coordinate update of this iteration was
                # smaller than the tolerance: check the duality gap as ultimate
                # stopping criterion.
                # Otherwise, this is a periodic computation of the duality gap that
                # only serves the screening further below.
                # We want to stop in case the gap is small enough but not exactly 0
                # only because of floating point arithmetic, and therefore set
                # gap_smaller_eps=True.
                R_plus_shift(n_samples, R, sample_weight, no_sample_weights, R_shift)
                R_shift = 0.0
                gap, dual_norm_XtA, R_norm2 = gap_enet_sparse(
                    n_samples,
                    n_features,
                    w,
                    alpha,
                    beta,
                    X_data,
                    X_indices,
                    X_indptr,
                    sample_weight,
                    no_sample_weights,
                    X_mean,
                    center,
                    R,
                    R_sum,
                    XtA,
                    positive,
                    gap_smaller_eps=True,
                )

                if may_stop and gap <= tol:
                    # return if we reached desired tolerance
                    break

                # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
                if do_screening:
                    radius = gap_safe_radius(gap, alpha, y_norm2)
                    n_active = 0
                    for j in range(n_features):
                        if excluded_set[j]:
                            continue
                        Xj_theta = XtA[j] / fmax(alpha, dual_norm_XtA)  # X @ dual_theta
                        d_j = (1 - fabs(Xj_theta)) / sqrt(norm2_cols_X[j] + beta)
                        if d_j <= radius:
                            # include feature j
                            active_set[n_active] = j
                            excluded_set[j] = 0
                            n_active += 1
                        else:
                            if w[j] != 0:
                                # R += w[j] * X[:,j]
                                R_shift += R_plus_wj_Xj(
                                    R,
                                    X_data,
                                    X_indices,
                                    X_indptr,
                                    X_mean,
                                    center,
                                    sample_weight,
                                    no_sample_weights,
                                    w[j],
                                    j,
                                )
                                w[j] = 0
                            excluded_set[j] = 1

        else:
            # for/else, runs if for doesn't end with a `break`
            with gil:
                message = (
                    message_conv +
                    f" Duality gap: {gap:.6e}, tolerance: {tol:.3e}"
                )
                if alpha < np.finfo(np.float64).eps:
                    message += "\n" + message_ridge
                warnings.warn(message, ConvergenceWarning)

    # The screening after the last gap computation might have changed R.
    R_plus_shift(n_samples, R, sample_weight, no_sample_weights, R_shift)

    return np.asarray(w), gap, tol, n_iter + 1


cdef (floating, floating) gap_enet_gram(
    unsigned int n_features,
    const floating[::1] w,
    floating alpha,  # L1 penalty
    floating beta,  # L2 penalty
    const floating[::1] Qw,
    const floating[::1] q,
    const floating y_norm2,
    floating[::1] XtA,  # XtA = X.T @ R - beta * w is calculated inplace
    bint positive,
    bint gap_smaller_eps,
) noexcept nogil:
    """Compute dual gap for use in enet_coordinate_descent.

    alpha > 0:            formulation A of the duality gap
    alpha = 0 & beta > 0: formulation B of the duality gap
    alpha = beta = 0:     OLS first order condition (=gradient)
    """
    cdef floating gap, primal
    cdef floating dual_norm_XtA
    cdef floating R_norm2
    cdef floating w_XtA
    cdef floating w_l1_norm
    cdef floating w_l2_norm2 = 0.0
    cdef floating q_dot_w
    cdef floating wQw
    cdef unsigned int j

    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON

    # w_l2_norm2 = w @ w
    if beta > 0:
        w_l2_norm2 = _dot(n_features, &w[0], 1, &w[0], 1)
    # q_dot_w = w @ q
    q_dot_w = _dot(n_features, &w[0], 1, &q[0], 1)
    # wQw = w @ Q @ w
    wQw = _dot(n_features, &w[0], 1, &Qw[0], 1)
    # R_norm2 = R @ R, residual R = y - Xw
    R_norm2 = y_norm2 + wQw - 2.0 * q_dot_w
    # XtA = X.T @ R - beta * w = X.T @ y - X.T @ X @ w - beta * w
    for j in range(n_features):
        XtA[j] = q[j] - Qw[j] - beta * w[j]

    if alpha == 0:
        # ||X'R - beta * w||_2^2
        dual_norm_XtA = _dot(n_features, &XtA[0], 1, &XtA[0], 1)
        if beta == 0:
            # This is OLS, no dual gap available. Resort to first order condition
            #     X'R = 0
            #     gap = ||X'R||_2^2
            # Compare with stopping criterion of LSQR.
            gap = dual_norm_XtA
            return gap, dual_norm_XtA
        # This is Ridge regression, we use formulation B for the dual gap.
        # With y = R + X w, gap = primal - dual simplifies to a single square:
        #     gap = ||X'R - beta * w||_2^2 / (2 * beta)
        primal = 0.5 * (R_norm2 + beta * w_l2_norm2)
        gap = dual_norm_XtA / (2 * beta)
        if gap_smaller_eps and abs(gap) <= 2 * eps * primal:
            gap = 0.0
        return gap, dual_norm_XtA

    # dual_norm_XtA
    if positive:
        dual_norm_XtA = max(n_features, &XtA[0])
    else:
        dual_norm_XtA = abs_max(n_features, &XtA[0])

    # w_l1_norm = np.sum(np.abs(w))
    w_l1_norm = _asum(n_features, &w[0], 1)

    # w_XtA = w @ XtA
    w_XtA = _dot(n_features, &w[0], 1, &XtA[0], 1)

    gap = dual_gap_formulation_A(
        alpha=alpha,
        beta=beta,
        w_l1_norm=w_l1_norm,
        w_l2_norm2=w_l2_norm2,
        R_norm2=R_norm2,
        w_XtA=w_XtA,
        dual_norm_XtA=dual_norm_XtA,
        gap_smaller_eps=gap_smaller_eps,
    )
    return gap, dual_norm_XtA


def enet_coordinate_descent_gram(
    floating[::1] w,
    floating alpha,
    floating beta,
    const floating[:, ::1] Q,
    const floating[::1] q,
    floating y_norm2,
    unsigned int max_iter,
    floating tol,
    object rng,
    bint random=0,
    bint positive=0,
    bint do_screening=1,
    bint early_stopping=1,
    floating[::1] Qw=None,
):
    """Cython version of the coordinate descent algorithm
        for Elastic-Net regression

        We minimize

        (1/2) * w^T Q w - q^T w + alpha norm(w, 1) + (beta/2) * norm(w, 2)^2
        +1/2 * y_norm2

        which amount to the Elastic-Net problem when:
        Q = X^T X (Gram matrix)
        q = X^T y
        y_norm2 = y^T y

        Note that `y_norm2` has no influence on the coordinate updates. It only enters
        the dual gap and the scaling of the tolerance `tol`.

    Further Parameters
    ------------------
    random : bint, default=0 (False)
        If False, uses cyclic coordinate descent. If True, pick features at random.
    positive : bint, default=0 (False)
        If set to True, forces coefficients w to be positive.
    do_screening : bint, default=1 (True)
        If set to True, use gap safe screening rules to screen coefficients
        (exclude early based on dual gap).
    early_stopping : bint, default=1 (True)
        If set to True, check for convergence (with the dual gap) before entering the
        main iteration loop.
    Qw : memoryview or ndarray of shape (n_features,) or None, default=None
        Initial value of `Q @ w`. If None, it will be computed.

    Returns
    -------
    w : ndarray of shape (n_features,)
        ElasticNet coefficients.
    gap : float
        Achieved dual gap.
    tol : float
        Equals input `tol` times `y_norm2`. The tolerance used for the dual gap.
    n_iter : int
        Number of coordinate descent iterations.
    """

    if floating is float:
        dtype = np.float32
    else:
        dtype = np.float64

    # get the data information into easy vars
    cdef unsigned int n_features = Q.shape[0]

    cdef floating[::1] XtA = np.zeros(n_features, dtype=dtype)

    cdef floating d_j
    cdef floating radius
    cdef floating Xj_theta
    cdef floating tmp
    cdef floating w_j
    cdef floating d_w_max
    cdef floating w_max
    cdef floating d_w_j
    cdef floating gap = tol + 1.0
    cdef floating d_w_tol = tol
    cdef bint may_stop
    cdef floating dual_norm_XtA
    cdef unsigned int n_active = n_features
    cdef uint32_t[::1] active_set
    # TODO: use binset instead of array of bools
    cdef uint8_t[::1] excluded_set
    cdef unsigned int j
    cdef unsigned int n_iter = 0
    cdef unsigned int f_iter
    cdef uint32_t rand_r_state_seed = rng.randint(0, RAND_R_MAX)
    cdef uint32_t* rand_r_state = &rand_r_state_seed

    if alpha == 0:
        # No screeing without L1-penalty.
        do_screening = False

    if do_screening:
        active_set = np.empty(n_features, dtype=np.uint32)  # map [:n_active] -> j
        excluded_set = np.empty(n_features, dtype=np.uint8)

    if Qw is None:
        # Initial value of Qw. Will be kept up to date in the iterations.
        Qw = np.dot(Q, w)

    with nogil:
        tol *= y_norm2

        # Check convergence before entering the main loop.
        # We want to avoid stopping too early and set gap_smaller_eps=False.
        gap, dual_norm_XtA = gap_enet_gram(
            n_features, w, alpha, beta, Qw, q, y_norm2, XtA, positive,
            gap_smaller_eps=False,
        )
        if early_stopping and 0 <= gap <= tol:
            # Only if gap >=0 as singular Q may cause dubious values of gap.
            with gil:
                return np.asarray(w), gap, tol, 0

        # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
        if do_screening:
            radius = gap_safe_radius(gap, alpha, y_norm2)
            n_active = 0
            for j in range(n_features):
                if Q[j, j] == 0:
                    w[j] = 0
                    excluded_set[j] = 1
                    continue
                Xj_theta = XtA[j] / fmax(alpha, dual_norm_XtA)  # X[:,j] @ dual_theta
                d_j = (1 - fabs(Xj_theta)) / sqrt(Q[j, j] + beta)
                if d_j <= radius:
                    # include feature j
                    active_set[n_active] = j
                    excluded_set[j] = 0
                    n_active += 1
                else:
                    if w[j] != 0:
                        # Qw -= w[j] * Q[j]  # Update Qw = Q @ w
                        _axpy(n_features, -w[j], &Q[j, 0], 1, &Qw[0], 1)
                        w[j] = 0
                    excluded_set[j] = 1

        for n_iter in range(max_iter):
            w_max = 0.0
            d_w_max = 0.0
            for f_iter in range(n_active):  # Loop over coordinates
                if random:
                    j = rand_int(n_active, rand_r_state)
                else:
                    j = f_iter

                if do_screening:
                    j = active_set[j]

                if Q[j, j] == 0.0:
                    continue

                w_j = w[j]  # Store previous value

                # if Q = X.T @ X then tmp = X[:,j] @ (y - X @ w + X[:, j] * w_j)
                tmp = q[j] - Qw[j] + w_j * Q[j, j]

                if positive and tmp < 0:
                    w[j] = 0.0
                else:
                    w[j] = fsign(tmp) * fmax(fabs(tmp) - alpha, 0) \
                        / (Q[j, j] + beta)

                if w[j] != w_j:
                    # Qw += (w[j] - w_j) * Q[j]  # Update Qw = Q @ w
                    _axpy(n_features, w[j] - w_j, &Q[j, 0], 1, &Qw[0], 1)

                # update the maximum absolute coefficient update
                d_w_j = fabs(w[j] - w_j)
                if d_w_j > d_w_max:
                    d_w_max = d_w_j

                if fabs(w[j]) > w_max:
                    w_max = fabs(w[j])

            may_stop = (
                w_max == 0.0
                or d_w_max / w_max <= d_w_tol
                or n_iter == max_iter - 1
                or n_active <= 1  # We have an analytical exact solution.
            )
            if may_stop or (
                do_screening and n_iter % GAP_CHECK_FREQ == GAP_CHECK_FREQ - 1
            ):
                # If may_stop, the biggest coordinate update of this iteration was
                # smaller than the tolerance: check the duality gap as ultimate
                # stopping criterion.
                # Otherwise, this is a periodic computation of the duality gap that
                # only serves the screening further below.
                # We want to stop in case the gap is small enough but not exactly 0
                # only because of floating point arithmetic, and therefore set
                # gap_smaller_eps=True.
                gap, dual_norm_XtA = gap_enet_gram(
                    n_features, w, alpha, beta, Qw, q, y_norm2, XtA, positive,
                    gap_smaller_eps=True,
                )

                if may_stop and gap <= tol:
                    # return if we reached desired tolerance
                    break

                # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
                if do_screening:
                    radius = gap_safe_radius(gap, alpha, y_norm2)
                    n_active = 0
                    for j in range(n_features):
                        if excluded_set[j]:
                            continue
                        Xj_theta = XtA[j] / fmax(alpha, dual_norm_XtA)  # X @ dual_theta
                        d_j = (1 - fabs(Xj_theta)) / sqrt(Q[j, j] + beta)
                        if d_j <= radius:
                            # include feature j
                            active_set[n_active] = j
                            excluded_set[j] = 0
                            n_active += 1
                        else:
                            if w[j] != 0:
                                # Qw -= w[j] * Q[j]  # Update Qw = Q @ w
                                _axpy(n_features, -w[j], &Q[j, 0], 1, &Qw[0], 1)
                                w[j] = 0
                            excluded_set[j] = 1

        else:
            # for/else, runs if for doesn't end with a `break`
            with gil:
                message = (
                    message_conv +
                    f" Duality gap: {gap:.6e}, tolerance: {tol:.3e}"
                )
                if alpha < np.finfo(np.float64).eps:
                    message += "\n" + message_ridge
                warnings.warn(message, ConvergenceWarning)

    return np.asarray(w), gap, tol, n_iter + 1


def R_and_X_colnorm2_multi_task(
    const floating[::1, :] W,
    const floating[::1, :] X,
    bint X_is_sparse,
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1, :] Y,
    const floating[::1] sample_weight,
    const floating[::1] X_mean,
):
    """Compute residuals and squared column norms of X.

    Z = X - X_mean
    sw = sample_weight

    Returns
    -------
    R : memoryview of shape (n_samples, n_tasks)
        Residuals:
        - unweighted: R = Y - Z @ W.T
        - weighted:   R = sw * (Y - Z @ W.T)

    norm2_cols_X : memoryview of shape (n_samples,)
        Column norms of X:
        - unweighted: norm2_cols_X = np.sum((X - X_mean)**2, axis=0)
        - weighted:   norm2_cols_X = np.sum(sw * (X - X_mean)**2, axis=0)
    """
    if floating is float:
        dtype = np.float32
    else:
        dtype = np.float64
    cdef unsigned int n_samples = Y.shape[0]
    cdef unsigned int n_features = W.shape[1]
    cdef unsigned int n_tasks = Y.shape[1]
    cdef floating X_mean_j
    cdef floating normalize_sum
    cdef floating sw_sum
    cdef int32_t i, i_ind
    cdef unsigned int j
    cdef int32_t startptr
    cdef int32_t endptr
    cdef bint center = False
    cdef bint no_sample_weights = sample_weight is None

    cdef floating[::1, :] R = np.empty_like(Y, order="F")  # shape (n_samples, n_tasks)
    norm2_cols_X_array = np.empty(shape=n_features, dtype=dtype)
    cdef floating[::1] norm2_cols_X = norm2_cols_X_array

    if X_is_sparse and X_mean is not None:
        # center = (X_mean != 0).any()
        for j in range(n_features):
            if X_mean[j]:
                center = True
                break
        if center and not no_sample_weights:
            sw_sum = np.sum(sample_weight)

    if not X_is_sparse:
        np.einsum("ij,ij->j", X, X, dtype=dtype, out=norm2_cols_X_array)
    else:
        for j in range(n_features):
            startptr = X_indptr[j]
            endptr = X_indptr[j + 1]
            normalize_sum = 0.0
            X_mean_j = X_mean[j]

            if no_sample_weights:
                for i_ind in range(startptr, endptr):
                    normalize_sum += (X_data[i_ind] - X_mean_j) ** 2
                if center:
                    normalize_sum += (n_samples - endptr + startptr) * X_mean_j ** 2
            else:
                for i_ind in range(startptr, endptr):
                    i = X_indices[i_ind]
                    normalize_sum += sample_weight[i] * (
                        (X_data[i_ind] - X_mean_j) ** 2 - X_mean_j ** 2
                    )
                if center:
                    normalize_sum += sw_sum * X_mean_j ** 2
            norm2_cols_X[j] = normalize_sum
            # See the comment in R_and_X_colnorm2_sparse.
            if center and is_constant_sparse_column(
                X_data, startptr, endptr, n_samples
            ):
                norm2_cols_X[j] = 0.0

    _copy(n_samples * n_tasks, &Y[0, 0], 1, &R[0, 0], 1)
    if not no_sample_weights and X_is_sparse:
        for t in range(n_tasks):
            for i in range(n_samples):
                R[i, t] *= sample_weight[i]
    for j in range(n_features):
        for t in range(n_tasks):
            if W[t, j] != 0:
                if not X_is_sparse:
                    _axpy(n_samples, -W[t, j], &X[0, j], 1, &R[0, t], 1)
                else:
                    if no_sample_weights:
                        sparse_axpy(j, -W[t, j], X_data, X_indices, X_indptr, R[:, t])
                    else:
                        startptr = X_indptr[j]
                        endptr = X_indptr[j + 1]
                        for i_ind in range(startptr, endptr):
                            i = X_indices[i_ind]
                            R[i, t] -= sample_weight[i] * X_data[i_ind] * W[t, j]

    if X_is_sparse and center:
        # R = Y - (X - X_mean) @ W.T
        # The centering of X is the same for all samples: R += (sw *) X_mean @ W.T
        for t in range(n_tasks):
            R_plus_shift(
                n_samples,
                R[:, t],
                sample_weight,
                no_sample_weights,
                _dot(n_features, &X_mean[0], 1, &W[t, 0], n_tasks),
            )

    return R, norm2_cols_X


cdef (floating, floating, floating) gap_enet_multi_task(
    unsigned int n_samples,
    unsigned int n_features,
    unsigned int n_tasks,
    const floating[::1, :] W,
    floating alpha,
    floating beta,
    const floating[::1, :] X,
    bint X_is_sparse,
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1] sample_weight,
    bint no_sample_weights,
    const floating[::1] X_mean,
    bint center,
    const floating[::1, :] R,  # current residuals = y - X @ W.T
    const floating[::1] R_sum,
    floating[:, ::1] XtA,  # out
    floating[::1] XtA_row_norms,  # out
    bint gap_smaller_eps,
) noexcept nogil:
    """Compute dual gap for use in enet_coordinate_descent_multi_task.

    Parameters
    ----------
    W : memoryview of shape (n_tasks, n_features)
    X : memoryview of shape (n_samples, n_features)
    R : memoryview of shape (n_samples, n_tasks)
        Current residuals = Y - X @ W.T
    XtA : memoryview of shape (n_features, n_tasks)
        Inplace calculated as XtA = X.T @ R - beta * W.T
    XtA_row_norms : memoryview of shape n_features
        Inplace calculated as np.sqrt(np.sum(XtA ** 2, axis=1))

    Returns
    -------
    gap : floating
        The dual gap.
    dual_norm_XtA : floating
        The dual norm of XtA.
    R_norm2 : floating
        The squared norm of the residuals, with sample weights sum(R**2 / sw).
    """
    cdef floating gap, primal
    cdef floating dual_norm_XtA
    cdef floating R_norm2
    cdef floating w_XtA
    cdef floating w_l21_norm
    cdef floating w_l2_norm2 = 0.0
    cdef unsigned int i, j, t

    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON

    # w_l2_norm2 = linalg.norm(W, ord="fro") ** 2
    if beta > 0:
        w_l2_norm2 = _dot(n_features * n_tasks, &W[0, 0], 1, &W[0, 0], 1)
    # R_norm2 = linalg.norm(R, ord="fro") ** 2
    if not X_is_sparse or no_sample_weights:
        R_norm2 = _dot(n_samples * n_tasks, &R[0, 0], 1, &R[0, 0], 1)
    else:  # sparse X and sample_weights
        R_norm2 = 0.0
        for t in range(n_tasks):
            for i in range(n_samples):
                # R is already multiplied by sample_weight
                if sample_weight[i] != 0:
                    R_norm2 += (R[i, t] ** 2) / sample_weight[i]
    # XtA = X.T @ R - beta * W.T
    for j in range(n_features):
        for t in range(n_tasks):
            if not X_is_sparse:
                XtA[j, t] = _dot(n_samples, &X[0, j], 1, &R[0, t], 1) - beta * W[t, j]
            else:
                XtA[j, t] = sparse_dot(j, X_data, X_indices, X_indptr, R[:, t])
                if center:
                    XtA[j, t] -= X_mean[j] * R_sum[t]
                XtA[j, t] -= beta * W[t, j]

    if alpha == 0:
        # ||X'R - beta * W.T||_F^2
        dual_norm_XtA = _dot(n_features * n_tasks, &XtA[0, 0], 1, &XtA[0, 0], 1)
        if beta == 0:
            # This is OLS, no dual gap available. Resort to first order condition
            #     X'R = 0
            #     gap = ||X'R||_2^2
            # Compare with stopping criterion of LSQR.
            gap = dual_norm_XtA
            return gap, dual_norm_XtA, R_norm2
        # This is Ridge regression, we use formulation B for the dual gap.
        # With y = R + X w, gap = primal - dual simplifies to a single square:
        #     gap = ||X'R - beta * w||_2^2 / (2 * beta)
        primal = 0.5 * (R_norm2 + beta * w_l2_norm2)
        gap = dual_norm_XtA / (2 * beta)
        if gap_smaller_eps and abs(gap) <= 2 * eps * primal:
            gap = 0.0
        return gap, dual_norm_XtA, R_norm2

    # dual_norm_XtA = np.max(np.sqrt(np.sum(XtA ** 2, axis=1)))
    dual_norm_XtA = 0.0
    for j in range(n_features):
        # np.sqrt(np.sum(XtA ** 2, axis=1))
        XtA_row_norms[j] = _nrm2(n_tasks, &XtA[j, 0], 1)
        if XtA_row_norms[j] > dual_norm_XtA:
            dual_norm_XtA = XtA_row_norms[j]

    # w_l21_norm = np.sqrt(np.sum(W ** 2, axis=0)).sum()
    w_l21_norm = 0.0
    for j in range(n_features):
        w_l21_norm += _nrm2(n_tasks, &W[0, j], 1)

    # w_XtA = np.sum(W.T * XtA)
    # Note: W is F-contiguous and XtA is C-contiguous. Therefore, W[t, j] and
    # XtA[j, t] have the same position in memory.
    w_XtA = _dot(n_features * n_tasks, &W[0, 0], 1, &XtA[0, 0], 1)

    gap = dual_gap_formulation_A(
        alpha=alpha,
        beta=beta,
        w_l1_norm=w_l21_norm,
        w_l2_norm2=w_l2_norm2,
        R_norm2=R_norm2,
        w_XtA=w_XtA,
        dual_norm_XtA=dual_norm_XtA,
        gap_smaller_eps=gap_smaller_eps,
    )
    return gap, dual_norm_XtA, R_norm2


def enet_coordinate_descent_multi_task(
    floating[::1, :] W,
    floating alpha,
    floating beta,
    const floating[::1, :] X,
    bint X_is_sparse,
    const floating[::1] X_data,
    const int32_t[::1] X_indices,
    const int32_t[::1] X_indptr,
    const floating[::1, :] Y,
    const floating[::1] sample_weight,
    const floating[::1] X_mean,
    unsigned int max_iter,
    floating tol,
    object rng,
    bint random=0,
    bint do_screening=1,
    bint early_stopping=1,
    floating[::1, :] R=None,
    floating[::1] norm2_cols_X=None,
):
    """Cython version of the coordinate descent algorithm
        for Elastic-Net multi-task regression

        We minimize

        0.5 * norm(Y - X W.T, 2)^2 + alpha * ||W.T||_21 + 0.5 * beta * norm(W.T, 2)^2

    The algorithm follows
    Noah Simon, Jerome Friedman, Trevor Hastie. 2013.
    A Blockwise Descent Algorithm for Group-penalized Multiresponse and Multinomial
    Regression
    https://doi.org/10.48550/arXiv.1311.6529

    Further Parameters
    ------------------
    random : bint, default=0 (False)
        If False, uses cyclic coordinate descent. If True, pick features at random.
    do_screening : bint, default=1 (True)
        If set to True, use gap safe screening rules to screen coefficients
        (exclude early based on dual gap).
    early_stopping : bint, default=1 (True)
        If set to True, check for convergence (with the dual gap) before entering the
        main iteration loop.
    R : memoryview or ndarray of shape (n_samples, n_tasks) or None, default=None
        Initial value of the residual `R = y - X @ W.T`. If None, it will be computed.
        See `R_and_X_colnorm2_multi_task` for how sample_weight and X_mean are taken
        into account.
    norm2_cols_X : memoryview or ndarray of shape (n_features,) or None, default=None
        Squared column norms of X. If None, it will be computed.

    Returns
    -------
    W : ndarray of shape (n_tasks, n_features)
        ElasticNet coefficients.
    gap : float
        Achieved dual gap.
    tol : float
        Equals input `tol` times `np.dot(y, y)`. The tolerance used for the dual gap.
    n_iter : int
        Number of coordinate descent iterations.
    """
    # Notes for sample_weight:
    # For dense X, one centers X and y and then rescales them by sqrt(sample_weight).
    # For sparse X, we get the sample_weight averaged center X_mean. We take care
    # that every calculation results as if we had rescaled y and X (and therefore also
    # X_mean) by sqrt(sample_weight) without actually calculating the square root.
    # We work with:
    #     yw = sample_weight * y
    #     R = sample_weight * residual
    #     norm2_cols_X = np.sum(sample_weight * (X - X_mean)**2, axis=0)

    if floating is float:
        dtype = np.float32
    else:
        dtype = np.float64

    # get the data information into easy vars
    cdef unsigned int n_samples = Y.shape[0]
    cdef unsigned int n_features = W.shape[1]
    cdef unsigned int n_tasks = Y.shape[1]

    cdef floating[:, ::1] XtA = np.empty((n_features, n_tasks), dtype=dtype)
    cdef floating[::1] XtA_row_norms = np.empty(n_features, dtype=dtype)
    cdef const floating[::1, :] Yw

    cdef floating d_j
    cdef floating Xj_theta
    cdef floating[::1] tmp = np.empty(n_tasks, dtype=dtype)
    cdef floating[::1] w_j = np.empty(n_tasks, dtype=dtype)
    cdef floating d_w_max
    cdef floating w_max
    cdef floating d_w_j
    cdef floating nn
    cdef floating W_j_abs_max
    cdef floating gap = tol + 1.0
    cdef floating d_w_tol = tol
    cdef bint may_stop
    cdef floating dual_norm_XtA
    cdef floating radius
    cdef floating y_norm2
    cdef floating[::1] R_sum
    cdef floating[::1] R_shift = np.zeros(n_tasks, dtype=dtype)
    cdef floating R_norm2
    cdef floating sw_sum = n_samples
    cdef unsigned int n_active = n_features
    cdef uint32_t[::1] active_set
    # TODO: use binset instead of array of bools
    cdef uint8_t[::1] excluded_set
    cdef unsigned int j
    cdef unsigned int t
    cdef unsigned int n_iter = 0
    cdef unsigned int f_iter
    cdef uint32_t rand_r_state_seed = rng.randint(0, RAND_R_MAX)
    cdef uint32_t* rand_r_state = &rand_r_state_seed
    cdef bint center = False
    cdef bint no_sample_weights = sample_weight is None

    if alpha == 0:
        # No screeing without L1-penalty.
        do_screening = False

    if do_screening:
        active_set = np.empty(n_features, dtype=np.uint32)  # map [:n_active] -> j
        excluded_set = np.empty(n_features, dtype=np.uint8)

    if no_sample_weights or not X_is_sparse:
        Yw = Y
    else:
        Yw = np.multiply(sample_weight[:, None], Y)
        sw_sum = np.sum(sample_weight)

    if R is None:
        # Initial value of the residuals. Will be kept up to date in the iterations.
        R, norm2_cols_X = R_and_X_colnorm2_multi_task(
            W=W,
            X=X,
            X_is_sparse=X_is_sparse,
            X_data=X_data,
            X_indices=X_indices,
            X_indptr=X_indptr,
            Y=Y,
            sample_weight=sample_weight,
            X_mean=X_mean,
        )

    if X_is_sparse and X_mean is not None:
        # center = (X_mean != 0).any()
        for j in range(n_features):
            if X_mean[j]:
                center = True
                break

        R_sum = np.sum(R, axis=0)
    # Note: See enet_coordinate_descent for lazy centering, which is used for sparse
    # X with one R_sum and one R_shift per task. R_norm2 is the sum over all tasks.

    with nogil:

        # tol = tol * linalg.norm(Y, ord='fro') ** 2
        # with sample weights: tol *= y @ (sw * y)
        y_norm2 = _dot(n_samples * n_tasks, &Y[0, 0], 1, &Yw[0, 0], 1)
        tol *= y_norm2

        # Check convergence before entering the main loop.
        # We want to avoid stopping too early and set gap_smaller_eps=False.
        gap, dual_norm_XtA, R_norm2 = gap_enet_multi_task(
            n_samples=n_samples,
            n_features=n_features,
            n_tasks=n_tasks,
            W=W,
            alpha=alpha,
            beta=beta,
            X=X,
            X_is_sparse=X_is_sparse,
            X_data=X_data,
            X_indices=X_indices,
            X_indptr=X_indptr,
            sample_weight=sample_weight,
            no_sample_weights=no_sample_weights,
            X_mean=X_mean,
            center=center,
            R=R,
            R_sum=R_sum,
            XtA=XtA,
            XtA_row_norms=XtA_row_norms,
            gap_smaller_eps=False,
        )
        if early_stopping and gap <= tol:
            with gil:
                return np.asarray(W), gap, tol, 0

        # Gap Safe Screening Rules for multi-task Lasso, see
        # https://arxiv.org/abs/1703.07285 Eq 2.2. (also arxiv:1506.03736)
        if do_screening:
            radius = gap_safe_radius(gap, alpha, y_norm2)
            n_active = 0
            for j in range(n_features):
                if norm2_cols_X[j] == 0:
                    for t in range(n_tasks):
                        W[t, j] = 0
                    excluded_set[j] = 1
                    continue
                # Xj_theta = ||X[:,j] @ dual_theta||_2
                Xj_theta = XtA_row_norms[j] / fmax(alpha, dual_norm_XtA)
                d_j = (1 - Xj_theta) / sqrt(norm2_cols_X[j] + beta)
                if d_j <= radius:
                    # include feature j
                    active_set[n_active] = j
                    excluded_set[j] = 0
                    n_active += 1
                else:
                    # R += W[:, j] * X[:, 1][:, None]
                    for t in range(n_tasks):
                        if W[t, j] != 0:
                            if not X_is_sparse:
                                _axpy(n_samples, W[t, j], &X[0, j], 1, &R[0, t], 1)
                            else:
                                R_shift[t] += R_plus_wj_Xj(
                                    R=R[:, t],
                                    X_data=X_data,
                                    X_indices=X_indices,
                                    X_indptr=X_indptr,
                                    X_mean=X_mean,
                                    center=center,
                                    sample_weight=sample_weight,
                                    no_sample_weights=no_sample_weights,
                                    w_j=W[t, j],
                                    j=j,
                                )
                            W[t, j] = 0
                    excluded_set[j] = 1

        for n_iter in range(max_iter):
            w_max = 0.0
            d_w_max = 0.0
            for f_iter in range(n_active):  # Loop over coordinates
                if random:
                    j = rand_int(n_active, rand_r_state)
                else:
                    j = f_iter

                if do_screening:
                    j = active_set[j]

                if norm2_cols_X[j] == 0.0:
                    continue

                # w_j = W[:, j] # Store previous value
                _copy(n_tasks, &W[0, j], 1, &w_j[0], 1)

                # tmp = X[:, j] @ (R + w_j * X[:,j][:, None])
                # first part: X[:, j] @ R
                #   Using BLAS Level 2:
                #   _gemv(RowMajor, Trans, n_samples, n_tasks, 1.0, &R[0, 0],
                #         n_tasks, &X[0, j], 1, 0.0, &tmp[0], 1)
                # second part: (X[:, j] @ X[:,j]) * w_j = norm2_cols * w_j
                #   Using BLAS Level 1:
                #   _axpy(n_tasks, norm2_cols[j], &w_j[0], 1, &tmp[0], 1)
                # Using BLAS Level 1 (faster for small vectors like here):
                for t in range(n_tasks):
                    if not X_is_sparse:
                        tmp[t] = _dot(n_samples, &X[0, j], 1, &R[0, t], 1)
                    else:
                        # Lazy centering: bound the offset of R.
                        if R_shift[t] ** 2 * sw_sum * n_tasks > 0.01 * R_norm2:
                            R_plus_shift(
                                n_samples,
                                R[:, t],
                                sample_weight,
                                no_sample_weights,
                                R_shift[t],
                            )
                            R_shift[t] = 0.0
                        tmp[t] = sparse_dot(j, X_data, X_indices, X_indptr, R[:, t])
                        if center:
                            tmp[t] -= (R_sum[t] - R_shift[t] * sw_sum) * X_mean[j]
                    # As we have the loop already, we use it to replace the second BLAS
                    # Level 1, i.e., _axpy, too.
                    tmp[t] += w_j[t] * norm2_cols_X[j]

                # nn = sqrt(np.sum(tmp ** 2))
                nn = _nrm2(n_tasks, &tmp[0], 1)

                # W[:, j] = tmp * fmax(1. - alpha / nn, 0) / (norm2_cols_X[j] + beta)
                _copy(n_tasks, &tmp[0], 1, &W[0, j], 1)
                _scal(n_tasks, fmax(1. - alpha / nn, 0) / (norm2_cols_X[j] + beta),
                      &W[0, j], 1)

                # Update residual
                # Using numpy:
                #   R -= (W[:, j] - w_j) * X[:, j][:, None]
                # Using BLAS Level 1 and 2:
                #   _axpy(n_tasks, -1.0, &W[0, j], 1, &w_j[0], 1)
                #   _ger(RowMajor, n_samples, n_tasks, 1.0,
                #        &X[0, j], 1, &w_j, 1,
                #        &R[0, 0], n_tasks)
                # Using BLAS Level 1 (faster for small vectors like here):
                for t in range(n_tasks):
                    if W[t, j] != w_j[t]:
                        if not X_is_sparse:
                            _axpy(n_samples, w_j[t] - W[t, j], &X[0, j], 1, &R[0, t], 1)
                        else:
                            R_shift[t] += R_plus_wj_Xj(
                                R=R[:, t],
                                X_data=X_data,
                                X_indices=X_indices,
                                X_indptr=X_indptr,
                                X_mean=X_mean,
                                center=center,
                                sample_weight=sample_weight,
                                no_sample_weights=no_sample_weights,
                                w_j=w_j[t] - W[t, j],
                                j=j,
                            )
                            R_norm2 += (W[t, j] - w_j[t]) * (
                                (W[t, j] + w_j[t]) * norm2_cols_X[j] - 2 * tmp[t]
                            )

                # update the maximum absolute coefficient update
                d_w_j = diff_abs_max(n_tasks, &W[0, j], &w_j[0])

                if d_w_j > d_w_max:
                    d_w_max = d_w_j

                W_j_abs_max = abs_max(n_tasks, &W[0, j])
                if W_j_abs_max > w_max:
                    w_max = W_j_abs_max

            may_stop = (
                w_max == 0.0
                or d_w_max / w_max <= d_w_tol
                or n_iter == max_iter - 1
                or n_active <= 1  # We have an analytical exact solution.
            )
            if may_stop or (
                do_screening and n_iter % GAP_CHECK_FREQ == GAP_CHECK_FREQ - 1
            ):
                # If may_stop, the biggest coordinate update of this iteration was
                # smaller than the tolerance: check the duality gap as ultimate
                # stopping criterion.
                # Otherwise, this is a periodic computation of the duality gap that
                # only serves the screening further below.
                # We want to stop in case the gap is small enough but not exactly 0
                # only because of floating point arithmetic, and therefore set
                # gap_smaller_eps=True.
                if center:
                    for t in range(n_tasks):
                        R_plus_shift(
                            n_samples,
                            R[:, t],
                            sample_weight,
                            no_sample_weights,
                            R_shift[t],
                        )
                        R_shift[t] = 0.0
                gap, dual_norm_XtA, R_norm2 = gap_enet_multi_task(
                    n_samples=n_samples,
                    n_features=n_features,
                    n_tasks=n_tasks,
                    W=W,
                    alpha=alpha,
                    beta=beta,
                    X=X,
                    X_is_sparse=X_is_sparse,
                    X_data=X_data,
                    X_indices=X_indices,
                    X_indptr=X_indptr,
                    sample_weight=sample_weight,
                    no_sample_weights=no_sample_weights,
                    X_mean=X_mean,
                    center=center,
                    R=R,
                    R_sum=R_sum,
                    XtA=XtA,
                    XtA_row_norms=XtA_row_norms,
                    gap_smaller_eps=True,
                )
                if may_stop and gap <= tol:
                    # return if we reached desired tolerance
                    break

                # Gap Safe Screening Rules for multi-task Lasso, see
                # https://arxiv.org/abs/1703.07285 Eq 2.2. (also arxiv:1506.03736)
                if do_screening:
                    radius = gap_safe_radius(gap, alpha, y_norm2)
                    n_active = 0
                    for j in range(n_features):
                        if excluded_set[j]:
                            continue
                        # Xj_theta = ||X[:,j] @ dual_theta||_2
                        Xj_theta = XtA_row_norms[j] / fmax(alpha, dual_norm_XtA)
                        d_j = (1 - Xj_theta) / sqrt(norm2_cols_X[j] + beta)
                        if d_j <= radius:
                            # include feature j
                            active_set[n_active] = j
                            excluded_set[j] = 0
                            n_active += 1
                        else:
                            # R += W[:, j] * X[:, 1][:, None]
                            for t in range(n_tasks):
                                if W[t, j] != 0:
                                    if not X_is_sparse:
                                        _axpy(n_samples, W[t, j], &X[0, j], 1, &R[0, t], 1)
                                    else:
                                        R_shift[t] += R_plus_wj_Xj(
                                            R=R[:, t],
                                            X_data=X_data,
                                            X_indices=X_indices,
                                            X_indptr=X_indptr,
                                            X_mean=X_mean,
                                            center=center,
                                            sample_weight=sample_weight,
                                            no_sample_weights=no_sample_weights,
                                            w_j=W[t, j],
                                            j=j,
                                        )
                                    W[t, j] = 0
                            excluded_set[j] = 1

        else:
            # for/else, runs if for doesn't end with a `break`
            with gil:
                message = (
                    message_conv +
                    f" Duality gap: {gap:.6e}, tolerance: {tol:.3e}"
                )
                if alpha < np.finfo(np.float64).eps:
                    message += "\n" + message_ridge
                warnings.warn(message, ConvergenceWarning)

    if center:
        # The screening after the last gap computation might have changed R.
        for t in range(n_tasks):
            R_plus_shift(
                n_samples, R[:, t], sample_weight, no_sample_weights, R_shift[t]
            )

    return np.asarray(W), gap, tol, n_iter + 1


cdef (floating, floating) gap_enet_multinomial(
    const floating[::1, :] w,
    floating alpha,  # L1 penalty
    floating beta,  # L2 penalty
    const floating[::1, :] X,
    bint X_is_sparse,
    floating[::1] X_data,
    int32_t[::1] X_indices,
    int32_t[::1] X_indptr,
    const floating[::1, :] LD_R,  # LD_R = LDL.L_sqrt_D_matmul(R.copy()) * sqrt_sw[:, None]
    floating[::1, :] XtA,  # XtA = (X.T @ LD_R).T - beta * w is calculated inplace
    const floating[::1, :] w_init,  # w at the start
    floating[::1, :] AtR_init,  # A'R = (X.T @ LD_R).T at the start
    floating R_norm2_init,  # R @ R at the start
    bint is_init,  # If True, we are at the start and AtR_init is set (output).
    bint gap_smaller_eps,
) noexcept nogil:
    """Compute dual gap for use in enet_coordinate_descent.

    Note that X must always be replaced by A = sqrt(D) L' X

    The residual R = b - A w is not tracked, only the rotated residual LD_R. To recover
    R from LD_R, one has to divide by sqrt(D), which can be tiny and then amplifies
    errors enormously. But the dual gap only needs ||R||_2^2. With
    R_init = b - A w_init and R = R_init - A (w - w_init), we use

        ||R||_2^2 = ||R_init||_2^2 - (w - w_init) @ (A'R_init + A'R)

    where A'R = X' LD_R is needed anyway.
    """
    cdef floating gap, primal
    cdef floating dual_norm_XtA
    cdef floating R_norm2
    cdef floating w_XtA
    cdef floating w_l1_norm = 0.0
    cdef floating w_l2_norm2 = 0.0
    cdef unsigned int n_classes = w.shape[0]
    cdef unsigned int n_features = w.shape[1]
    cdef unsigned int n_samples = LD_R.shape[0]
    cdef unsigned int j, k
    cdef int32_t i_ind

    if floating is float:
        eps = FLT_EPSILON
    else:
        eps = DBL_EPSILON

    # l2_norm2 = w @ w
    if beta > 0:
        w_l2_norm2 = _dot(n_classes * n_features, &w[0, 0], 1, &w[0, 0], 1)

    # Begin XtA = X'R -> A'R = X' L sqrt(D) R
    # XtA[:, :] = (X.T @ LD_R).T
    if not X_is_sparse:
        for k in range(n_classes):
            # XtA[k, :] = X.T @ LD_R[:, k]
            _gemv(
                ColMajor, Trans, n_samples, n_features, 1.0, &X[0, 0],
                n_samples, &LD_R[0, k], 1, 0.0, &XtA[k, 0], n_classes,
            )
    else:
        # XtA[:, :] = 0
        memset(&XtA[0, 0], 0, n_classes * n_features * sizeof(floating))
        # XtA[:, :] = X.T @ LD_R
        for j in range(n_features):
            for i_ind in range(X_indptr[j], X_indptr[j + 1]):
                for k in range(n_classes):
                    XtA[k, j] += X_data[i_ind] * LD_R[X_indices[i_ind], k]

    # Note: With fit_intercept=True, np.sum(LD_R, axis=0) == 0, see update_intercepts.
    # So centering X does not change XtA.
    # End XtA

    # R_norm2 = ||R_init||_2^2 - (w - w_init) @ (A'R_init + A'R)
    if is_init:
        _copy(n_classes * n_features, &XtA[0, 0], 1, &AtR_init[0, 0], 1)
        R_norm2 = R_norm2_init
    else:
        R_norm2 = 0.0
        for j in range(n_features):
            for k in range(n_classes):
                R_norm2 += (w[k, j] - w_init[k, j]) * (AtR_init[k, j] + XtA[k, j])
        # It can only be negative because of rounding errors.
        R_norm2 = fmax(R_norm2_init - R_norm2, 0)

    # XtA = (X.T @ LD_R).T - beta * w
    # XtA -= beta * w
    _axpy(n_classes * n_features, -beta, &w[0, 0], 1, &XtA[0, 0], 1)

    if alpha == 0:
        # ||A'R - beta * w||_F^2
        dual_norm_XtA = _dot(n_classes * n_features, &XtA[0, 0], 1, &XtA[0, 0], 1)
        if beta == 0:
            # This is OLS, no dual gap available. Resort to first order condition
            #     X'R = 0
            #     gap = ||X'R||_2^2
            # Compare with stopping criterion of LSQR.
            gap = dual_norm_XtA
            return gap, dual_norm_XtA
        # This is Ridge regression, we use formulation B for the dual gap.
        # With y = R + X w, gap = primal - dual simplifies to a single square:
        #     gap = ||X'R - beta * w||_2^2 / (2 * beta)
        primal = 0.5 * (R_norm2 + beta * w_l2_norm2)
        gap = dual_norm_XtA / (2 * beta)
        if gap_smaller_eps and abs(gap) <= 2 * eps * primal:
            gap = 0.0
        return gap, dual_norm_XtA

    dual_norm_XtA = abs_max(n_classes * n_features, &XtA[0, 0])

    # w_l1_norm = np.sum(np.abs(w))
    w_l1_norm = _asum(n_classes * n_features, &w[0, 0], 1)

    # w_XtA = w @ XtA
    w_XtA = _dot(n_classes * n_features, &w[0, 0], 1, &XtA[0, 0], 1)

    gap = dual_gap_formulation_A(
        alpha=alpha,
        beta=beta,
        w_l1_norm=w_l1_norm,
        w_l2_norm2=w_l2_norm2,
        R_norm2=R_norm2,
        w_XtA=w_XtA,
        dual_norm_XtA=dual_norm_XtA,
        gap_smaller_eps=gap_smaller_eps,
    )
    return gap, dual_norm_XtA


cdef inline void update_LD_R(
    unsigned int k,
    unsigned int j,
    const floating w_kj,
    const floating[::1, :] X,
    bint X_is_sparse,
    floating[::1] X_data,
    int32_t[::1] X_indices,
    int32_t[::1] X_indptr,
    const floating[::1, :] sw_proba,
    const floating[::1, :] proba,
    floating[::1, :] LD_R,
    floating[::1] x_k,
) noexcept nogil:
    """Update LD_R by LDL[:, k] * X[:, j] * w_kj for class k and feature j.

    Note:
        - LDL = diag(proba) - proba proba', the last term being the outer product.
        - LD_R = L sqrt(D) R
        - We multiply by sample weights because we want the full hessian,
          sw_proba = sample_weight * proba.
        - The intercepts are kept fixed, i.e. LD_R does not include the change of the
          optimal intercepts. This is done by update_intercepts.
    """
    cdef unsigned int n_samples = LD_R.shape[0]
    cdef unsigned int n_classes = LD_R.shape[1]
    cdef int32_t i, l, i_ind
    cdef int32_t startptr
    cdef int32_t endptr

    if X_is_sparse:
        startptr = X_indptr[j]
        endptr = X_indptr[j + 1]

    # L sqrt(D) R += w * LDL[:, k] * X[:, j]
    # numpy:
    #   x_k[:] = w_kj * X[:, j] * sw_proba[:, k]
    #   LD_R[:, k] += x_k
    #   LD_R -= proba * x_k[:, None]
    if not X_is_sparse:
        for i in range(n_samples):
            x_k[i] = w_kj * X[i, j] * sw_proba[i, k]
            LD_R[i, k] += (1 - proba[i, k]) * x_k[i]
    else:
        memset(&x_k[0], 0, n_samples * sizeof(floating))
        for i_ind in range(startptr, endptr):
            i = X_indices[i_ind]
            x_k[i] = X_data[i_ind] * w_kj * sw_proba[i, k]
            LD_R[i, k] += (1 - proba[i, k]) * x_k[i]

    for l in range(n_classes):
        if l != k:
            for i in range(n_samples):
                LD_R[i, l] -= proba[i, l] * x_k[i]


cdef void update_intercepts(
    const floating[::1, :] sw_proba,
    const floating[::1, :] proba,
    const floating[::1, :] H00_pinv,
    const floating[::1] ones,
    floating[::1, :] LD_R,
    floating[::1] W0,
    floating[::1] d_w0,  # temporary memory buffer of shape (n_classes)
    floating[::1] sum_LD_R,  # temporary memory buffer of shape (n_classes - 1)
    floating[::1] x_k,  # temporary memory buffer of shape (n_samples)
) noexcept nogil:
    """Set all intercepts to their optimum for given coefficients.

    As sum(LD_R, axis=0) is the negative gradient of the intercepts, this is

        d_w0 = H00^(-1) sum(LD_R, axis=0)
        W0 += d_w0
        LD_R -= LDL d_w0 = sw_proba * (d_w0 - proba @ d_w0)

    Afterwards, sum(LD_R, axis=0) = 0.
    """
    cdef unsigned int n_samples = LD_R.shape[0]
    cdef unsigned int n_classes = LD_R.shape[1]
    cdef unsigned int i, k

    # H00 excludes the last class, i.e. the intercept of the last class is kept fixed.
    for k in range(n_classes - 1):
        sum_LD_R[k] = _dot(n_samples, &ones[0], 1, &LD_R[0, k], 1)
    d_w0[n_classes - 1] = 0
    _gemv(
        ColMajor, NoTrans, n_classes - 1, n_classes - 1, 1.0, &H00_pinv[0, 0],
        n_classes - 1, &sum_LD_R[0], 1, 0.0, &d_w0[0], 1,
    )
    # x_k = proba @ d_w0
    _gemv(
        ColMajor, NoTrans, n_samples, n_classes - 1, 1.0, &proba[0, 0], n_samples,
        &d_w0[0], 1, 0.0, &x_k[0], 1,
    )
    for k in range(n_classes):
        W0[k] += d_w0[k]
        for i in range(n_samples):
            LD_R[i, k] -= sw_proba[i, k] * (d_w0[k] - x_k[i])


def enet_coordinate_descent_multinomial(
    floating[::1, :] W,
    floating alpha,
    floating beta,
    X,
    sample_weight,
    raw_prediction,
    grad_pointwise,
    proba,
    bint fit_intercept,
    unsigned int max_iter,
    floating tol,
    bint do_screening=True,
    bint early_stopping=True,
    int verbose=False,
):
    """Cython coordinate descent algorithm for Elastic-Net multinomial regression.

    This function is used as inner solver in class NewtonCDSolver.
    The basic algorithm is the same as function enet_coordinate_descent.
    We minimize the primal

        P(w) = 1/2 ||y - X w||_2^2 + alpha ||w||_1 + beta/2 ||w||_2^2

    But we replace the variables y and X such that P(w) corresponds to the 2nd order
    approximation of the multinomial loss

        1/2 w' H w + (G' - coef' H) w + alpha ||w||_1 + beta/2 ||w||_2^2

    - w = W.ravel(order="F"), coefficients to optimize for
    - coef = current coefficients (equal to W at function entry)
    - G = gradient = X.T @ (proba - Y)  with Y_k = (y==k)
    - H = X' * (diag(p) - pp') * X, the full multinomial hessian
      (* is kind of a Kronecker multiplication)

    We use the analytical LDL decomposition (in classes) of h = diag(p) - pp' = L D L'
    of Tanabe & Sagae (1992) for each of the n_samples rows of h to replace

        X -> A = sqrt(D) L' * X
        y -> b = (L sqrt(D))^-1 (LDL' * X coef - g)
               = A coef - (L sqrt(D))^-1 g

    The LDL decomposition is done for all n_samples, therefore has same shape as
    h.shape = (n_samples, n_classes, n_classes). Up to a constant, this gives

        P(w) = 1/2 ||b - A w||_2^2 + alpha ||w||_1 + beta/2 ||w||_2^2

    As the matrix A has n_samples * n_features * n_classes * n_classes entries, we
    avoid to explicitly build it.

    Note:
        - H = A'A
        - A'b = (coef' H - G') w

    Intercepts
    ----------
    If intercepts w0 of shape (n_classes,) are included, we have

        P(w) = 1/2 ||b - A w - A0 w0||_2^2 + alpha ||w||_1 + beta/2 ||w||_2^2

    with A0 = sqrt(D) L' 1 and 1 = 1_{n_samples, n_classes} for the n_classes intercept
    columns.

    Minimizing for w0 gives

        w0 = (A0' A0)^(-1) (A0' b - A0' A w)

        P(w) = 1/2 ||(I - A0 (A0' A0)^(-1) A0') (b - A w)||_2^2 + ...
             = 1/2 ||(b - A0 H00^(-1) q0) - (A - A0 H00^(-1) H0) w||_2^2 + ...

    We therefore replace

        A -> A - A0 H00^(-1) H0 = sqrt(D) L' (X - 1 H00^(-1) H0)

        b -> b - A0 H00^(-1) q0 = sqrt(D) L' (X - 1 H00^(-1) H0) coef
                                - (L sqrt(D))^-1 (I - LDL' 1 H00^(-1) 1') g

    Note:
        - A0 = sqrt(D) L' 1_{n_samples, n_classes}
        - H00 = A0' A0, i.e. the part of the hessian for the intercept alone
        - H0 = A0' A, i.e. the part of the hessian mixing intercepts with the features:
          H[-n_classes, :-n_classes]
        - q0 = A0' b = 1' (LDL' X coef - g)
        - coef is the current coefficient (of the last Newton iteration) and includes
          the intercept; X coef = raw_prediction = X @ coef[:, :-1].T + coef[:, -1]

    Tracking the Residual
    ---------------------
    Usually, CD tracks the residual R = y - X w -> b - Aw. In the multinomial case, it
    is advantageous to track the rotated residual instead:

        LD_R = L sqrt(D) R

    This makes the coordinate update simple and fast involving just

        X[:, j] @ LD_R[:, k]

    The update of the rotated residual involves basically multiplying by the full
    LDL = diag(p) - pp', i.e.

        L sqrt(D) R -= (w_new_kj - w_old_kj) * LDL[:, k] * X[:, j]

    where LDL[:, k] is the k-th column of the LDL matrix, i.e. LDL[:, k] has shape
    (n_sampels, n_classes).

    The dual gap needs ||R||_2^2. Recovering R from LD_R means dividing by sqrt(D),
    which is ill-conditioned for probabilities close to 0. Therefore, ||R||_2^2 is
    computed without R, see gap_enet_multinomial.

    Intercepts in the Coordinate Updates
    ------------------------------------
    Exact intercepts (not used here):
    Keeping all intercepts at their optimum w0 = H00^(-1) (q0 - H0 w) after each
    coordinate update means to replace X[:, j] for class k by the centered version

        X[:, j] e_k' - 1 c_kj'    with c_kj = (H00^(-1) H0)[:, kj]

    where e_k is the k-th unit vector. The second term is the effect of the change of
    the intercepts. This would require H0 and H00^(-1) H0, i.e. 2 arrays of size
    n_classes^2 * n_features.

    Class-wise exact intercepts (used here):
    While updating the coefficients of class k, we only keep the k-th intercept at its
    optimum. With h_kk = sample_weight * p_k * (1 - p_k), this amounts to centering

        X[:, j] -> X[:, j] - X[:, j] @ h_kk / sum(h_kk)

    and only requires Xh[k, j] = X[:, j] @ h_kk. As for exact intercepts, the updates of
    the coefficients do not depend on the mean of the features. This uses only the
    diagonal of H00, but each coordinate update is still the exact minimum over the pair
    (w_kj, w0_k).

    We define d_w0_k as the change of the k-th intercept since the start (old) of the
    loop over features for class k

        d_w0_k = w0_new_k - w0_old_k
               = (sum(LD_R_old[:, k]) - sum_j (w_new_kj - w_old_kj) * Xh[k, j])
                 / sum(h_kk)

    i.e. it starts with sum(LD_R[:, k]) / sum(h_kk) and each coordinate update gives

        d_w0_k -= (w_new_kj - w_old_kj) * Xh[k, j] / sum(h_kk)

    We only apply d_w0_k to LD_R after the loop over features. Until then, the
    coordinate updates need to subtract the missing term

        X[:, j] @ h_kk * d_w0_k = Xh[k, j] * d_w0_k

    The dual gap requires all intercepts to be at their joint optimum, see
    update_intercepts.

    Gap safe screening needs the norms of the columns of the centered A. Centering by
    only the k-th intercept gives upper bounds of them, which is safe.

    Parameters
    ----------
    W : ndarray of shape (n_classes, n_features + fit_intercept)
        Initial coefficients.
    alpha : float
        L1 penalty strength.
    beta : float
        L2 penalty strength.
    X : ndarray or sparse array
    sample_weight : ndarray or None
    raw_prediction : ndarray of shape (n_samples, n_classes)
        Without intercept: `raw_prediction = X @ W.T`
        With intercept: `raw_prediction = X @ W[:, :-1].T + W[:, -1]`
    grad_pointwise : ndarray of shape (n_samples, n_classes)
    proba : ndarray of shape (n_samples, n_classes)
        Predicted probabilities with current `raw_prediction`.
    fit_intercept : bint (bool)
        Whether to calculate with or without intercept terms.
    max_iter : unsigned int
        The maximum number of outer iterations (full cycles over features and classes).
    tol : float
        The tolerance for the stopping criterion.
    do_screening : bint (bool)
        Whether to you gap safe screening rules.
    early_stopping : bint (bool)
        Whether early stopping before the main loop is allowed. Setting it to False
        guarantees at least one single update loop over the coefficients.
    verbose : int
        Value of 0 prints additional information. All other value do not print.

    Returns
    -------
    W : ndarray of shape (n_classes, n_features + fit_intercept)
        ElasticNet coefficients.
    gap : float
        Achieved dual gap.
    tol : float
        Equals input `tol` times `np.dot(b, b)`. The tolerance used for the dual gap.
    n_iter : int
        Number of coordinate descent iterations.
    """
    dtype = X.dtype

    # get the data information into easy vars
    cdef unsigned int n_samples = X.shape[0]
    cdef unsigned int n_features = X.shape[1]
    cdef unsigned int n_classes = W.shape[0]
    cdef bint X_is_sparse = sparse.issparse(X)

    if sample_weight is None:
        sw_sum = n_samples
        sw = np.full(fill_value=1 / sw_sum, shape=n_samples, dtype=dtype)
    else:
        sw_sum = np.sum(sample_weight)
        sw = sample_weight / sw_sum
    sqrt_sw = np.sqrt(sw)
    # Samples with zero weight don't contribute: their rows of A, b and R are zero.
    inv_sqrt_sw = np.zeros_like(sqrt_sw)
    np.divide(1, sqrt_sw, out=inv_sqrt_sw, where=sqrt_sw > 0)
    norm2_cols_X = np.empty((n_classes, n_features), dtype=dtype, order="C")
    # Note: Full hessian H of LinearModelLoss.gradient_hessian(coef=W, X=X, y=y)
    # divides by sw_sum. So each LDL.XXX_matmul computation must be multiplied by
    # sqrt(samples_weight / sw_sum) = sqrt_sw, i.e. as if sqrt(D) would have
    # been multiplied by sqrt_sw.
    LDL = Multinomial_LDL_Decomposition(proba=proba)
    XtA = np.zeros((n_classes, n_features), dtype=dtype, order="F")  # TODO: best order?
    R = np.empty((n_samples, n_classes), dtype=dtype, order="F")
    LD_R = np.empty_like(R, order="F")  # memory buffer for LDL.L_sqrt_D_matmul(R)
    sw_proba = sw[:, None] * proba  # precompute this one
    # memory buffers for temporaries
    x_k = np.empty(n_samples, dtype=dtype)
    xx = np.empty((n_samples, n_classes), dtype=dtype, order="F")
    t_k = np.empty(n_samples, dtype=dtype)

    cdef floating d_j
    cdef floating Xj_theta
    cdef floating tmp
    cdef floating w_kj
    cdef floating d_w0_k
    cdef floating d_w_max
    cdef floating w_max
    cdef floating d_w_j
    cdef floating gap = tol + 1.0
    cdef floating d_w_tol = tol
    cdef bint may_stop
    cdef floating dual_norm_XtA
    cdef floating radius
    cdef floating y_norm2
    cdef floating R_norm2_init
    cdef uint32_t[::1] n_active = np.full(shape=n_classes, fill_value=n_features, dtype=np.uint32)
    cdef uint32_t[:, ::1] active_set
    # TODO: use binset instead of array of bools
    cdef uint8_t[:, ::1] excluded_set
    cdef unsigned int i, j, k, l
    cdef int32_t endptr, startptr, i_ind  # indexing sparse X
    cdef unsigned int n_iter = 0
    cdef bint at_least_one_feature_updated

    if alpha <= 0:
        do_screening = False

    if do_screening:
        # active_set maps [k, :n_active[k]] -> j
        active_set = np.empty((n_classes, n_features), dtype=np.uint32)
        excluded_set = np.empty((n_classes, n_features), dtype=np.uint8)

    W_original = np.asarray(W)
    W_coef = W_original
    # Diagonal (in classes) of the pointwise hessian h_kk = sw * p_k * (1 - p_k)
    np.subtract(1, proba, out=xx)
    xx *= sw_proba
    if fit_intercept:
        # See LinearModelLoss.gradient_hessian and NewtonCDGramSolver.inner_solve.
        # We set the intercept of the last class to zero, loops and shapes often
        # have n_classes - 1 instead of n_classes. The missing entries are all zeros,
        # but we often do not add those zeros explicitly.
        W0 = W_original[:, -1]  # intercepts, shape (n_classes,)
        # Shift all intercepts instead of only setting W0[-1] = 0, because this does not
        # change the probabilities. W0[-1] != 0 can happen for warm starts.
        W0 -= W0[n_classes - 1]
        # W_coef = coefficients (w/o intercepts), shape (n_classes, n_features)
        W_coef = W_original[:, :-1]
        # H00 = H[-n_classes:-1, -n_classes:-1] = Hessian part of intercepts
        H00 = -(proba[:, :-1].T @ sw_proba[:, :-1])
        H00_diag = xx.sum(axis=0)
        np.fill_diagonal(H00, H00_diag[:n_classes - 1])
        H00_pinv = np.asfortranarray(np.linalg.pinv(H00, hermitian=True))

        # Start with all intercepts at their optimum. For b, R and LD_R, this amounts to
        # modifying raw_prediction and grad_pointwise.
        # Center raw_prediction, raw = X coef: raw -= 1 H00^(-1) t with t = 1' LDL raw,
        # where 1' sums over samples and 1 broadcasts to all samples.
        raw_prediction = np.subtract(raw_prediction, W0, order="F")  # creates a copy
        t = (proba * raw_prediction).sum(axis=1)
        t = (sw_proba * (raw_prediction - t[:, None])).sum(axis=0)
        raw_prediction[:, :-1] -= H00_pinv @ t[:n_classes - 1]
        # Center grad_pointwise: g -= LDL' 1 H00^(-1) 1' g
        t = np.zeros(n_classes, dtype=dtype)
        t[:n_classes - 1] = H00_pinv @ grad_pointwise[:, :-1].sum(axis=0)
        grad_pointwise -= sw_proba * (t - (proba @ t)[:, None])
        W0 -= t
    else:
        # Avoid to modify the original raw_prediction inplace in LDL.sqrt_D_Lt_matmul.
        raw_prediction = raw_prediction.copy(order="F")

    # A w = sqrt(D) L' X w = sqrt(D) L' raw = sqrt_D_Lt_raw
    sqrt_D_Lt_raw = LDL.sqrt_D_Lt_matmul(raw_prediction) * sqrt_sw[:, None]

    # residual R = b - A w = -(L sqrt(D))^-1 g
    # R[:, :] = LDL.inverse_L_sqrt_D_matmul(-grad_pointwise / sqrt_sw[:, None])
    np.multiply(-grad_pointwise, inv_sqrt_sw[:, None], out=R)
    LDL.inverse_L_sqrt_D_matmul(R)

    # b = A w - (L sqrt(D))^-1 g
    b = sqrt_D_Lt_raw + R  # shape (n_samples, n_classes)

    y_norm2 = np.linalg.norm(b, ord="fro") ** 2
    tol = tol * y_norm2
    # Quantities at the start, needed to compute ||R||_2^2 for the dual gap.
    R_norm2_init = np.linalg.norm(R, ord="fro") ** 2
    W_init = W_coef.copy(order="F")
    AtR_init = np.empty_like(XtA, order="F")

    # Rotated residual: L sqrt(D) R sqrt(sw)
    # LD_R[:, :] = LDL.L_sqrt_D_matmul(R * sqrt_sw[:, None])
    np.multiply(R, sqrt_sw[:, None], out=LD_R)
    LDL.L_sqrt_D_matmul(LD_R)
    # IMPORTANT NOTE: With fit_intercept=True, np.sum(LD_R, axis=0) == 0.

    # Convention: memoryviews have a trailing underscore.
    cdef floating[::1, :] W_ = W_coef
    cdef const floating[::1, :] X_
    cdef floating[::1] X_data
    cdef int32_t[::1] X_indices
    cdef int32_t[::1] X_indptr
    cdef floating[::1, :] W_init_ = W_init
    cdef floating[::1, :] AtR_init_ = AtR_init
    cdef floating[:, ::1] norm2_cols_X_ = norm2_cols_X
    cdef floating[::1, :] LD_R_ = LD_R
    cdef floating[::1, :] proba_ = proba
    cdef floating[::1, :] XtA_ = XtA
    cdef floating[::1, :] sw_proba_ = sw_proba
    cdef floating[::1] t_k_ = t_k
    cdef floating[::1] x_k_ = x_k
    cdef floating[::1, :] xx_ = xx
    # Only used if fit_intercept:
    cdef floating[::1] W0_
    cdef floating[::1, :] H00_pinv_
    cdef floating[:, ::1] Xh_  # Xh[k, j] = X[:, j] @ h_kk
    cdef floating[::1] H00_diag_inv_
    cdef floating[::1] ones_
    cdef floating[::1] d_w0_
    cdef floating[::1] sum_LD_R_

    if X_is_sparse:
        if not (
            X.data.flags.c_contiguous
            and X.indices.flags.c_contiguous
            and X.indptr.flags.c_contiguous
        ):
            raise ValueError("Sparse X must have contiguous underlying arrays.")
        X_data = X.data
        X_indices = X.indices
        X_indptr = X.indptr
    else:
        X_ = X

    # Check convergence before entering the main loop.
    gap, dual_norm_XtA = gap_enet_multinomial(
        w=W_,
        alpha=alpha,
        beta=beta,
        X=X_,
        X_is_sparse=X_is_sparse,
        X_data=X_data,
        X_indices=X_indices,
        X_indptr=X_indptr,
        LD_R=LD_R_,
        XtA=XtA_,
        w_init=W_init_,
        AtR_init=AtR_init_,
        R_norm2_init=R_norm2_init,
        is_init=True,
        gap_smaller_eps=False,
    )
    if early_stopping and gap <= tol:
        if verbose:
            print(
                f"  inner coordinate descent solver stops early with gap={float(gap)}"
                f"  <= tol={float(tol)}"
            )
        return W_original, gap, tol, 0

    # Compute squared norms of the columns of X.
    # Same as norm2_cols_X = np.square(X).sum(axis=0)
    # norm2_cols_X = np.einsum(
    #     "ij,ij->j", X, X, dtype=dtype, order="C"
    # )
    # X -> sqrt(D) L' X = A
    # sum_{i} X_{ij} X_{ij} -> sum_i X_{ij} diag(LDL)_i X_{ij}
    # These are just the diagonal elements of the full hessian H.
    # for k in range(n_classes):
    #     h = proba[:, k] * (1 - proba[:, k]) * sw
    #     norm2_cols_X[k, :] = np.einsum("ij, i, ij -> j", X, h, X)
    #     = np.einsum("ij, i, ij -> j", X, xx[:, k], X)
    if not X_is_sparse:
        np.einsum("ij, ik, ij -> kj", X, xx, X, order="C", out=norm2_cols_X)
    else:
        memset(&norm2_cols_X_[0, 0], 0, n_classes * n_features * sizeof(floating))
        for j in range(n_features):
            startptr = X_indptr[j]
            endptr = X_indptr[j + 1]
            for i_ind in range(startptr, endptr):
                i = X_indices[i_ind]
                tmp = X_data[i_ind] ** 2
                for k in range(n_classes):
                    norm2_cols_X_[k, j] += tmp * xx_[i, k]
    if fit_intercept:
        # See "Intercepts in the Coordinate Updates" in the docstring.
        Xh = np.ascontiguousarray((X.T @ xx).T)
        # Similar to pinv, use 0 as inverse for classes with negligible probability.
        H00_diag_inv = np.zeros_like(H00_diag)
        cutoff = n_classes * np.finfo(dtype).eps * H00_diag.max()
        np.divide(1, H00_diag, out=H00_diag_inv, where=H00_diag > cutoff)
        norm2_cols_X -= Xh**2 * H00_diag_inv[:, None]
        # Guarantee norm2_cols_X >= 0:
        norm2_cols_X[norm2_cols_X < 0] = 0
        # See the comment in R_and_X_colnorm2_sparse: with intercepts, the norm of a
        # constant column is only made of rounding errors.
        if X_is_sparse:
            for j in range(n_features):
                if is_constant_sparse_column(
                    X_data, X_indptr[j], X_indptr[j + 1], n_samples
                ):
                    norm2_cols_X[:, j] = 0
        else:
            # Column by column, to avoid a temporary of the shape of X.
            norm2_cols_X[
                :, [np.all(X[:, j] == X[0, j]) for j in range(n_features)]
            ] = 0
        W0_ = W0
        H00_pinv_ = H00_pinv
        Xh_ = Xh
        H00_diag_inv_ = H00_diag_inv
        # To sum columns with BLAS: sum(x) = ones @ x
        ones_ = np.ones(n_samples, dtype=dtype)
        d_w0_ = np.empty(n_classes, dtype=dtype)
        sum_LD_R_ = np.empty(n_classes - 1, dtype=dtype)

    if alpha > 0 or beta > 0:
        # A feature with zero norm is never updated and its penalized coefficient is
        # zero at the optimum. A non-zero value is possible for warm starts: Remove its
        # contribution from LD_R. For a constant X[:, j], the intercepts take it over
        # at their next update.
        for k in range(n_classes):
            for j in range(n_features):
                if norm2_cols_X_[k, j] == 0 and W_[k, j] != 0:
                    update_LD_R(
                        k=k, j=j, w_kj=W_[k, j], X=X_,
                        X_is_sparse=X_is_sparse, X_data=X_data,
                        X_indices=X_indices, X_indptr=X_indptr,
                        sw_proba=sw_proba_,
                        proba=proba_, LD_R=LD_R_, x_k=x_k_,
                    )
                    W_[k, j] = 0

    # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
    if do_screening:
        radius = gap_safe_radius(gap, alpha, y_norm2)
        for k in range(n_classes):
            n_active[k] = 0
            for j in range(n_features):
                if norm2_cols_X_[k, j] == 0:
                    excluded_set[k, j] = 1
                    continue
                Xj_theta = XtA_[k, j] / fmax(alpha, dual_norm_XtA)  # X[:,j] @ dual_theta
                d_j = (1 - fabs(Xj_theta)) / sqrt(norm2_cols_X_[k, j] + beta)
                if d_j <= radius:
                    # include feature j of class k
                    active_set[k, n_active[k]] = j
                    excluded_set[k, j] = 0
                    n_active[k] += 1
                else:
                    if W_[k, j] != 0:
                        # R += w[j] * X[:,j] -> w[k, j] A[:, kj]
                        # LD_R += w[k, j] * LDL[:, k] * X[:, j]
                        update_LD_R(
                            k=k, j=j, w_kj=W_[k, j], X=X_,
                            X_is_sparse=X_is_sparse, X_data=X_data,
                            X_indices=X_indices, X_indptr=X_indptr,
                            sw_proba=sw_proba_,
                            proba=proba_, LD_R=LD_R_, x_k=x_k_,
                        )
                        W_[k, j] = 0
                    excluded_set[k, j] = 1
        if np.sum(n_active) == 0:
            # We want to guarantee at least one CD step.
            # n_active[:] = n_features
            # active_set[:, :] = np.arange(n_features, dtype=np.uint32)[None, :]
            # excluded_set[:, :] = 0
            for k in range(n_classes):
                n_active[k] = n_features
                for j in range(n_features):
                    active_set[k, j] = j
                    excluded_set[k, j] = 0

    with nogil:
        for n_iter in range(max_iter):
            w_max = 0.0
            d_w_max = 0.0
            for k in range(n_classes):  # Loop over classes
                at_least_one_feature_updated = False
                if fit_intercept:
                    # Step of the k-th intercept to its optimum, applied to LD_R later.
                    d_w0_k = (
                        _dot(n_samples, &ones_[0], 1, &LD_R_[0, k], 1)
                        * H00_diag_inv_[k]
                    )
                # t_k[:] = 0
                memset(&t_k_[0], 0, n_samples * sizeof(floating))

                for j in range(n_active[k]):  # Loop over coordinates
                    if do_screening:
                        j = active_set[k, j]

                    if norm2_cols_X_[k, j] == 0.0:
                        continue
                    w_kj = W_[k, j]  # Store previous value

                    if X_is_sparse:
                        startptr = X_indptr[j]
                        endptr = X_indptr[j + 1]

                    # tmp = X[:,j].T @ (R + w_j * X[:,j])
                    #    -> A[:,jk].T @ (R + w_kj * A[:,kj])
                    # With precomputed LD_R: A'R = X' L sqrt(D) R
                    # tmp = X[:, j] @ LD_R[:, k] + w_kj * norm2_cols_X[k, j]
                    if not X_is_sparse:
                        tmp = _dot(n_samples, &X_[0, j], 1, &LD_R_[0, k], 1)
                    else:
                        tmp = 0.0
                        for i_ind in range(startptr, endptr):
                            i = X_indices[i_ind]
                            tmp += LD_R_[i, k] * X_data[i_ind]
                    tmp += w_kj * norm2_cols_X_[k, j]
                    if fit_intercept:
                        # Account for the postponed update of LD_R[:, k] by d_w0_k.
                        tmp -= d_w0_k * Xh_[k, j]

                    W_[k, j] = (
                        fsign(tmp) * fmax(fabs(tmp) - alpha, 0)
                        / (norm2_cols_X_[k, j] + beta)
                    )

                    if W_[k, j] != w_kj:
                        at_least_one_feature_updated = True
                        # Update residual
                        # R -= (w[j] - w_j) * X[:,j] -> (w[kj] - w_kj) * A[:,kj]
                        # We could call update_LD_R, but we use the fact that we can
                        # postpone certain operations to gain some performance:
                        # We only update LD_R[:, k] which is needed for the next
                        # coordinate iteration j, but we postpone LD_R[:, l] with l != k
                        # to after the end of the j-loop (features), at the end of the
                        # k-loop (classes). This is one main reason for the loop order.
                        # Update rotated residual LD_R instead of R
                        # L sqrt(D) R -= (w[kj] - w_kj) * LDL[:, k] * X[:, j]
                        # numpy:
                        #   x_k[:] = (w_kj - W[k, j]) * X[:, j] * sw_proba[:, k]
                        #   LD_R[:, k] += (1 - proba[:, k]) * x_k  # diagonal LDL
                        #   for l in range(n_classes):
                        #       if l != k:
                        #           LD_R[:, l] -= proba[:, l] * x_k
                        # numpy faster version:
                        #   LD_R[:, k] += x_k
                        #   LD_R -= proba * x_k[:, None]
                        if not X_is_sparse:
                            for i in range(n_samples):
                                tmp = (w_kj - W_[k, j]) * X_[i, j] * sw_proba_[i, k]
                                t_k_[i] += tmp  # accumulation for postponed update
                                LD_R_[i, k] += (1 - proba_[i, k]) * tmp
                        else:
                            for i_ind in range(startptr, endptr):
                                i = X_indices[i_ind]
                                tmp = (w_kj - W_[k, j]) * X_data[i_ind] * sw_proba_[i, k]
                                t_k_[i] += tmp
                                LD_R_[i, k] += (1 - proba_[i, k]) * tmp
                        # Postpone updates of LD_R for classes != k,
                        # given x_k as in numpy code above (we instead used tmp).
                        # for l in range(n_classes):
                        #     if l != k:
                        #         for i in range(n_samples):
                        #             LD_R_[i, l] -= proba_[i, l] * x_k_[i]
                        if fit_intercept:
                            d_w0_k += (w_kj - W_[k, j]) * Xh_[k, j] * H00_diag_inv_[k]

                    # update the maximum absolute coefficient update
                    d_w_j = fabs(W_[k, j] - w_kj)
                    d_w_max = fmax(d_w_max, d_w_j)
                    w_max = fmax(w_max, fabs(W_[k, j]))

                # Postponed updates of LD_R for classes != k .
                # Note: The k-th intercept can change even if no coefficient does.
                # Skipping it could stall the solver away from the optimum.
                if at_least_one_feature_updated or (fit_intercept and d_w0_k != 0):
                    # We accumulated t_k_ = (X @ (w_k - W[k, :])) * sw_proba[:, k]
                    if fit_intercept:
                        # LD_R -= LDL[:, k] * d_w0_k, for classes != k via t_k_
                        W0_[k] += d_w0_k
                        for i in range(n_samples):
                            tmp = d_w0_k * sw_proba_[i, k]
                            t_k_[i] -= tmp
                            LD_R_[i, k] -= (1 - proba_[i, k]) * tmp
                    for l in range(n_classes):
                        if l == k:
                            continue
                        for i in range(n_samples):
                            LD_R_[i, l] -= proba_[i, l] * t_k_[i]

                # time_r += time(NULL) - tic

            may_stop = (
                w_max == 0.0
                or d_w_max / w_max <= d_w_tol
                or n_iter == max_iter - 1
            )
            if may_stop or (
                do_screening and n_iter % GAP_CHECK_FREQ == GAP_CHECK_FREQ - 1
            ):
                # If may_stop, the biggest coordinate update of this iteration was
                # smaller than the tolerance: check the duality gap as ultimate
                # stopping criterion.
                # Otherwise, this is a periodic computation of the duality gap that
                # only serves the screening further below.
                if fit_intercept:
                    # The dual gap requires all intercepts at their joint optimum.
                    update_intercepts(
                        sw_proba=sw_proba_, proba=proba_, H00_pinv=H00_pinv_,
                        ones=ones_, LD_R=LD_R_, W0=W0_, d_w0=d_w0_,
                        sum_LD_R=sum_LD_R_, x_k=x_k_,
                    )
                gap, dual_norm_XtA = gap_enet_multinomial(
                    w=W_,
                    alpha=alpha,
                    beta=beta,
                    X=X_,
                    X_is_sparse=X_is_sparse,
                    X_data=X_data,
                    X_indices=X_indices,
                    X_indptr=X_indptr,
                    LD_R=LD_R_,
                    XtA=XtA_,
                    w_init=W_init_,
                    AtR_init=AtR_init_,
                    R_norm2_init=R_norm2_init,
                    is_init=False,
                    gap_smaller_eps=True,
                )
                if verbose and may_stop:
                    with gil:
                        print(
                            f"  inner coordinate descent solver at iter {n_iter} "
                            f"checks for gap={float(gap)} <= tol={float(tol)} ? {gap <= tol}"
                        )
                if may_stop and gap <= tol:
                    # return if we reached desired tolerance
                    break

                # Gap Safe Screening Rules, see https://arxiv.org/abs/1802.07481, Eq. 11
                if do_screening:
                    radius = gap_safe_radius(gap, alpha, y_norm2)
                    for k in range(n_classes):
                        n_active[k] = 0
                        for j in range(n_features):
                            if excluded_set[k, j]:
                                continue
                            Xj_theta = XtA_[k, j] / fmax(alpha, dual_norm_XtA)  # X[:,j] @ dual_theta
                            d_j = (1 - fabs(Xj_theta)) / sqrt(norm2_cols_X_[k, j] + beta)
                            if d_j <= radius:
                                # include feature j of class k
                                active_set[k, n_active[k]] = j
                                excluded_set[k, j] = 0
                                n_active[k] += 1
                            else:
                                if W_[k, j] != 0:
                                    # R += w[j] * X[:,j] -> w[k, j] A[:, kj]
                                    # LD_R += w[k, j] * LDL[:, k] * X[:, j]
                                    update_LD_R(
                                        k=k, j=j, w_kj=W_[k, j], X=X_,
                                        X_is_sparse=X_is_sparse, X_data=X_data,
                                        X_indices=X_indices, X_indptr=X_indptr,
                                        sw_proba=sw_proba_,
                                        proba=proba_, LD_R=LD_R_, x_k=x_k_,
                                    )
                                W_[k, j] = 0
                                excluded_set[k, j] = 1

        else:
            # for/else, runs if for doesn't end with a `break`
            if fit_intercept:
                # The last screening might have changed coefficients.
                update_intercepts(
                    sw_proba=sw_proba_, proba=proba_, H00_pinv=H00_pinv_,
                    ones=ones_, LD_R=LD_R_, W0=W0_, d_w0=d_w0_,
                    sum_LD_R=sum_LD_R_, x_k=x_k_,
                )
            with gil:
                message = (
                    message_conv +
                    f" Duality gap: {gap:.6e}, tolerance: {tol:.3e}"
                )
                if alpha < np.finfo(np.float64).eps:
                    message += "\n" + message_ridge
                warnings.warn(message, ConvergenceWarning)

    if fit_intercept:
        # Set the intercept of the last class to zero, see above.
        W0 -= W0[n_classes - 1]

    return W_original, gap, tol, n_iter + 1
