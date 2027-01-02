# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

"""
Design matrix for GLMs that is split column-wise into blocks with different structure.

This is similar in spirit to ``SplitMatrix`` and ``CategoricalMatrix`` of the package
``tabmat``. One-hot encoded categorical features are never materialized, they are
stored as integer codes (ordinal encoding).

The module has 4 layers:

- Kernels: Plain functions on arrays that do the numerical work. They are written
  with NumPy/SciPy, but all have the same kind of signature (arrays in, result
  written into the preallocated `out`) such that each one can be replaced by a Cython
  implementation without touching the other layers.
- Blocks: Data holders for columns of one kind, e.g. `_CategoricalBlock`. A new kind,
  e.g. a block of B-spline basis functions, is added by implementing the interface of
  `_Block` and, for speed, by registering kernels for the products with the other
  kinds of blocks in `_CROSS_SANDWICH`.
- `_DesignMatrix`: The design matrix `[block_1 | block_2 | ...]` as used by
  `LinearModelLoss`. It supports `X @ w` and `X.T @ v` for 1-dim and 2-dim arrays.
  The 2-dim case is needed for multiclass problems.
- `_CategoricalFeaturesMixin`: Mixin for estimators with the parameter
  `categorical_features`. It turns the input X into a `_DesignMatrix`.
"""

from itertools import pairwise

import narwhals.stable.v2 as nw
import numpy as np
from scipy import sparse

from sklearn._config import get_config
from sklearn.preprocessing import OrdinalEncoder
from sklearn.utils import _safe_indexing, check_array
from sklearn.utils._sparse import _align_api_if_sparse
from sklearn.utils.extmath import safe_sparse_dot
from sklearn.utils.validation import (
    _check_categorical_features,
    check_is_fitted,
    validate_data,
)

# Integer dtype of the codes of categorical features. It is the one that Cython
# kernels (and the Cython coordinate descent solvers) need.
# Note that the NumPy kernels would be a bit faster with np.intp because np.bincount
# and fancy indexing internally cast to it, but that doubles the memory of the codes.
CODE_DTYPE = np.int32


# Kernels
# -------
# All kernels have the same conventions:
# - The last argument is the preallocated array `out`. The result is written into it,
#   overwriting its content, and nothing is returned.
# - `<kind>_matmul` computes X @ w and `<kind>_rmatmul` computes X.T @ v, both for
#   1-dim and 2-dim arrays w and v. The 2-dim case is needed for multiclass problems.
#   A Cython implementation only needs the 2-dim case as 1-dim arrays can be passed
#   as `w[:, None]`.
# - `<kind>_sandwich` computes X.T @ diag(W) @ X and `<kind_a>_<kind_b>_sandwich`
#   computes X_a.T @ diag(W) @ X_b for 2 different kinds of blocks.
# - Categorical features are passed as
#     codes : F-contiguous ndarray of shape (n_samples, n_categorical_features) and
#         dtype CODE_DTYPE. A code is the level of a sample plus one, i.e. 1, ...,
#         n_levels[j]. A code of 0 means that the sample has no level, i.e. the whole
#         row of the one-hot encoded feature is zero.
#     offsets : ndarray of shape (n_categorical_features + 1,), dtype=np.intp
#         The one-hot encoded feature j occupies the columns
#         offsets[j]:offsets[j + 1], i.e. n_levels[j] = offsets[j + 1] - offsets[j].
#
# Note that some NumPy/SciPy implementations need temporary arrays that a Cython
# implementation would avoid.


def dense_matmul(X, w, out):
    """Compute X @ w for dense X."""
    np.matmul(X, w, out=out)


def dense_rmatmul(X, v, out):
    """Compute X.T @ v for dense X."""
    np.matmul(X.T, v, out=out)


def dense_sandwich(X, W, out):
    """Compute X.T @ diag(W) @ X for dense X."""
    # See sandwich_dot in _linear_loss.py for a discussion of this implementation.
    np.matmul(X.T, W[:, None] * X, out=out)


def sparse_matmul(X, w, out):
    """Compute X @ w for sparse X."""
    out[:] = X @ w


def sparse_rmatmul(X, v, out):
    """Compute X.T @ v for sparse X."""
    out[:] = X.T @ v


def sparse_sandwich(X, W, out):
    """Compute X.T @ diag(W) @ X for sparse X."""
    out[:] = safe_sparse_dot(X.T, _weighted_sparse(X, W), dense_output=True)


def categorical_matmul(codes, offsets, w, out):
    """Compute X @ w for one-hot encoded X.

    Parameters
    ----------
    codes, offsets : see the comment at the top of the kernels.

    w : ndarray of shape (n_columns,) or (n_columns, n_outputs)

    out : ndarray of shape (n_samples,) or (n_samples, n_outputs)
    """
    zeros = np.zeros((1, *w.shape[1:]), dtype=out.dtype)
    buffer = None
    for j in range(codes.shape[1]):
        # Code 0 (no level) picks the prepended zeros.
        w_j = np.concatenate((zeros, w[offsets[j] : offsets[j + 1]]))
        if w.ndim == 1:
            if j == 0:
                out[:] = w_j[codes[:, j]]
            else:
                out += w_j[codes[:, j]]
        else:
            # For 2-dim arrays, it is faster to take rows of a C-contiguous array
            # and to write them into an existing array.
            w_j = np.ascontiguousarray(w_j)
            if j == 0:
                np.take(w_j, codes[:, j], axis=0, out=out, mode="clip")
            else:
                if buffer is None:
                    buffer = np.empty(out.shape, dtype=out.dtype)
                np.take(w_j, codes[:, j], axis=0, out=buffer, mode="clip")
                out += buffer


def categorical_rmatmul(codes, offsets, v, out):
    """Compute X.T @ v for one-hot encoded X.

    Parameters
    ----------
    codes, offsets : see the comment at the top of the kernels.

    v : ndarray of shape (n_samples,) or (n_samples, n_outputs)

    out : ndarray of shape (n_columns,) or (n_columns, n_outputs)
    """
    # np.bincount is faster with contiguous weights and it needs np.intp.
    v = np.asfortranarray(v)
    for j in range(codes.shape[1]):
        sl = slice(offsets[j], offsets[j + 1])
        n_levels = offsets[j + 1] - offsets[j]
        codes_j = codes[:, j].astype(np.intp, copy=False)
        if v.ndim == 1:
            out[sl] = np.bincount(codes_j, weights=v, minlength=n_levels + 1)[1:]
        else:
            for k in range(v.shape[1]):
                out[sl, k] = np.bincount(
                    codes_j, weights=v[:, k], minlength=n_levels + 1
                )[1:]


def categorical_sandwich(codes, offsets, W, out):
    """Compute X.T @ diag(W) @ X for one-hot encoded X.

    The part of a feature with itself is diagonal, the part of two different
    features is their weighted contingency table.

    Parameters
    ----------
    codes, offsets : see the comment at the top of the kernels.

    W : ndarray of shape (n_samples,)

    out : ndarray of shape (n_columns, n_columns)
    """
    n_levels = np.diff(offsets)
    out[:] = 0
    # np.einsum gives a writeable view of the diagonal.
    categorical_rmatmul(codes, offsets, W, out=np.einsum("ii->i", out))
    for j in range(codes.shape[1]):
        sl_j = slice(offsets[j], offsets[j + 1])
        for i in range(j):
            sl_i = slice(offsets[i], offsets[i + 1])
            table = np.bincount(
                codes[:, i].astype(np.intp) * (n_levels[j] + 1) + codes[:, j],
                weights=W,
                minlength=(n_levels[i] + 1) * (n_levels[j] + 1),
            )
            table = table.reshape(n_levels[i] + 1, n_levels[j] + 1)[1:, 1:]
            out[sl_i, sl_j] = table
            out[sl_j, sl_i] = table.T


def categorical_dense_sandwich(codes, offsets, X, W, out):
    """Compute X_cat.T @ diag(W) @ X for one-hot encoded X_cat and dense X.

    Parameters
    ----------
    codes, offsets : see the comment at the top of the kernels.

    X : ndarray of shape (n_samples, n_features)

    W : ndarray of shape (n_samples,)

    out : ndarray of shape (n_columns, n_features)
    """
    # Sum of W * X per level.
    categorical_rmatmul(codes, offsets, W[:, None] * X, out=out)


def categorical_sparse_sandwich(codes, offsets, X, W, out):
    """Compute X_cat.T @ diag(W) @ X for one-hot encoded X_cat and sparse X.

    Parameters
    ----------
    codes, offsets : see the comment at the top of the kernels.

    X : sparse array of shape (n_samples, n_features)

    W : ndarray of shape (n_samples,)

    out : ndarray of shape (n_columns, n_features)
    """
    # Note: This materializes the one-hot encoded matrix.
    X_cat = _categorical_tosparse(codes, offsets, dtype=X.dtype)
    out[:] = safe_sparse_dot(X_cat.T, _weighted_sparse(X, W), dense_output=True)


def dense_sparse_sandwich(X_dense, X_sparse, W, out):
    """Compute X_dense.T @ diag(W) @ X_sparse."""
    out[:] = safe_sparse_dot(
        X_dense.T, _weighted_sparse(X_sparse, W), dense_output=True
    )


# Helpers of the kernels and blocks
def _weighted_sparse(X, W):
    """Return diag(W) @ X for sparse X."""
    return sparse.dia_array((W, 0), shape=(W.shape[0], W.shape[0])) @ X


def _categorical_tosparse(codes, offsets, dtype):
    """Return the one-hot encoded matrix as CSR array with int32 indices if possible.

    Parameters
    ----------
    codes, offsets : see the comment at the top of the kernels.

    dtype : dtype
        Dtype of the values of the returned array.

    Returns
    -------
    X : csr_array of shape (n_samples, n_columns)
    """
    # Each row has one entry per feature with a level, already sorted by column.
    has_level = codes > 0
    indptr = np.concatenate(([0], np.cumsum(np.count_nonzero(has_level, axis=1))))
    # Boolean indexing goes row by row, i.e. it gives the indices in CSR order.
    indices = (codes + (offsets[:-1] - 1))[has_level]
    if indices.shape[0] < np.iinfo(np.int32).max:
        # The Cython coordinate descent solvers require int32 indices.
        indices, indptr = indices.astype(np.int32), indptr.astype(np.int32)
    return sparse.csr_array(
        (np.ones(indices.shape[0], dtype=dtype), indices, indptr),
        shape=(codes.shape[0], offsets[-1]),
    )


# Blocks
# ------
class _Block:
    """Interface of a block of columns of a `_DesignMatrix`.

    A block represents a design matrix X of shape `(n_samples, n_columns)` of one
    kind, e.g. only dense numerical or only categorical columns. As the kernels, all
    methods but `tosparse` write their result into the preallocated array `out`.
    A new kind of block must implement `matmul`, `rmatmul` and `tosparse`.

    Attributes
    ----------
    shape : tuple of int
        `(n_samples, n_columns)`
    """

    shape = (0, 0)

    def matmul(self, w, out):
        """Compute `X @ w` for 1-dim or 2-dim w."""
        raise NotImplementedError

    def rmatmul(self, v, out):
        """Compute `X.T @ v` for 1-dim or 2-dim v."""
        raise NotImplementedError

    def sandwich(self, W, out):
        """Compute `X.T @ diag(W) @ X`, by default slowly via `tosparse`."""
        _generic_sandwich(self, self, W, out=out)

    def use_sparse_products(self, dtype):
        """Trade memory for faster `matmul` and `rmatmul`, by default do nothing."""

    def tosparse(self, dtype):
        """Return the block as sparse array with int32 indices if possible."""
        raise NotImplementedError


class _DenseBlock(_Block):
    """Block of dense columns.

    Parameters
    ----------
    X : ndarray of shape (n_samples, n_columns)
    """

    def __init__(self, X):
        self.X = X
        self.shape = X.shape

    def matmul(self, w, out):
        dense_matmul(self.X, w, out=out)

    def rmatmul(self, v, out):
        dense_rmatmul(self.X, v, out=out)

    def sandwich(self, W, out):
        dense_sandwich(self.X, W, out=out)

    def tosparse(self, dtype):
        return sparse.csr_array(self.X, dtype=dtype)


class _SparseBlock(_Block):
    """Block of sparse columns.

    Parameters
    ----------
    X : sparse array of shape (n_samples, n_columns)
    """

    def __init__(self, X):
        self.X = X
        self.shape = X.shape

    def matmul(self, w, out):
        sparse_matmul(self.X, w, out=out)

    def rmatmul(self, v, out):
        sparse_rmatmul(self.X, v, out=out)

    def sandwich(self, W, out):
        sparse_sandwich(self.X, W, out=out)

    def tosparse(self, dtype):
        return sparse.csr_array(self.X, dtype=dtype)


class _CategoricalBlock(_Block):
    """One-hot encoded categorical features stored as integer codes.

    Parameters
    ----------
    codes : array-like of shape (n_samples, n_categorical_features) of integers
        Level of each sample plus one, i.e. 1, ..., n_levels[j] for feature j. A code
        of 0 means that the sample has no level, i.e. all columns of this feature are
        zero. This is used for a dropped (reference) level.

    n_levels : array-like of shape (n_categorical_features,)
        Number of levels, i.e. number of columns, of each one-hot encoded feature.

    Attributes
    ----------
    codes : F-contiguous ndarray of shape (n_samples, n_categorical_features), \
            dtype=CODE_DTYPE

    offsets : ndarray of shape (n_categorical_features + 1,), dtype=np.intp
        The one-hot encoded feature j occupies the columns
        `offsets[j]:offsets[j + 1]` of this block.
    """

    def __init__(self, codes, n_levels):
        self.codes = np.asfortranarray(codes, dtype=CODE_DTYPE)
        self.offsets = np.concatenate(([0], np.cumsum(n_levels))).astype(np.intp)
        self.shape = (self.codes.shape[0], int(self.offsets[-1]))
        self._X_sparse = None

    def use_sparse_products(self, dtype):
        # TODO: Remove once the kernels categorical_matmul and categorical_rmatmul
        # are implemented in Cython.
        self._X_sparse = self.tosparse(dtype)

    def matmul(self, w, out):
        if self._X_sparse is not None:
            sparse_matmul(self._X_sparse, w, out=out)
        else:
            categorical_matmul(self.codes, self.offsets, w, out=out)

    def rmatmul(self, v, out):
        if self._X_sparse is not None:
            sparse_rmatmul(self._X_sparse, v, out=out)
        else:
            categorical_rmatmul(self.codes, self.offsets, v, out=out)

    def sandwich(self, W, out):
        categorical_sandwich(self.codes, self.offsets, W, out=out)

    def tosparse(self, dtype):
        return _categorical_tosparse(self.codes, self.offsets, dtype=dtype)


def _generic_sandwich(block_a, block_b, W, out):
    """Slow fallback that materializes both blocks as sparse arrays."""
    out[:] = safe_sparse_dot(
        block_a.tosparse(W.dtype).T,
        _weighted_sparse(block_b.tosparse(W.dtype), W),
        dense_output=True,
    )


# Functions (block_a, block_b, W, out) that write block_a.T @ diag(W) @ block_b into
# out, for two different blocks. Only one order of each pair of types is needed. Pairs
# without entry use _generic_sandwich.
_CROSS_SANDWICH = {
    (_CategoricalBlock, _DenseBlock): lambda cat, dense, W, out: (
        categorical_dense_sandwich(cat.codes, cat.offsets, dense.X, W, out=out)
    ),
    (_CategoricalBlock, _SparseBlock): lambda cat, sp, W, out: (
        categorical_sparse_sandwich(cat.codes, cat.offsets, sp.X, W, out=out)
    ),
    (_DenseBlock, _SparseBlock): lambda dense, sp, W, out: (
        dense_sparse_sandwich(dense.X, sp.X, W, out=out)
    ),
}


def _cross_sandwich(block_a, block_b, W, out):
    """Compute `block_a.T @ diag(W) @ block_b` for two different blocks."""
    func = _CROSS_SANDWICH.get((type(block_a), type(block_b)))
    if func is not None:
        return func(block_a, block_b, W, out=out)
    func = _CROSS_SANDWICH.get((type(block_b), type(block_a)))
    if func is not None:
        # out.T is a view.
        return func(block_b, block_a, W, out=out.T)
    _generic_sandwich(block_a, block_b, W, out=out)


# Design matrix
# -------------
class _MatmulMixin:
    """Mixin that provides the operator `@` based on `matmul` and `rmatmul`.

    Note that the method `rmatmul(v)` computes `X.T @ v`, analogous to `rmatvec` of
    `scipy.sparse.linalg.LinearOperator`. It must not be confused with Python's
    reflected operator `__rmatmul__(v)`, which computes `v @ X`.
    """

    ndim = 2
    # Make NumPy defer to __rmatmul__ in `ndarray @ X` instead of treating X as a
    # 0-dim array.
    __array_ufunc__ = None

    def __matmul__(self, other):
        """Compute `X @ other` for 1-dim or 2-dim other."""
        return self.matmul(other)

    def __rmatmul__(self, other):
        """Compute `other @ X` for 1-dim or 2-dim other."""
        if np.ndim(other) == 1:
            # v @ X = X.T @ v
            return self.rmatmul(other)
        # V @ X = (X.T @ V.T).T
        return self.rmatmul(np.asarray(other).T).T


class _TransposedDesignMatrix(_MatmulMixin):
    """Transposed view `X.T` of a `_DesignMatrix` X.

    It only supports products with arrays.

    Parameters
    ----------
    X : _DesignMatrix

    Attributes
    ----------
    shape : tuple of int
        `(n_columns, n_samples)`

    dtype : dtype

    T : _DesignMatrix
        The design matrix X itself.
    """

    def __init__(self, X):
        self._X = X
        self.shape = X.shape[::-1]
        self.dtype = X.dtype

    @property
    def T(self):
        return self._X

    def matmul(self, v):
        """Compute `X.T @ v` for 1-dim or 2-dim v."""
        return self._X.rmatmul(v)

    def rmatmul(self, w):
        """Compute `X @ w` for 1-dim or 2-dim w."""
        return self._X.matmul(w)


class _DesignMatrix(_MatmulMixin):
    """Design matrix `X = [block_1 | block_2 | ...]`, each block with its own structure.

    Only the operations needed by `LinearModelLoss` are implemented, i.e. the
    products `X @ w` and `X.T @ v` with 1-dim and 2-dim arrays and the sandwich
    product. Note that it is not an array, e.g. it can't be indexed.

    Parameters
    ----------
    blocks : list of _Block
        Blocks with the same number of rows.

    dtype : dtype
        Floating point dtype of the matrix.

    Attributes
    ----------
    shape : tuple of int
        `(n_samples, n_columns)`

    T : _TransposedDesignMatrix
        Transposed view that supports `X.T @ v`.
    """

    def __init__(self, blocks, dtype):
        self.blocks = list(blocks)
        self.dtype = np.dtype(dtype)
        offsets = np.cumsum([0] + [block.shape[1] for block in self.blocks])
        self._slices = [slice(start, stop) for start, stop in pairwise(offsets)]
        self.shape = (self.blocks[0].shape[0], int(offsets[-1]))

    @property
    def T(self):
        return _TransposedDesignMatrix(self)

    def _check_ndim(self, array):
        array = np.asarray(array)
        if array.ndim not in (1, 2):
            raise NotImplementedError(
                "Only products with 1-dim and 2-dim arrays are supported."
            )
        return array

    def matmul(self, w):
        """Compute `X @ w` for w of shape (n_columns,) or (n_columns, n_outputs)."""
        w = self._check_ndim(w)
        dtype = np.result_type(self.dtype, w.dtype)
        out = np.empty((self.shape[0], *w.shape[1:]), dtype=dtype)
        self.blocks[0].matmul(w[self._slices[0]], out=out)
        if len(self.blocks) > 1:
            # One buffer for the results of all the other blocks.
            buffer = np.empty_like(out)
            for block, sl in zip(self.blocks[1:], self._slices[1:]):
                block.matmul(w[sl], out=buffer)
                out += buffer
        return out

    def rmatmul(self, v):
        """Compute `X.T @ v` for v of shape (n_samples,) or (n_samples, n_outputs)."""
        v = self._check_ndim(v)
        dtype = np.result_type(self.dtype, v.dtype)
        out = np.empty((self.shape[1], *v.shape[1:]), dtype=dtype)
        for block, sl in zip(self.blocks, self._slices):
            block.rmatmul(v, out=out[sl])
        return out

    def use_sparse_products(self):
        """Trade memory for faster products `X @ w` and `X.T @ v`.

        This is meant for solvers that only use these products and that use them
        many times, e.g. lbfgs and newton-cg. The one-hot encoded categorical
        features are then additionally held as sparse array, because the products of
        SciPy are faster than the NumPy kernels `categorical_matmul` and
        `categorical_rmatmul`. The sandwich product is not affected.
        """
        for block in self.blocks:
            block.use_sparse_products(self.dtype)

    def sandwich(self, W):
        """Compute `X.T @ diag(W) @ X` as dense array without materializing X."""
        out = np.empty((self.shape[1], self.shape[1]), dtype=self.dtype)
        for j, (block_j, sl_j) in enumerate(zip(self.blocks, self._slices)):
            # The blocks write directly into views of out.
            block_j.sandwich(W, out=out[sl_j, sl_j])
            for block_i, sl_i in zip(self.blocks[:j], self._slices[:j]):
                _cross_sandwich(block_i, block_j, W, out=out[sl_i, sl_j])
                out[sl_j, sl_i] = out[sl_i, sl_j].T
        return out

    def tosparse(self, format="csr"):
        """Materialize the matrix as a sparse array."""
        X = sparse.hstack(
            [block.tosparse(self.dtype) for block in self.blocks],
            format=format,
        )
        return _align_api_if_sparse(X)


# Estimator mixin
# ---------------
def _check_2d_X(X):
    """Validate that X is 2-dimensional without converting its dtype.

    X with categorical features can't be validated by `validate_data` as a whole
    because categorical features can be non-numeric.
    """
    if nw.dependencies.is_into_dataframe(X):
        return X
    return check_array(
        X, accept_sparse=["csr", "csc"], dtype=None, ensure_all_finite=False
    )


class _CategoricalFeaturesMixin:
    """Mixin for linear models with the parameter `categorical_features`.

    It turns the input X into a `_DesignMatrix` and translates between the columns of
    this design matrix and the fitted attribute `coef_`:

    - The design matrix has the one-hot encoded levels of the categorical features,
      without reference levels, followed by the numeric features.
    - `coef_` is in the order of the features of X, each categorical feature replaced
      by all its levels. The coefficients of reference levels are zero.

    The estimator needs the parameters `categorical_features` and `fit_intercept`.
    """

    def _check_categorical_features(self, X):
        """Set the attribute `is_categorical_`.

        Returns
        -------
        X : {ndarray, sparse matrix, dataframe}
            The input X. Only if `categorical_features` is not None, it is validated
            to be 2-dimensional.
        """
        # A warm start needs to know to which features and levels the coefficients of
        # the previous call to fit belong.
        self._previous_coef_names = None
        if (
            getattr(self, "warm_start", False)
            and getattr(self, "is_categorical_", None) is not None
            and hasattr(self, "coef_")
        ):
            self._previous_coef_names = self.coef_names_
        self.is_categorical_ = None
        if self.categorical_features is not None:
            X = _check_2d_X(X)
            self.is_categorical_ = _check_categorical_features(
                X, self.categorical_features
            )
        return X

    def _fit_categorical_encoder(self, X_cat, use_reference_levels):
        """Fit the encoder of the categorical features and set the layout of `coef_`.

        Parameters
        ----------
        X_cat : array-like of shape (n_samples, n_categorical_features)
            The categorical features of X.

        use_reference_levels : bool
            Whether the first level of the categorical features is the reference
            level, see `_has_reference`.

        Attributes
        ----------
        _cat_encoder : OrdinalEncoder

        _n_levels : ndarray of shape (n_categorical_features,)
            Number of levels of each categorical feature.

        _has_reference : ndarray of shape (n_categorical_features,), dtype=bool
            Whether the first level of a categorical feature is the reference level
            without a column in the design matrix.

        _n_coef : int
            Number of coefficients (of one output).

        _coef_index : ndarray of shape (n_columns,)
            Column k of the design matrix belongs to coefficient `_coef_index[k]`.
        """
        self._cat_encoder = OrdinalEncoder(
            handle_unknown="error", encoded_missing_value=-1, dtype=CODE_DTYPE
        )
        self._cat_encoder.fit(X_cat)
        n_levels = np.array([len(c) for c in self._cat_encoder.categories_])
        has_reference = np.zeros(n_levels.shape[0], dtype=bool)
        if use_reference_levels:
            # Without intercept, one categorical feature can keep all its levels.
            has_reference[int(not self.fit_intercept) :] = True
        self._n_levels = n_levels
        self._has_reference = has_reference

        is_categorical = self.is_categorical_
        n_coef_per_feature = np.ones(is_categorical.shape[0], dtype=np.intp)
        n_coef_per_feature[is_categorical] = n_levels
        first_coef = np.cumsum(n_coef_per_feature) - n_coef_per_feature
        self._n_coef = int(n_coef_per_feature.sum())
        self._coef_index = np.concatenate(
            [
                first + np.arange(ref, n)
                for first, ref, n in zip(
                    first_coef[is_categorical], has_reference, n_levels
                )
            ]
            + [first_coef[~is_categorical]]
        )

    def _preprocess_X(self, X, *, reset, use_reference_levels=False):
        """Validate X and encode its categorical features.

        This is only used if X has categorical features, i.e. if
        `self.is_categorical_` is not None.

        Parameters
        ----------
        X : {array-like, sparse matrix, dataframe} of shape (n_samples, n_features)
            Input data.

        reset : bool
            Whether to reset the `n_features_in_` and `feature_names_in_` attributes
            and to fit the encoder of the categorical features.

        use_reference_levels : bool, default=False
            Whether the first level of the categorical features is the reference
            level. This is needed to avoid collinearity of models without penalty.
            Only used if `reset=True`.

        Returns
        -------
        X : _DesignMatrix of shape (n_samples, n_columns)
            One-hot encoded categorical features, without reference levels, followed
            by the numeric features.
        """
        if get_config()["array_api_dispatch"]:
            # A _DesignMatrix is no array of any array namespace.
            raise ValueError(
                "categorical_features is not supported with array API dispatch "
                "enabled, i.e. not for array API inputs."
            )
        X = _check_2d_X(X)
        # Only sets or checks n_features_in_ and feature_names_in_.
        validate_data(self, X, reset=reset, skip_check_array=True)
        is_categorical = self.is_categorical_
        X_cat = _safe_indexing(X, np.flatnonzero(is_categorical), axis=1)
        X_num = _safe_indexing(X, np.flatnonzero(~is_categorical), axis=1)
        if sparse.issparse(X_cat):
            X_cat = X_cat.toarray()
        X_num = check_array(
            X_num,
            accept_sparse=["csr", "csc"],
            dtype=[np.float64, np.float32],
            ensure_min_features=0,
            input_name="X",
            estimator=self,
        )
        if reset:
            self._fit_categorical_encoder(X_cat, use_reference_levels)

        codes = np.asfortranarray(self._cat_encoder.transform(X_cat))
        # Missing values form their own level, which is the last category.
        np.copyto(codes, (self._n_levels - 1).astype(CODE_DTYPE), where=codes == -1)
        # _CategoricalBlock needs the level plus one, 0 means no level, i.e. all zeros
        # in the one-hot encoded feature. This is exactly the code of a reference
        # level.
        codes[:, ~self._has_reference] += 1
        blocks = [_CategoricalBlock(codes, self._n_levels - self._has_reference)]
        if X_num.shape[1] > 0:
            Block = _SparseBlock if sparse.issparse(X_num) else _DenseBlock
            blocks.append(Block(X_num))
        return _DesignMatrix(blocks, dtype=X_num.dtype)

    def _coef_of_design_matrix(self, coef, warm_start=False):
        """Return the coefficients of the columns of the design matrix.

        Parameters
        ----------
        coef : ndarray of shape (n_coef,) or (n_outputs, n_coef)
            Coefficients in the layout of `coef_`.

        warm_start : bool, default=False
            Whether coef is the `coef_` of the previous call to fit. It is then
            checked that it belongs to the same features and levels as the current
            design matrix.
        """
        if (
            warm_start
            and self._previous_coef_names is not None
            and not np.array_equal(self._previous_coef_names, self.coef_names_)
        ):
            raise ValueError(
                "With warm_start=True and categorical_features, X must have the "
                "same features and the same levels of the categorical features as "
                "in the previous call to fit."
            )
        return coef[..., self._coef_index]

    def _coef_from_design_matrix(self, coef):
        """Return the coefficients in the layout of `coef_`.

        Parameters
        ----------
        coef : ndarray of shape (n_columns,) or (n_outputs, n_columns)
            Coefficients of the columns of the design matrix.
        """
        out = np.zeros((*coef.shape[:-1], self._n_coef), dtype=coef.dtype)
        out[..., self._coef_index] = coef
        return out

    @property
    def coef_names_(self):
        """Names of the coefficients in `coef_`.

        This is computed on access instead of being stored, because there can be many
        one-hot encoded levels.
        """
        check_is_fitted(self)
        feature_names = getattr(self, "feature_names_in_", None)
        if getattr(self, "is_categorical_", None) is None:
            if feature_names is None:
                raise AttributeError(
                    "coef_names_ is only available if X has feature names or if "
                    "categorical_features is used."
                )
            return feature_names
        if feature_names is None:
            feature_names = [f"x{i}" for i in range(self.n_features_in_)]
        categories = iter(self._cat_encoder.categories_)
        names = []
        for name, is_categorical in zip(feature_names, self.is_categorical_):
            if is_categorical:
                names += [f"{name}_{level}" for level in next(categories)]
            else:
                names.append(name)
        return np.asarray(names, dtype=object)
