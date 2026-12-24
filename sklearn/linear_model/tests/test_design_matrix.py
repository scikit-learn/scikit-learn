# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

from typing import Literal

import numpy as np
import pytest
import scipy.sparse as sp

from sklearn.linear_model import _design_matrix
from sklearn.linear_model._design_matrix import (
    CODE_DTYPE,
    _Block,
    _CategoricalBlock,
    _DenseBlock,
    _DesignMatrix,
    _SparseBlock,
)
from sklearn.linear_model._linear_loss import sandwich_dot
from sklearn.utils._testing import assert_allclose
from sklearn.utils.fixes import _sparse_random_array


def make_design_matrix(
    n_samples: int,
    n_levels: list[int],
    n_numeric: int,
    numeric_format: Literal["dense", "csr"],
    dtype: type[np.floating],
) -> _DesignMatrix:
    """Create a _DesignMatrix with random content.

    Returns
    -------
    _DesignMatrix : one categorical block with len(n_levels) features (including
        samples without level) and one numeric block with n_numeric columns
    """
    rng = np.random.default_rng(0)
    codes = np.column_stack([rng.integers(0, n + 1, n_samples) for n in n_levels])
    blocks: list[_Block] = [_CategoricalBlock(codes=codes, n_levels=n_levels)]
    if n_numeric > 0:
        X_num = rng.standard_normal((n_samples, n_numeric)).astype(dtype)
        if numeric_format == "csr":
            blocks.append(_SparseBlock(sp.csr_array(X_num)))
        else:
            blocks.append(_DenseBlock(X_num))
    return _DesignMatrix(blocks, dtype=dtype)


def test_categorical_block_attributes():
    """Test the memory layout that (Cython) kernels rely on."""
    block = _CategoricalBlock(codes=[[0, 2], [1, 1], [3, 0]], n_levels=[3, 2])
    assert block.shape == (3, 5)
    X_sparse = block.tosparse(np.float32)
    assert X_sparse.format == "csr"
    assert X_sparse.dtype == np.float32
    assert X_sparse.indices.dtype == X_sparse.indptr.dtype == np.int32
    assert X_sparse.has_canonical_format
    np.testing.assert_array_equal(X_sparse.indptr, [0, 1, 3, 4])
    np.testing.assert_array_equal(X_sparse.indices, [4, 0, 3, 2])
    assert block.codes.dtype == CODE_DTYPE
    assert block.codes.flags.f_contiguous
    assert block.offsets.tolist() == [0, 3, 5]
    assert block.offsets.dtype == np.intp
    expected = [[0, 0, 0, 0, 1], [1, 0, 0, 1, 0], [0, 0, 1, 0, 0]]
    np.testing.assert_array_equal(block.tosparse(np.float64).toarray(), expected)


def test_design_matrix_wrong_ndim():
    """Test that products raise for arrays that are neither 1-dim nor 2-dim."""
    X = make_design_matrix(10, [3], 1, "dense", np.float64)
    n_samples, n_columns = X.shape
    msg = "Only products with 1-dim and 2-dim arrays are supported"
    with pytest.raises(NotImplementedError, match=msg):
        X.matmul(np.ones((n_columns, 2, 2)))
    with pytest.raises(NotImplementedError, match=msg):
        X.rmatmul(np.ones((n_samples, 2, 2)))
    with pytest.raises(NotImplementedError, match=msg):
        X @ np.ones((n_columns, 2, 2))
    with pytest.raises(NotImplementedError, match=msg):
        X.T @ np.ones((n_samples, 2, 2))


def test_design_matrix_matmul_and_transposed():
    """Test the operator `@` from left and right as well as the transposed view."""
    n_samples = 10
    X = make_design_matrix(n_samples, [3, 2], 2, "dense", np.float64)
    X_dense = X.tosparse().toarray()
    rng = np.random.default_rng(0)
    w = rng.standard_normal(X.shape[1])
    v = rng.standard_normal(n_samples)

    assert_allclose(X @ w, X_dense @ w)
    assert_allclose(X.T @ v, X_dense.T @ v)
    # ndarrays on the left
    assert_allclose(v @ X, v @ X_dense)
    assert_allclose(w @ X.T, w @ X_dense.T)

    assert X.T.shape == (X.shape[1], n_samples)
    assert X.T.dtype == X.dtype
    assert X.T.T is X
    with pytest.raises(AttributeError):
        X.T.T = X  # read-only
    assert_allclose(X.T.matmul(v), X.rmatmul(v))
    assert_allclose(X.T.rmatmul(w), X.matmul(w))

    # Products with 2-dim arrays, as needed for multiclass problems.
    M = rng.standard_normal((X.shape[1], 3))
    V = rng.standard_normal((n_samples, 3))
    assert_allclose(X @ M, X_dense @ M)
    assert_allclose(X.T @ V, X_dense.T @ V)
    # ndarrays on the left
    assert_allclose(V.T @ X, V.T @ X_dense)
    assert_allclose(M.T @ X.T, M.T @ X_dense.T)
    assert_allclose(X.T.matmul(V), X.rmatmul(V))
    assert_allclose(X.T.rmatmul(M), X.matmul(M))

    # The transposed view is only good for products.
    assert not hasattr(X.T, "sandwich")


@pytest.mark.parametrize("n_levels", [[4], [3, 5], [1, 4, 2]])
@pytest.mark.parametrize("n_numeric", [0, 3])
@pytest.mark.parametrize("numeric_format", ["dense", "csr"])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("sparse_products", [False, True])
def test_design_matrix_matches_sparse(
    n_levels, n_numeric, numeric_format, dtype, sparse_products
):
    """Test all products and sandwich against the materialized sparse matrix."""
    n_samples = 50
    X_design = make_design_matrix(n_samples, n_levels, n_numeric, numeric_format, dtype)
    X_sparse = X_design.tosparse()
    if sparse_products:
        X_design.use_sparse_products()
        X_cat = X_design.blocks[0]._X_sparse
        assert X_cat.dtype == dtype
        assert X_cat.shape == (n_samples, sum(n_levels))
    else:
        assert X_design.blocks[0]._X_sparse is None
    assert X_design.shape == X_sparse.shape == (n_samples, sum(n_levels) + n_numeric)
    assert X_sparse.dtype == dtype
    assert X_sparse.indices.dtype == np.int32

    rng = np.random.default_rng(1)
    w = rng.standard_normal(X_design.shape[1]).astype(dtype)
    v = rng.standard_normal(n_samples).astype(dtype)
    W = rng.uniform(size=n_samples).astype(dtype)

    M = rng.standard_normal((X_design.shape[1], 3)).astype(dtype)
    V = rng.standard_normal((n_samples, 3)).astype(dtype)

    rtol = 1e-5 if dtype == np.float32 else 1e-7
    for res, expected in [
        (X_design.matmul(w), X_sparse @ w),
        (X_design.rmatmul(v), X_sparse.T @ v),
        (X_design.matmul(M), X_sparse @ M),
        (X_design.rmatmul(V), X_sparse.T @ V),
        # The same with arrays that are not contiguous.
        (X_design.matmul(M[:, ::2]), X_sparse @ M[:, ::2]),
        (X_design.rmatmul(V[:, ::2]), X_sparse.T @ V[:, ::2]),
    ]:
        assert res.dtype == dtype
        assert res.shape == expected.shape
        assert_allclose(res, expected, rtol=rtol, atol=rtol)
    H = X_design.sandwich(W)
    assert H.dtype == dtype
    assert_allclose(H, sandwich_dot(X_sparse, W), rtol=rtol, atol=rtol)
    # The generic entry point dispatches to the fast implementation.
    np.testing.assert_array_equal(sandwich_dot(X_design, W), H)


def _assert_all_products_match(X):
    """Assert that all products of X equal the ones of the materialized matrix."""
    n_samples, n_columns = X.shape
    X_dense = X.tosparse().toarray()
    rng = np.random.default_rng(42)
    w = rng.standard_normal(n_columns)
    v = rng.standard_normal(n_samples)
    W = rng.uniform(size=n_samples)
    M = rng.standard_normal((n_columns, 2))
    V = rng.standard_normal((n_samples, 2))
    for sparse_products in [False, True]:
        if sparse_products:
            X.use_sparse_products()
        assert_allclose(X @ w, X_dense @ w, atol=1e-12)
        assert_allclose(X.T @ v, X_dense.T @ v, atol=1e-12)
        assert_allclose(X @ M, X_dense @ M, atol=1e-12)
        assert_allclose(X.T @ V, X_dense.T @ V, atol=1e-12)
        assert_allclose(X.sandwich(W), X_dense.T @ (W[:, None] * X_dense), atol=1e-12)


@pytest.mark.parametrize(
    "codes, n_levels",
    [
        ([[2, 0]], [3, 2]),  # a single row
        (np.arange(8).reshape(4, 2) * 5, [50, 50]),  # more levels than rows
        (np.zeros((6, 2)), [3, 2]),  # no row has a level
        ([[0, 1], [0, 2], [0, 0]], [0, 2]),  # a feature without any level
        (np.zeros((6, 1)), [0]),  # no columns at all
    ],
    ids=["one-row", "more-levels-than-rows", "all-code-0", "zero-levels", "no-columns"],
)
@pytest.mark.parametrize("n_numeric", [0, 2])
def test_design_matrix_categorical_edge_cases(codes, n_levels, n_numeric):
    """Test shapes of categorical blocks that are easy to get wrong."""
    codes = np.asarray(codes, dtype=np.int64)
    blocks = [_CategoricalBlock(codes, n_levels)]
    if n_numeric > 0:
        rng = np.random.default_rng(0)
        blocks.append(_DenseBlock(rng.standard_normal((codes.shape[0], n_numeric))))
    X = _DesignMatrix(blocks, np.float64)
    assert X.shape == (codes.shape[0], sum(n_levels) + n_numeric)
    _assert_all_products_match(X)


@pytest.mark.parametrize(
    "variant", ["read-only", "F-contiguous", "strided", "csc", "int64-indices"]
)
def test_design_matrix_memory_layouts(variant):
    """Test that the products do not depend on the memory layout of the data."""
    rng = np.random.default_rng(0)
    n_samples = 20
    X_num = rng.standard_normal((n_samples, 6))
    if variant == "read-only":
        X_num = X_num[:, :3].copy()
        X_num.setflags(write=False)
        block = _DenseBlock(X_num)
    elif variant == "F-contiguous":
        block = _DenseBlock(np.asfortranarray(X_num[:, :3]))
    elif variant == "strided":
        block = _DenseBlock(X_num[:, ::2])
    elif variant == "csc":
        block = _SparseBlock(sp.csc_array(X_num[:, :3]))
    else:
        X_csr = sp.csr_array(X_num[:, :3])
        X_csr.indices = X_csr.indices.astype(np.int64)
        X_csr.indptr = X_csr.indptr.astype(np.int64)
        block = _SparseBlock(X_csr)
    codes = rng.integers(0, 4, (n_samples, 2))
    codes.setflags(write=False)
    X = _DesignMatrix([_CategoricalBlock(codes, [3, 3]), block], np.float64)
    _assert_all_products_match(X)


@pytest.mark.parametrize("kind", ["categorical", "dense", "sparse"])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_block_methods_write_into_out(kind, dtype):
    """Test that blocks overwrite `out`, also if it is a view, and return nothing."""
    rng = np.random.default_rng(0)
    n_samples = 20
    if kind == "categorical":
        block = _CategoricalBlock(rng.integers(0, 4, (n_samples, 2)), [3, 3])
    elif kind == "dense":
        block = _DenseBlock(rng.standard_normal((n_samples, 4)).astype(dtype))
    else:
        X = _sparse_random_array((n_samples, 4), density=0.3, rng=rng, dtype=dtype)
        block = _SparseBlock(X.tocsr())
    n_columns = block.shape[1]
    X_dense = block.tosparse(dtype).toarray()
    w = rng.standard_normal(n_columns).astype(dtype)
    v = rng.standard_normal(n_samples).astype(dtype)
    M = rng.standard_normal((n_columns, 3)).astype(dtype)
    V = rng.standard_normal((n_samples, 3)).astype(dtype)
    W = rng.uniform(size=n_samples).astype(dtype)
    rtol = 1e-5 if dtype == np.float32 else 1e-7

    for method, arg, expected in [
        ("matmul", w, X_dense @ w),
        ("rmatmul", v, X_dense.T @ v),
        ("matmul", M, X_dense @ M),
        ("rmatmul", V, X_dense.T @ V),
        ("sandwich", W, X_dense.T @ (W[:, None] * X_dense)),
    ]:
        # A larger array full of garbage, the result goes into a strided view of it.
        base = np.full(tuple(2 * n for n in expected.shape), 99, dtype=dtype)
        out = base[(slice(None, None, 2),) * expected.ndim]
        assert getattr(block, method)(arg, out=out) is None
        assert_allclose(out, expected, rtol=rtol, atol=rtol)
        # Nothing else was touched.
        assert np.sum(base == 99) == base.size - out.size


@pytest.mark.parametrize("order", [[0, 1, 2], [2, 1, 0], [1, 2, 0]])
def test_design_matrix_block_order(order):
    """Test that the sandwich product works for any order of the blocks.

    Each pair of kinds of blocks has only one kernel, the other order must use the
    transposed.
    """
    rng = np.random.default_rng(0)
    n_samples = 30
    blocks = [
        _CategoricalBlock(rng.integers(0, 4, (n_samples, 2)), [3, 3]),
        _DenseBlock(rng.normal(size=(n_samples, 2))),
        _SparseBlock(
            _sparse_random_array((n_samples, 4), density=0.3, rng=rng).tocsr()
        ),
    ]
    X = _DesignMatrix([blocks[i] for i in order], np.float64)
    X_dense = X.tosparse().toarray()
    W = rng.uniform(size=n_samples)
    assert_allclose(X.sandwich(W), X_dense.T @ (W[:, None] * X_dense))


def test_design_matrix_generic_block():
    """A block that only implements the basic interface works via the generic kernel.

    This is what a future spline block starts with.
    """

    class SplineLikeBlock(_Block):
        def __init__(self, X):
            self.X = X
            self.shape = X.shape

        def matmul(self, w, out):
            out[:] = self.X @ w

        def rmatmul(self, v, out):
            out[:] = self.X.T @ v

        def tosparse(self, dtype):
            return self.X.astype(dtype)

    rng = np.random.default_rng(0)
    n_samples = 30
    cat = _CategoricalBlock(rng.integers(0, 4, (n_samples, 1)), [3])
    spline_like = SplineLikeBlock(
        _sparse_random_array((n_samples, 6), density=0.3, rng=rng).tocsr()
    )
    dense = _DenseBlock(rng.normal(size=(n_samples, 2)))
    assert (type(cat), type(spline_like)) not in _design_matrix._CROSS_SANDWICH
    X = _DesignMatrix([cat, spline_like, dense], np.float64)
    X_dense = X.tosparse().toarray()
    W = rng.uniform(size=n_samples)
    assert_allclose(X.sandwich(W), X_dense.T @ (W[:, None] * X_dense))
    # The products with 2-dim arrays have a default that goes column by column.
    M = rng.standard_normal((X.shape[1], 3))
    V = rng.standard_normal((n_samples, 3))
    assert_allclose(X @ M, X_dense @ M)
    assert_allclose(X.T @ V, X_dense.T @ V)
