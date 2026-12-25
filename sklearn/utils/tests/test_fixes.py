# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np
import pytest
import scipy as sp

from sklearn.utils._testing import assert_array_equal
from sklearn.utils.fixes import (
    _ensure_sparse_index_int32,
    _object_dtype_isnan,
    _safely_cast_index_arrays,
    _scipy_rng_kwarg,
    _smallest_admissible_index_dtype,
)


@pytest.mark.parametrize("dtype, val", ([object, 1], [object, "a"], [float, 1]))
def test_object_dtype_isnan(dtype, val):
    X = np.array([[val, np.nan], [np.nan, val]], dtype=dtype)

    expected_mask = np.array([[False, True], [True, False]])

    mask = _object_dtype_isnan(X)

    assert_array_equal(mask, expected_mask)


@pytest.mark.parametrize(
    "params, expected_dtype",
    [
        ({}, np.int32),  # default behaviour
        ({"maxval": np.iinfo(np.int32).max}, np.int32),
        ({"maxval": np.iinfo(np.int32).max + 1}, np.int64),
    ],
)
def test_smallest_admissible_index_dtype_max_val(params, expected_dtype):
    """Check the behaviour of `smallest_admissible_index_dtype` depending only on the
    `max_val` parameter.
    """
    assert _smallest_admissible_index_dtype(**params) == expected_dtype


@pytest.mark.parametrize(
    "params, expected_dtype",
    [
        # Arrays dtype is int64 and thus should not be downcasted to int32 without
        # checking the content of providing maxval.
        ({"arrays": np.array([1, 2], dtype=np.int64)}, np.int64),
        # One of the array is int64 and should not be downcasted to int32
        # for the same reasons.
        (
            {
                "arrays": (
                    np.array([1, 2], dtype=np.int32),
                    np.array([1, 2], dtype=np.int64),
                )
            },
            np.int64,
        ),
        # Both arrays are already int32: we can just keep this dtype.
        (
            {
                "arrays": (
                    np.array([1, 2], dtype=np.int32),
                    np.array([1, 2], dtype=np.int32),
                )
            },
            np.int32,
        ),
        # Arrays should be upcasted to at least int32 precision.
        ({"arrays": np.array([1, 2], dtype=np.int8)}, np.int32),
        # Check that `maxval` takes precedence over the arrays and thus upcast to
        # int64.
        (
            {
                "arrays": np.array([1, 2], dtype=np.int32),
                "maxval": np.iinfo(np.int32).max + 1,
            },
            np.int64,
        ),
    ],
)
def test_smallest_admissible_index_dtype_without_checking_contents(
    params, expected_dtype
):
    """Check the behaviour of `smallest_admissible_index_dtype` using the passed
    arrays but without checking the contents of the arrays.
    """
    assert _smallest_admissible_index_dtype(**params) == expected_dtype


@pytest.mark.parametrize(
    "params, expected_dtype",
    [
        # empty arrays should always be converted to int32 indices
        (
            {
                "arrays": (np.array([], dtype=np.int64), np.array([], dtype=np.int64)),
                "check_contents": True,
            },
            np.int32,
        ),
        # arrays respecting np.iinfo(np.int32).min < x < np.iinfo(np.int32).max should
        # be converted to int32,
        (
            {"arrays": np.array([1], dtype=np.int64), "check_contents": True},
            np.int32,
        ),
        # otherwise, it should be converted to int64. We need to create a uint32
        # arrays to accommodate a value > np.iinfo(np.int32).max
        (
            {
                "arrays": np.array([np.iinfo(np.int32).max + 1], dtype=np.uint32),
                "check_contents": True,
            },
            np.int64,
        ),
        # maxval should take precedence over the arrays contents and thus upcast to
        # int64.
        (
            {
                "arrays": np.array([1], dtype=np.int32),
                "check_contents": True,
                "maxval": np.iinfo(np.int32).max + 1,
            },
            np.int64,
        ),
        # when maxval is small, but check_contents is True and the contents
        # require np.int64, we still require np.int64 indexing in the end.
        (
            {
                "arrays": np.array([np.iinfo(np.int32).max + 1], dtype=np.uint32),
                "check_contents": True,
                "maxval": 1,
            },
            np.int64,
        ),
    ],
)
def test_smallest_admissible_index_dtype_by_checking_contents(params, expected_dtype):
    """Check the behaviour of `smallest_admissible_index_dtype` using the dtype of the
    arrays but as well the contents.
    """
    assert _smallest_admissible_index_dtype(**params) == expected_dtype


@pytest.mark.parametrize(
    "params, err_type, err_msg",
    [
        (
            {"maxval": np.iinfo(np.int64).max + 1},
            ValueError,
            "is to large to be represented as np.int64",
        ),
        (
            {"arrays": np.array([1, 2], dtype=np.float64)},
            ValueError,
            "Array dtype float64 is not supported",
        ),
        ({"arrays": [1, 2]}, TypeError, "Arrays should be of type np.ndarray"),
    ],
)
def test_smallest_admissible_index_dtype_error(params, err_type, err_msg):
    """Check that we raise the proper error message."""
    with pytest.raises(err_type, match=err_msg):
        _smallest_admissible_index_dtype(**params)


INDEX_CONSTRUCTORS = [
    sp.sparse.csc_array,
    sp.sparse.csr_array,
    sp.sparse.coo_array,
    sp.sparse.csc_matrix,
    sp.sparse.csr_matrix,
    sp.sparse.coo_matrix,
]
NO_INDEX_TEST_CONSTRUCTORS = [
    sp.sparse.bsr_array,
    sp.sparse.bsr_matrix,
    sp.sparse.dia_array,
    sp.sparse.dok_array,
    sp.sparse.lil_array,
    sp.sparse.dia_matrix,
    sp.sparse.dok_matrix,
    sp.sparse.lil_matrix,
]
SPARSE_CONSTRUCTORS = INDEX_CONSTRUCTORS + NO_INDEX_TEST_CONSTRUCTORS


@pytest.mark.parametrize("constructor", SPARSE_CONSTRUCTORS)
def test_ensure_sparse_index_int32(constructor):
    A = constructor(np.array([[1.0, 2.0, 3.0], [3.0, 2.0, 1.0]]))
    _ensure_sparse_index_int32(A)


@pytest.mark.parametrize("constructor", INDEX_CONSTRUCTORS)
def test_ensure_int32_raises(constructor):
    with pytest.raises(ValueError, match="too large"):
        rows, cols = [2, 0], [1, np.iinfo(np.int32).max + 1]
        if "csc" in constructor.__name__:
            rows, cols = cols, rows
        A = sp.sparse.coo_array(([1.0, 2.0], (rows, cols)))
        _ensure_sparse_index_int32(constructor(A))


@pytest.mark.parametrize(
    "A",
    [
        sp.sparse.csr_array(np.ones((1, 128))),
        sp.sparse.bsr_array(np.ones((2, 128)), blocksize=(2, 2)),
    ],
    ids=["csr", "bsr"],
)
def test_safely_cast_index_arrays_error_message(A):
    """Check that the error message includes `msg`."""
    # indptr[-1] (times the block height for bsr) is 128, which overflows int8
    with pytest.raises(ValueError, match="indptr values too large for int8"):
        _safely_cast_index_arrays(A, idx_dtype=np.int8, msg="int8")


def test_scipy_rng_kwarg_rejects_non_generator():
    """Check that only `None` or a `np.random.Generator` is accepted."""
    msg = "rng must be None or a numpy.random.Generator"

    with pytest.raises(TypeError, match=msg):
        _scipy_rng_kwarg(0)

    with pytest.raises(TypeError, match=msg):
        _scipy_rng_kwarg(np.random.RandomState(0))
