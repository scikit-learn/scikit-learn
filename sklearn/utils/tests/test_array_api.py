import os
from functools import partial

import numpy
import pytest
import scipy
import scipy.sparse as sp
from numpy.testing import assert_allclose
from scipy.special import expit, logit

from sklearn._config import config_context
from sklearn.base import BaseEstimator, is_classifier
from sklearn.datasets import make_classification, make_regression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.linear_model import Ridge, RidgeClassifier
from sklearn.model_selection import cross_validate
from sklearn.pipeline import FunctionTransformer, make_pipeline
from sklearn.utils import _array_api
from sklearn.utils._array_api import (
    _add_to_diagonal,
    _asarray_with_order,
    _atol_for_type,
    _average,
    _convert_to_numpy,
    _count_nonzero,
    _estimator_with_converted_arrays,
    _expit,
    _fill_diagonal,
    _fitted_attrs_as_numpy,
    _fitted_attrs_like,
    _interp,
    _is_numpy_namespace,
    _logit,
    _logsumexp,
    _matching_numpy_dtype,
    _max_precision_float_dtype,
    _median,
    _move_state,
    _ravel,
    _swapaxes,
    _take_classes,
    _validate_diagonal_args,
    array_device,
    assert_same_namespace_and_device,
    check_same_namespace,
    get_namespace,
    get_namespace_and_device,
    indexing_dtype,
    move_estimator_to,
    move_to,
    np_compat,
    supported_float_dtypes,
    yield_mixed_namespace_input_permutations,
    yield_namespace_device_dtype_combinations,
)
from sklearn.utils._testing import (
    SkipTest,
    _array_api_for_tests,
    _convert_container,
    assert_array_equal,
    assert_run_python_script_without_output,
    skip_if_array_api_compat_not_configured,
)
from sklearn.utils.fixes import _IS_32BIT, CSR_CONTAINERS, np_version, parse_version


@pytest.mark.parametrize("X", [numpy.asarray([1, 2, 3]), [1, 2, 3], (1, 2, 3)])
def test_get_namespace_ndarray_or_similar_default(X):
    """Check that get_namespace returns NumPy wrapper"""
    xp_out, is_array_api_compliant = get_namespace(X)
    assert xp_out is np_compat
    assert not is_array_api_compliant


def test_get_namespace_ndarray_creation_device():
    """Check expected behavior with device and creation functions."""
    X = numpy.asarray([1, 2, 3])
    xp_out, _ = get_namespace(X)

    full_array = xp_out.full(10, fill_value=2.0, device="cpu")
    assert_allclose(full_array, [2.0] * 10)

    with pytest.raises(ValueError, match="Unsupported device"):
        xp_out.zeros(10, device="cuda")


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("X", [numpy.asarray([1, 2, 3]), [1, 2, 3], (1, 2, 3)])
def test_get_namespace_ndarray_or_similar_default_with_dispatch(X):
    """Test get_namespace on NumPy ndarrays."""

    with config_context(array_api_dispatch=True):
        xp_out, is_array_api_compliant = get_namespace(X)
        assert is_array_api_compliant == isinstance(X, numpy.ndarray)

        # In the future, NumPy should become API compliant library and we should have
        # assert xp_out is numpy
        assert xp_out is np_compat


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("constructor_name", ["pyarrow", "pandas", "polars", "series"])
def test_get_namespace_df_with_dispatch(constructor_name):
    """Test get_namespace on dataframes and series."""

    df = _convert_container([[1, 4, 2], [3, 3, 6]], constructor_name)
    with config_context(array_api_dispatch=True):
        xp_out, is_array_api_compliant = get_namespace(df)
        assert not is_array_api_compliant

        # When operating on dataframes or series the Numpy namespace is
        # the right thing to use.
        assert xp_out is np_compat


@skip_if_array_api_compat_not_configured
def test_get_namespace_sparse_with_dispatch():
    """Test get_namespace on sparse arrays."""
    with config_context(array_api_dispatch=True):
        xp_out, is_array_api_compliant = get_namespace(sp.csr_array([[1, 2, 3]]))
        assert not is_array_api_compliant

        # When operating on sparse arrays the Numpy namespace is
        # the right thing to use.
        assert xp_out is np_compat


@skip_if_array_api_compat_not_configured
def test_get_namespace_array_api(monkeypatch):
    """Test get_namespace for ArrayAPI arrays."""
    xp = pytest.importorskip("array_api_strict")

    X_np = numpy.asarray([[1, 2, 3]])
    X_xp = xp.asarray(X_np)
    with config_context(array_api_dispatch=True):
        xp_out, is_array_api_compliant = get_namespace(X_xp)
        assert is_array_api_compliant

        with pytest.raises(TypeError):
            xp_out, is_array_api_compliant = get_namespace(X_xp, X_np)

        def mock_getenv(key):
            if key == "SCIPY_ARRAY_API":
                return "0"

        monkeypatch.setattr("os.environ.get", mock_getenv)
        assert os.environ.get("SCIPY_ARRAY_API") != "1"
        with pytest.raises(
            RuntimeError,
            match="scipy's own support is not enabled.",
        ):
            get_namespace(X_xp)


@pytest.mark.parametrize(
    "array_input, reference",
    [
        pytest.param(*args[:2], id=args[2])
        for args in yield_mixed_namespace_input_permutations()
    ],
)
def test_move_to_array_api_conversions(array_input, reference):
    """Check conversion between various namespace-device-pairs."""
    xp_to, device_to = _array_api_for_tests(reference.xp, device_name=reference.device)
    xp_from, device_from = _array_api_for_tests(
        array_input.xp, device_name=array_input.device
    )

    with config_context(array_api_dispatch=True):
        array_in = xp_from.asarray([1, 2, 3], device=device_from)
        device_reference = array_device(xp_to.asarray(1, device=device_to))
        array_out = move_to(array_in, xp=xp_to, device=device_reference)
        assert get_namespace(array_out)[0] == xp_to
        assert array_device(array_out) == device_reference


def test_move_to_sparse():
    """Check sparse inputs are handled correctly."""
    xp_numpy, _ = _array_api_for_tests("numpy", device_name=None)
    xp_torch, device = _array_api_for_tests("torch", device_name="cpu")

    sparse1 = sp.csr_array([0, 1, 2, 3])
    numpy_array = numpy.array([1, 2, 3])

    with config_context(array_api_dispatch=True):
        device_cpu = device

        # sparse and None to NumPy
        result1, result2 = move_to(sparse1, None, xp=xp_numpy, device=None)
        assert result1 is sparse1
        assert result2 is None

        # sparse to non-NumPy
        msg = r"Sparse arrays are only accepted \(and passed through\)"
        with pytest.raises(TypeError, match=msg):
            move_to(sparse1, numpy_array, xp=xp_torch, device=device_cpu)
        with pytest.raises(TypeError, match=msg):
            move_to(sparse1, None, xp=xp_torch, device=device_cpu)


def test_move_to_numpy_negative_strides_to_torch():
    """Check NumPy arrays with negative strides can be moved to torch."""
    pytest.importorskip("torch")

    code = """
import os

os.environ["SCIPY_ARRAY_API"] = "1"

import numpy
from numpy.testing import assert_allclose

from sklearn._config import config_context
from sklearn.utils._array_api import get_namespace_and_device, move_to

import torch

a = numpy.arange(12.0).reshape(3, 4)[:, ::-1]
with config_context(array_api_dispatch=True):
    xp, _, device = get_namespace_and_device(torch.asarray([1.0]))
    result = move_to(a, xp=xp, device=device)
    assert_allclose(result.cpu().numpy(), a)
"""
    # This must run in a subprocess because old PyTorch versions abort the
    # Python process before a Python exception can be raised.
    assert_run_python_script_without_output(code)


@pytest.mark.parametrize("array_api", ["numpy", "array_api_strict"])
def test_asarray_with_order(array_api):
    """Test _asarray_with_order passes along order for NumPy arrays."""
    xp = pytest.importorskip(array_api)

    X = xp.asarray([1.2, 3.4, 5.1])
    X_new = _asarray_with_order(X, order="F", xp=xp)

    X_new_np = numpy.asarray(X_new)
    assert X_new_np.flags["F_CONTIGUOUS"]


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize(
    "weights, axis, normalize, expected",
    [
        # normalize = True
        (None, None, True, 3.5),
        (None, 0, True, [2.5, 3.5, 4.5]),
        (None, 1, True, [2, 5]),
        ([True, False], 0, True, [1, 2, 3]),  # boolean weights
        ([True, True, False], 1, True, [1.5, 4.5]),  # boolean weights
        ([0.4, 0.1], 0, True, [1.6, 2.6, 3.6]),
        ([0.4, 0.2, 0.2], 1, True, [1.75, 4.75]),
        ([1, 2], 0, True, [3, 4, 5]),
        ([1, 1, 2], 1, True, [2.25, 5.25]),
        ([[1, 2, 3], [1, 2, 3]], 0, True, [2.5, 3.5, 4.5]),
        ([[1, 2, 1], [2, 2, 2]], 1, True, [2, 5]),
        # normalize = False
        (None, None, False, 21),
        (None, 0, False, [5, 7, 9]),
        (None, 1, False, [6, 15]),
        ([True, False], 0, False, [1, 2, 3]),  # boolean weights
        ([True, True, False], 1, False, [3, 9]),  # boolean weights
        ([0.4, 0.1], 0, False, [0.8, 1.3, 1.8]),
        ([0.4, 0.2, 0.2], 1, False, [1.4, 3.8]),
        ([1, 2], 0, False, [9, 12, 15]),
        ([1, 1, 2], 1, False, [9, 21]),
        ([[1, 2, 3], [1, 2, 3]], 0, False, [5, 14, 27]),
        ([[1, 2, 1], [2, 2, 2]], 1, False, [8, 30]),
    ],
)
def test_average(
    array_namespace, device_name, dtype_name, weights, axis, normalize, expected
):
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    array_in = numpy.asarray([[1, 2, 3], [4, 5, 6]], dtype=dtype_name)
    array_in = xp.asarray(array_in, device=device)
    if weights is not None:
        weights = numpy.asarray(weights, dtype=dtype_name)
        weights = xp.asarray(weights, device=device)

    with config_context(array_api_dispatch=True):
        result = _average(array_in, axis=axis, weights=weights, normalize=normalize)

        if np_version < parse_version("2.0.0") or np_version >= parse_version("2.1.0"):
            # NumPy 2.0 has a problem with the device attribute of scalar arrays:
            # https://github.com/numpy/numpy/issues/26850
            assert array_device(array_in) == array_device(result)

    result = move_to(result, xp=numpy, device="cpu")
    assert_allclose(result, expected, atol=_atol_for_type(dtype_name))


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=False),
)
def test_average_raises_with_wrong_dtype(array_namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)

    array_in = numpy.asarray([2, 0], dtype=dtype_name) + 1j * numpy.asarray(
        [4, 3], dtype=dtype_name
    )
    complex_type_name = array_in.dtype.name
    if not hasattr(xp, complex_type_name):
        # This is the case for cupy as of March 2024 for instance.
        pytest.skip(f"{array_namespace} does not support {complex_type_name}")

    array_in = xp.asarray(array_in, device=device)

    err_msg = "Complex floating point values are not supported by average."
    with (
        config_context(array_api_dispatch=True),
        pytest.raises(NotImplementedError, match=err_msg),
    ):
        _average(array_in)


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=True),
)
@pytest.mark.parametrize(
    "axis, weights, error, error_msg",
    (
        (
            None,
            [1, 2],
            TypeError,
            "Axis must be specified",
        ),
        (
            0,
            [[1, 2]],
            # NumPy 2 raises ValueError, NumPy 1 raises TypeError
            (ValueError, TypeError),
            "weights",  # the message is different for NumPy 1 and 2...
        ),
        (
            0,
            [1, 2, 3, 4],
            ValueError,
            "weights",
        ),
        (0, [-1, 1], ZeroDivisionError, "Weights sum to zero, can't be normalized"),
    ),
)
def test_average_raises_with_invalid_parameters(
    array_namespace, device_name, dtype_name, axis, weights, error, error_msg
):
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)

    array_in = numpy.asarray([[1, 2, 3], [4, 5, 6]], dtype=dtype_name)
    array_in = xp.asarray(array_in, device=device)

    weights = numpy.asarray(weights, dtype=dtype_name)
    weights = xp.asarray(weights, device=device)

    with config_context(array_api_dispatch=True), pytest.raises(error, match=error_msg):
        _average(array_in, axis=axis, weights=weights)


def test_device_none_if_no_input():
    assert array_device() is None

    assert array_device(None, "name") is None


@skip_if_array_api_compat_not_configured
def test_device_inspection():
    class Device:
        def __init__(self, name):
            self.name = name

        def __eq__(self, device):
            return self.name == device.name

        def __hash__(self):
            raise TypeError("Device object is not hashable")

        def __str__(self):
            return self.name

    class Array:
        def __init__(self, device_name):
            self.device = Device(device_name)

    # Sanity check: ensure our Device mock class is non hashable, to
    # accurately account for non-hashable device objects in some array
    # libraries, because of which the `device` inspection function shouldn't
    # make use of hash lookup tables (in particular, not use `set`)
    with pytest.raises(TypeError):
        hash(Array("device").device)

    # If array API dispatch is disabled the device should be ignored. Erroring
    # early for different devices would prevent the np.asarray conversion to
    # happen. For example, `r2_score(np.ones(5), torch.ones(5))` should work
    # fine with array API disabled.
    assert array_device(Array("cpu"), Array("mygpu")) is None

    # Test that ValueError is raised if on different devices and array API dispatch is
    # enabled.
    err_msg = "Input arrays use different devices: cpu, mygpu"
    with config_context(array_api_dispatch=True):
        with pytest.raises(ValueError, match=err_msg):
            array_device(Array("cpu"), Array("mygpu"))

        # Test expected value is returned otherwise
        array1 = Array("device")
        array2 = Array("device")

        assert array1.device == array_device(array1)
        assert array1.device == array_device(array1, array2)
        assert array1.device == array_device(array1, array1, array2)


def test_assert_same_namespace_and_device():
    xp, cpu = _array_api_for_tests("array_api_strict", "CPU_DEVICE")
    _, device1 = _array_api_for_tests("array_api_strict", "device1")
    X_np = numpy.asarray([1.0, 2.0])
    X_xp = xp.asarray(X_np, device=cpu)

    assert_same_namespace_and_device(X_xp, X_xp)

    # Name taken from the caller's local variable
    msg = "`X_np` is in the wrong namespace, expected: array_api_strict, got: numpy"
    with pytest.raises(AssertionError, match=msg):
        assert_same_namespace_and_device(X_np, X_xp)

    X_device1 = xp.asarray(X_np, device=device1)
    msg = "`my_name` is in the wrong device, expected:"
    with pytest.raises(AssertionError, match=msg):
        assert_same_namespace_and_device(X_device1, X_xp, name="my_name")


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_ravel(namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)

    array = [[1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]]
    array_xp = xp.asarray(array, device=device)
    with config_context(array_api_dispatch=True):
        result = _ravel(array_xp)

    result = move_to(result, xp=numpy, device="cpu")
    expected = numpy.ravel(array, order="C")

    assert_allclose(expected, result)

    if _is_numpy_namespace(xp):
        assert numpy.asarray(result).flags["C_CONTIGUOUS"]


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("library", ["cupy", "torch"])
def test_convert_to_numpy_gpu(library):  # pragma: nocover
    """Check convert_to_numpy for GPU backed libraries."""
    xp = pytest.importorskip(library)

    if library == "torch":
        if not xp.backends.cuda.is_built():
            pytest.skip("test requires cuda")
        X_gpu = xp.asarray([1.0, 2.0, 3.0], device="cuda")
    else:
        X_gpu = xp.asarray([1.0, 2.0, 3.0])

    X_cpu = _convert_to_numpy(X_gpu, xp=xp)
    expected_output = numpy.asarray([1.0, 2.0, 3.0])
    assert_allclose(X_cpu, expected_output)


def test_convert_to_numpy_cpu():
    """Check convert_to_numpy for PyTorch CPU arrays."""
    torch = pytest.importorskip("torch")
    X_torch = torch.asarray([1.0, 2.0, 3.0], device="cpu")

    X_cpu = _convert_to_numpy(X_torch, xp=torch)
    expected_output = numpy.asarray([1.0, 2.0, 3.0])
    assert_allclose(X_cpu, expected_output)


class SimpleEstimator(BaseEstimator):
    def fit(self, X, y=None):
        self.X_ = X
        self.X_dict_ = {"X": X}
        self.X_list_ = [X]
        self.n_features_ = X.shape[0]
        return self

    def predict(self, X):
        check_same_namespace(X, self, attribute="X_", method="predict")
        return X

    def sparsify(self):
        self.X_ = sp.csr_matrix(self.X_)


class SimpleEstimatorCustomLogic(BaseEstimator):
    def fit(self, X, y=None):
        self.X_ = X
        self.X_dict_ = {"X": X}
        self.n_features_ = X.shape[0]
        return self

    def predict(self, X):
        check_same_namespace(X, self, attribute="X_", method="predict")
        return X

    def __sklearn_array_api_convert__(self, converter):
        self.X_ = converter(self.X_)
        self.X_dict_ = {k: converter(v) for k, v in self.X_dict_.items()}
        # XXX Do we need this? What else could the custom logic do that wouldn't work
        # with the default logic?
        self.converted_ = True
        return self


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "array_namespace, converter",
    [
        ("torch", lambda array: array.cpu().numpy()),
        ("array_api_strict", lambda array: numpy.asarray(array)),
        ("cupy", lambda array: array.get()),
    ],
)
def test_convert_estimator_to_ndarray(array_namespace, converter):
    """Convert estimator attributes to ndarray."""
    xp = pytest.importorskip(array_namespace)

    X = xp.asarray([[1.3, 4.5]])
    with config_context(array_api_dispatch=True):
        est = SimpleEstimator().fit(X)
        est.predict(X)

        new_est = _estimator_with_converted_arrays(est, converter)
        assert isinstance(new_est.X_, numpy.ndarray)
        new_est = move_estimator_to(est, numpy, device="cpu")
        assert isinstance(new_est.X_, numpy.ndarray)


@skip_if_array_api_compat_not_configured
def test_convert_estimator_with_custom_logic():
    xp = pytest.importorskip("array_api_strict")

    X_np = numpy.asarray([[1.3, 4.5]])
    est = SimpleEstimator().fit(X_np)

    new_est = _estimator_with_converted_arrays(est, lambda array: xp.asarray(array))
    assert hasattr(new_est.X_, "__array_namespace__")
    with config_context(array_api_dispatch=True):
        new_est = move_estimator_to(est, xp, device=None)

        assert get_namespace(new_est.X_)[0] == xp
        assert get_namespace(new_est.X_dict_["X"])[0] == xp
        assert get_namespace(new_est.X_list_[0])[0] == xp


@skip_if_array_api_compat_not_configured
def test_custom_conversion_estimator_to_array_api_strict():
    xp = pytest.importorskip("array_api_strict")

    X_np = numpy.asarray([[1.3, 4.5]])
    est = SimpleEstimatorCustomLogic().fit(X_np)

    with config_context(array_api_dispatch=True):
        new_est = move_estimator_to(est, xp, device=None)

        new_est.predict(xp.asarray([[1.3, 4.5]]))

        assert get_namespace(new_est.X_)[0] == xp
        assert get_namespace(new_est.X_dict_["X"])[0] == xp
        assert new_est.converted_


@skip_if_array_api_compat_not_configured
def test_convert_estimator_to_array_api_strict():
    xp = pytest.importorskip("array_api_strict")

    X_np = numpy.asarray([[1.3, 4.5]])
    est = SimpleEstimator().fit(X_np)

    with config_context(array_api_dispatch=True):
        new_est = move_estimator_to(est, xp, device=None)

        assert get_namespace(new_est.X_)[0] == xp
        assert get_namespace(new_est.X_dict_["X"])[0] == xp


@skip_if_array_api_compat_not_configured
def test_check_fitted_attribute():
    xp = pytest.importorskip("array_api_strict")

    with config_context(array_api_dispatch=True):
        est = SimpleEstimator().fit(xp.asarray([[1.3, 4.5]]))

        with pytest.raises(ValueError, match=".*must use the same namespace"):
            est.predict(numpy.asarray([0]))


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("X", [[[1.3, 4.5]], sp.csr_array([[1.3, 4.5]])])
def test_check_fitted_attribute_with_non_array_input(X):
    """Check validation of non-array input against fitted attribute ``X_``.

    ``SimpleEstimator.predict`` calls ``check_same_namespace`` with
    ``attribute="X_"`` to compare the input with the fitted data.
    """
    xp = pytest.importorskip("array_api_strict")

    with config_context(array_api_dispatch=True):
        est = SimpleEstimator().fit(numpy.asarray([[1.3, 4.5]]))
        # shouldn't raise:
        est.predict(X)

        est.sparsify()
        # shouldn't raise either:
        est.predict(X)
        est.predict(numpy.asarray([[1.3, 4.5]]))

        est = SimpleEstimator().fit(xp.asarray([[1.3, 4.5]]))
        with pytest.raises(ValueError, match="Array namespace.*not compatible"):
            est.predict(X)


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_indexing_dtype(namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)

    if _IS_32BIT:
        assert indexing_dtype(xp) == xp.int32
    else:
        assert indexing_dtype(xp) == xp.int64


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_max_precision_float_dtype(namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(namespace, device_name)
    try:
        xp.asarray([0.0], dtype=xp.float64, device=device)
        expected_dtype = xp.float64
    except Exception:
        # Some devices, such as MPS devices, PyTorch XPU devices and some Intel
        # GPUs with dpnp, do not support float64.
        expected_dtype = xp.float32

    assert _max_precision_float_dtype(xp, device) == expected_dtype


@pytest.mark.skipif(
    os.environ.get("SCIPY_ARRAY_API") != "1", reason="SCIPY_ARRAY_API not set to 1."
)
def test_get_namespace_and_device():
    # Use torch as a library with custom Device objects:
    torch = pytest.importorskip("torch")

    from sklearn.externals.array_api_compat import torch as torch_compat

    some_torch_tensor = torch.arange(3, device="cpu")
    some_numpy_array = numpy.arange(3)

    # When dispatch is disabled, get_namespace_and_device should return the
    # default NumPy wrapper namespace and "cpu" device. Our code will handle such
    # inputs via the usual __array__ interface without attempting to dispatch
    # via the array API.
    namespace, is_array_api, device = get_namespace_and_device(some_torch_tensor)
    assert namespace is get_namespace(some_numpy_array)[0]
    assert not is_array_api
    assert device is None

    # Otherwise, expose the torch namespace and device via array API compat
    # wrapper.
    with config_context(array_api_dispatch=True):
        namespace, is_array_api, device = get_namespace_and_device(some_torch_tensor)
        assert namespace is torch_compat
        assert is_array_api
        assert device == some_torch_tensor.device


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize("csr_container", CSR_CONTAINERS)
@pytest.mark.parametrize("axis", [0, 1, None, -1, -2])
@pytest.mark.parametrize("sample_weight_type", [None, "int", "float"])
def test_count_nonzero(
    array_namespace,
    device_name,
    dtype_name,
    csr_container,
    axis,
    sample_weight_type,
):
    from sklearn.utils.sparsefuncs import count_nonzero as sparse_count_nonzero

    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    array = numpy.array([[0, 3, 0], [2, -1, 0], [0, 0, 0], [9, 8, 7], [4, 0, 5]])
    if sample_weight_type == "int":
        sample_weight = numpy.asarray([1, 2, 2, 3, 1])
    elif sample_weight_type == "float":
        sample_weight = numpy.asarray([0.5, 1.5, 0.8, 3.2, 2.4], dtype=dtype_name)
    else:
        sample_weight = None
    with config_context(array_api_dispatch=False):
        expected = sparse_count_nonzero(
            csr_container(array), axis=axis, sample_weight=sample_weight
        )
    array_xp = xp.asarray(array, device=device)

    with config_context(array_api_dispatch=True):
        result = _count_nonzero(
            array_xp, axis=axis, sample_weight=sample_weight, xp=xp, device=device
        )

    assert_allclose(move_to(result, xp=numpy, device="cpu"), expected)

    if np_version < parse_version("2.0.0") or np_version >= parse_version("2.1.0"):
        # NumPy 2.0 has a problem with the device attribute of scalar arrays:
        # https://github.com/numpy/numpy/issues/26850
        assert array_device(array_xp) == array_device(result)


@pytest.mark.parametrize(
    "array, value, match",
    [
        (numpy.array([1, 2, 3]), 1, "`array` should be 2D"),
        (numpy.array([[1, 2], [3, 4]]), numpy.array([1, 2, 3]), "`value` needs to be"),
        (numpy.array([[1, 2], [3, 4]]), [1, 2, 3], "`value` needs to be"),
        (
            numpy.array([[1, 2], [3, 4]]),
            numpy.array([[1, 2], [3, 4]]),
            "`value` needs to be a",
        ),
    ],
)
def test_validate_diagonal_args(array, value, match):
    """Check `_validate_diagonal_args` raises the correct errors."""
    xp, _ = _array_api_for_tests("numpy", device_name=None)
    with pytest.raises(ValueError, match=match):
        _validate_diagonal_args(array, value, xp)


@pytest.mark.parametrize("function", ["fill", "add"])
@pytest.mark.parametrize("c_contiguity", [True, False])
def test_fill_and_add_to_diagonal(c_contiguity, function):
    """Check `_fill/add_to_diagonal` behaviour correct with numpy arrays."""
    xp, _ = _array_api_for_tests("numpy", device_name=None)
    if c_contiguity:
        array = numpy.zeros((3, 4))
    else:
        array = numpy.zeros((3, 4)).T
    assert array.flags["C_CONTIGUOUS"] == c_contiguity

    if function == "fill":
        func = _fill_diagonal
    else:
        func = _add_to_diagonal

    func(array, 1, xp)
    assert_allclose(array.diagonal(), numpy.ones((3,)))

    func(array, [0, 1, 2], xp)
    if function == "fill":
        expected_diag = numpy.arange(3)
    else:
        expected_diag = numpy.ones((3,)) + numpy.arange(3)
    assert_allclose(array.diagonal(), expected_diag)

    fill_array = numpy.array([11, 12, 13])
    func(array, fill_array, xp)
    if function == "fill":
        expected_diag = fill_array
    else:
        expected_diag = fill_array + numpy.arange(3) + numpy.ones((3,))
    assert_allclose(array.diagonal(), expected_diag)


@pytest.mark.parametrize("array", ["standard", "transposed", "non-contiguous"])
@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_fill_diagonal(array, array_namespace, device_name, dtype_name):
    """Check array API `_fill_diagonal` consistent with `numpy._fill_diagonal`."""
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    array_np = numpy.zeros((4, 5), dtype=dtype_name)

    if array == "transposed":
        array_xp = xp.asarray(array_np.copy(), device=device).T
        array_np = array_np.T
    elif array == "non-contiguous":
        array_xp = xp.asarray(array_np.copy(), device=device)[::2, ::2]
        array_np = array_np[::2, ::2]
    else:
        array_xp = xp.asarray(array_np.copy(), device=device)

    numpy.fill_diagonal(array_np, val=1)
    with config_context(array_api_dispatch=True):
        _fill_diagonal(array_xp, value=1, xp=xp)

    assert_array_equal(move_to(array_xp, xp=numpy, device="cpu"), array_np)


@pytest.mark.parametrize("array", ["standard", "transposed", "non-contiguous"])
@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_add_to_diagonal(array, array_namespace, device_name, dtype_name):
    """Check `_add_to_diagonal` consistent between array API xp and numpy namespace."""
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    np_xp, _ = _array_api_for_tests("numpy", device_name=None)

    array_np = numpy.arange(20, dtype=dtype_name).reshape(4, 5)

    if array == "transposed":
        array_xp = xp.asarray(array_np.copy(), device=device).T
        array_np = array_np.T
    elif array == "non-contiguous":
        array_xp = xp.asarray(array_np.copy(), device=device)[::2, ::2]
        array_np = array_np[::2, ::2]
    else:
        array_xp = xp.asarray(array_np.copy(), device=device)

    for add_val in [
        1,  # scalar
        list(range(1, min(array_np.shape) + 1)),  # array-like
    ]:
        with config_context(array_api_dispatch=False):
            _add_to_diagonal(array_np, value=add_val, xp=np_xp)
        with config_context(array_api_dispatch=True):
            _add_to_diagonal(array_xp, value=add_val, xp=xp)

        assert_array_equal(move_to(array_xp, xp=numpy, device="cpu"), array_np)


@pytest.mark.parametrize("csr_container", CSR_CONTAINERS)
@pytest.mark.parametrize("dispatch", [True, False])
def test_sparse_device(csr_container, dispatch):
    np_arr = numpy.array([1])
    # For numpy < 2, the device attribute is not available on numpy arrays
    expected_numpy_array_device = getattr(np_arr, "device", None) if dispatch else None
    a, b = csr_container(numpy.array([[1]])), csr_container(numpy.array([[2]]))
    if dispatch and os.environ.get("SCIPY_ARRAY_API") is None:
        raise SkipTest("SCIPY_ARRAY_API is not set: not checking array_api input")
    with config_context(array_api_dispatch=dispatch):
        assert array_device(a, b) is None
        assert array_device(a, np_arr) == expected_numpy_array_device
        assert get_namespace_and_device(a, b)[2] is None
        assert get_namespace_and_device(a, np_arr)[2] == expected_numpy_array_device


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize("axis", [None, 0, 1])
def test_median(namespace, device_name, dtype_name, axis):
    # Note: depending on the value of `axis`, this test will compare median
    # computations on arrays of even (4) or odd (5) numbers of elements, hence
    # will test for median computation with and without interpolation to check
    # that array API namespaces yield consistent results even when the median is
    # not mathematically uniquely defined.
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    rng = numpy.random.RandomState(0)

    X_np = rng.uniform(low=0.0, high=1.0, size=(5, 4)).astype(dtype_name)
    result_np = numpy.median(X_np, axis=axis)

    X_xp = xp.asarray(X_np, device=device)
    with config_context(array_api_dispatch=True):
        result_xp = _median(X_xp, axis=axis)

        if xp.__name__ != "array_api_strict":
            # We convert array-api-strict arrays to numpy arrays as `median` is not
            # part of the Array API spec
            assert get_namespace(result_xp)[0] == xp
            assert result_xp.device == X_xp.device
    assert_allclose(result_np, move_to(result_xp, xp=numpy, device="cpu"))


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_expit_logit(namespace, device_name, dtype_name):
    rtol = 1e-6 if "float32" in str(dtype_name) else 1e-12
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)

    with config_context(array_api_dispatch=True):
        x_np = numpy.linspace(-20, 20, 1000).astype(dtype_name)
        x_xp = xp.asarray(x_np, device=device)
        assert_allclose(
            move_to(_expit(x_xp), xp=numpy, device="cpu"),
            expit(x_np),
            rtol=rtol,
        )

        x_np = numpy.linspace(0, 1, 1000).astype(dtype_name)
        x_xp = xp.asarray(x_np, device=device)
        assert_allclose(
            move_to(_logit(x_xp), xp=numpy, device="cpu"),
            logit(x_np),
            rtol=rtol,
        )


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize("axis", [0, 1, None])
def test_logsumexp_like_scipy_logsumexp(array_namespace, device_name, dtype_name, axis):
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    array_np = numpy.asarray(
        [
            [0, 3, 1000],
            [2, -1, 1000],
            [-10, 0, 0],
            [-50, 8, -numpy.inf],
            [4, 0, 5],
        ],
        dtype=dtype_name,
    )
    array_xp = xp.asarray(array_np, device=device)

    res_np = scipy.special.logsumexp(array_np, axis=axis)

    rtol = 1e-6 if "float32" in str(dtype_name) else 1e-12

    # if torch on CPU or array api strict on default device
    # check that _logsumexp works when array API dispatch is disabled
    if (array_namespace == "torch" and device_name == "cpu") or (
        array_namespace == "array_api_strict" and "CPU" in str(device_name)
    ):
        assert_allclose(_logsumexp(array_xp, axis=axis), res_np, rtol=rtol)

    with config_context(array_api_dispatch=True):
        res_xp = _logsumexp(array_xp, axis=axis)
        res_xp = move_to(res_xp, xp=numpy, device="cpu")
        assert_allclose(res_np, res_xp, rtol=rtol)

    # Test with NaNs and +np.inf
    array_np_2 = numpy.asarray(
        [
            [0, numpy.nan, 1000],
            [2, -1, 1000],
            [numpy.inf, 0, 0],
            [-50, 8, -numpy.inf],
            [4, 0, 5],
        ],
        dtype=dtype_name,
    )
    array_xp_2 = xp.asarray(array_np_2, device=device)

    res_np_2 = scipy.special.logsumexp(array_np_2, axis=axis)

    with config_context(array_api_dispatch=True):
        res_xp_2 = _logsumexp(array_xp_2, axis=axis)
        res_xp_2 = move_to(res_xp_2, xp=numpy, device="cpu")
        assert_allclose(res_np_2, res_xp_2, rtol=rtol)


@pytest.mark.parametrize("axis", [0, 1, None])
def test_logsumexp_integer_array_api_on_float32_only_device(axis):
    xp, device = _array_api_for_tests("torch", device_name="mps", dtype_name="float32")

    # TODO: replace this torch/MPS-specific coverage by array-api-strict once
    # https://github.com/data-apis/array-api-strict/pull/206 is released.
    array_np = numpy.asarray(
        [[0, 3, 1000], [2, -1, 1000], [-10, 0, 0]], dtype=numpy.int64
    )
    array_xp = xp.asarray(array_np, device=device)

    with config_context(array_api_dispatch=True):
        res_xp = _logsumexp(array_xp, axis=axis)

    assert res_xp.dtype == xp.float32
    assert_allclose(
        move_to(res_xp, xp=numpy, device="cpu"),
        scipy.special.logsumexp(array_np, axis=axis),
        rtol=1e-6,
    )


@pytest.mark.parametrize(
    ("namespace", "device", "expected_types"),
    [
        ("numpy", None, ("float64", "float32", "float16")),
        ("array_api_strict", None, ("float64", "float32")),
        ("torch", "cpu", ("float64", "float32", "float16")),
        ("torch", "cuda", ("float64", "float32", "float16")),
        ("torch", "mps", ("float32", "float16")),
    ],
)
def test_supported_float_types(namespace, device, expected_types):
    xp, device = _array_api_for_tests(namespace, device_name=device)
    float_types = supported_float_dtypes(xp, device=device)
    expected = tuple(getattr(xp, dtype_name) for dtype_name in expected_types)
    assert float_types == expected


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_matching_numpy_dtype(namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    X_np = numpy.arange(1000).astype(dtype_name)
    X_xp = xp.asarray(X_np, device=device)
    with config_context(array_api_dispatch=True):
        ret_dtype = _matching_numpy_dtype(X_xp, xp=xp)
    assert ret_dtype == X_np.dtype


@pytest.mark.parametrize(
    "x, xp, fp, left, right",
    [
        (1, [0, 2, 4], [1, -1, 1], None, None),
        # test numpy.inf in fp
        ([1, 2, 2.5, 3, 4], [1, 2, 3, 4], [1, 2, numpy.inf, 4], None, None),
        # test numpy.nan in fp
        ([1, 2, 2.5, 3, 4], [1, 2, 3, 4], [1, 2, numpy.nan, 4], None, None),
        # test numpy.nan interpolation point
        (numpy.nan, [0, 0.25, 0.5, 0.75, 1], [0, 0.25, 0.5, 0.75, 1], None, None),
        (
            [i / 49 for i in range(50)],
            [i / 4 for i in range(5)],
            [i / 4 for i in range(5)],
            None,
            None,
        ),
        # test nans in `xp` propagates to output
        (0.5, [numpy.nan, 1], [0, 10], None, None),
        # test left
        (
            [-1, 0, 7, 8],
            [i for i in range(7)],
            [1 for _ in range(7)],
            0,
            None,
        ),
        # test right
        (
            [-1, 0, 7, 8],
            [i for i in range(7)],
            [1 for _ in range(7)],
            None,
            2,
        ),
        # test left and right
        (
            [-1, 0, 4, 5],
            [i for i in range(5)],
            [1 for _ in range(5)],
            0,
            2,
        ),
    ],
)
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_interp(x, xp, fp, left, right, namespace, device_name, dtype_name):
    xp_actual, device = _array_api_for_tests(namespace, device_name, dtype_name)

    with config_context(array_api_dispatch=True):
        dtype = getattr(xp_actual, dtype_name) if dtype_name else None
        xp_xp = xp_actual.asarray(xp, dtype=dtype, device=device)
        fp_xp = xp_actual.asarray(fp, dtype=dtype, device=device)
        actual = _interp(x, xp_xp, fp_xp, left, right)
        actual = move_to(actual, xp=numpy, device="cpu")

    desired = numpy.interp(x, xp, fp, left, right)

    if dtype_name:
        desired = desired.astype(dtype_name)

    assert_allclose(actual, desired, atol=_atol_for_type(dtype_name))


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_interp_empty_x(namespace, device_name, dtype_name):
    # See https://github.com/numpy/numpy/issues/30316
    xp_actual, device = _array_api_for_tests(namespace, device_name)

    with config_context(array_api_dispatch=True):
        dtype = getattr(xp_actual, dtype_name) if dtype_name else None
        atol = _atol_for_type(dtype_name)

        xp1 = xp_actual.asarray([], dtype=dtype, device=device)
        fp1 = xp_actual.asarray([], dtype=dtype, device=device)

        actual1 = _interp([], xp1, fp1)
        actual1 = move_to(actual1, xp=numpy, device="cpu")
        desired1 = numpy.asarray([], dtype=dtype_name)

        assert_allclose(actual1, desired1, atol=atol)


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_interp_raises(namespace, device_name, dtype_name):
    xp_actual, device = _array_api_for_tests(namespace, device_name, dtype_name)

    with config_context(array_api_dispatch=True):
        dtype = getattr(xp_actual, dtype_name) if dtype_name else None
        empty = xp_actual.asarray([], dtype=dtype, device=device)
        arr_1 = xp_actual.asarray([1, 2, 3], dtype=dtype, device=device)

        # `fp` or `xp` is empty
        msg = "array of sample points is empty"
        with pytest.raises(ValueError, match=msg):
            _interp(0, empty, empty)

        # `fp` and `xp` are not of the same length
        arr_2 = xp_actual.asarray([4, 5], dtype=dtype, device=device)
        msg = "fp and xp are not of the same length"
        with pytest.raises(ValueError, match=msg):
            _interp(0, arr_1, empty)
        with pytest.raises(ValueError, match=msg):
            _interp(0, empty, arr_1)
        with pytest.raises(ValueError, match=msg):
            _interp(0, arr_1, arr_2)
        with pytest.raises(ValueError, match=msg):
            _interp(0, arr_2, arr_1)

        # should run successfully when `x` is empty
        _interp(empty, empty, empty)
        _interp(empty, arr_1, arr_1)


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_interp_raises_with_complex(namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    arr_real_np = numpy.asarray([1, 2], dtype=dtype_name)
    arr_complex_np = numpy.asarray([2, 0], dtype=dtype_name) + 1j * numpy.asarray(
        [4, 3], dtype=dtype_name
    )
    complex_type_name = arr_complex_np.dtype.name
    complex_np = numpy.asarray([7 + 8j], dtype=complex_type_name)

    with config_context(array_api_dispatch=True):
        if not hasattr(xp, complex_type_name):
            # This is the case for cupy as of March 2024 for instance.
            pytest.skip(f"{namespace} does not support {complex_type_name}")

        complex_xp = xp.asarray(complex_np, device=device)
        arr_complex_xp, arr_real_xp = move_to(
            arr_complex_np, arr_real_np, xp=xp, device=device
        )

        msg = "Complex floating-point values are not supported by interp."
        with pytest.raises(NotImplementedError, match=msg):
            _interp(0.7, arr_real_xp, arr_complex_xp)
        with pytest.raises(NotImplementedError, match=msg):
            _interp(0.7, arr_complex_xp, arr_real_xp)
        with pytest.raises(NotImplementedError, match=msg):
            _interp(complex_xp, arr_real_xp, arr_real_xp)


@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_swapaxes(namespace, device_name, dtype_name):
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    X_np = numpy.arange(10).reshape(5, 2).astype(dtype_name)
    X_xp = xp.asarray(X_np, device=device)
    result_np = numpy.swapaxes(X_np, 0, 1)
    with config_context(array_api_dispatch=True):
        result_xp = _swapaxes(X_xp, 0, 1)
    assert_array_equal(move_to(result_xp, xp=numpy, device="cpu"), result_np)


@pytest.fixture
def opt_in_numpy_attrs(monkeypatch):
    """Opt the estimators used below into the temporary rollout allow-list.

    These tests exercise `_fitted_attrs_as_numpy` itself, which is independent of
    which estimators the rollout has reached so far.

    TODO(#34604): delete together with `_NUMPY_FITTED_ATTRS`.
    """
    monkeypatch.setattr(
        _array_api,
        "_NUMPY_FITTED_ATTRS",
        _array_api._NUMPY_FITTED_ATTRS | {"MixedAttributesEstimator", "GridSearchCV"},
    )


class MixedAttributesEstimator(BaseEstimator):
    """Estimator whose fitted attributes cover every branch of the array walk."""

    def __init__(self, weights=None, init=None):
        self.weights = weights
        self.init = init

    def fit(self, X, y=None):
        self.array_ = X
        self.dict_ = {"X": X}
        self.list_ = [X]
        self.nested_ = SimpleEstimator().fit(X)
        self.sparse_ = sp.csr_array(numpy.asarray([[1.0, 0.0]]))
        self.none_ = None
        self.int_ = 3
        self.str_ = "auto"
        return self


@pytest.mark.parametrize(
    "array, description",
    [
        (numpy.ma.masked_array([1.0, 2.0], mask=[True, False]), "masked array"),
        (numpy.float64(3.0), "numpy scalar"),
        (numpy.rec.array([(1, 2.0)], dtype=[("a", "i4"), ("b", "f8")]), "recarray"),
    ],
)
def test_move_to_numpy_leaves_numpy_untouched(array, description):
    """NumPy inputs are returned as-is when the target namespace is NumPy.

    The general conversion path round trips through dlpack, which returns a plain
    ``ndarray`` and so would drop a mask or a record dtype, for example of
    ``GridSearchCV.cv_results_["param_*"]`` moved with ``move_estimator_to``.
    """
    assert move_to(array, xp=np_compat, device="cpu") is array
    assert move_to(array, xp=numpy, device=None) is array


@skip_if_array_api_compat_not_configured
def test_fitted_attrs_as_numpy_preserves_masked_cv_results(opt_in_numpy_attrs):
    """`cv_results_` holds masked arrays whose mask marks inapplicable params."""
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import GridSearchCV

    X = numpy.arange(20.0).reshape(10, 2)
    y = numpy.arange(10.0)
    search = GridSearchCV(Ridge(), {"alpha": [0.1, 1.0]}, cv=2).fit(X, y)

    with config_context(array_api_dispatch=True):
        _fitted_attrs_as_numpy(search)

    param_alpha = search.cv_results_["param_alpha"]
    assert isinstance(param_alpha, numpy.ma.MaskedArray)
    assert param_alpha.mask is not None


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=False),
)
def test_fitted_attrs_as_numpy(namespace, device_name, dtype_name, opt_in_numpy_attrs):
    """Arrays reachable from the estimator become NumPy, everything else is left."""
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    X_np = numpy.asarray([[1.3, 4.5]], dtype=dtype_name)

    with config_context(array_api_dispatch=True):
        est = MixedAttributesEstimator().fit(xp.asarray(X_np, device=device))
        _fitted_attrs_as_numpy(est)

    assert isinstance(est.array_, numpy.ndarray)
    assert isinstance(est.dict_["X"], numpy.ndarray)
    assert isinstance(est.list_[0], numpy.ndarray)
    assert_allclose(est.array_, X_np)

    assert sp.issparse(est.sparse_)
    assert est.none_ is None
    assert est.int_ == 3
    assert est.str_ == "auto"


@skip_if_array_api_compat_not_configured
def test_fitted_attrs_as_numpy_leaves_nested_estimators_alone(opt_in_numpy_attrs):
    """Nested estimators convert themselves when their own fit returns.

    Descending into them would re-walk every sub-estimator of an ensemble on top
    of the walks they already did, so the walk stops at the estimator boundary.
    """
    xp = pytest.importorskip("array_api_strict")
    X = xp.asarray([[1.3, 4.5]])

    with config_context(array_api_dispatch=True):
        est = MixedAttributesEstimator().fit(X)
        _fitted_attrs_as_numpy(est)

        assert isinstance(est.array_, numpy.ndarray)
        assert get_namespace(est.nested_.X_)[0] == xp


@skip_if_array_api_compat_not_configured
def test_fitted_attrs_as_numpy_leaves_params_alone(opt_in_numpy_attrs):
    """Constructor parameters are not fitted attributes, so they are not touched.

    The common checks that fit does not change parameters run without dispatch,
    where the conversion is skipped, so they cannot catch this.
    """
    xp = pytest.importorskip("array_api_strict")
    weights = {"a": 1.0}

    with config_context(array_api_dispatch=True):
        init = xp.asarray([1.0, 2.0])
        est = MixedAttributesEstimator(weights=weights, init=init)
        est.fit(xp.asarray([[1.3, 4.5]]))
        _fitted_attrs_as_numpy(est)

    assert est.weights is weights
    assert est.init is init
    assert isinstance(est.array_, numpy.ndarray)


@skip_if_array_api_compat_not_configured
def test_fitted_attrs_as_numpy_without_dispatch_is_a_no_op(opt_in_numpy_attrs):
    """Without dispatch every input is already NumPy, so the walk is skipped."""
    xp = pytest.importorskip("array_api_strict")

    with config_context(array_api_dispatch=True):
        est = MixedAttributesEstimator().fit(xp.asarray([[1.3, 4.5]]))

    _fitted_attrs_as_numpy(est)

    with config_context(array_api_dispatch=True):
        assert get_namespace(est.array_)[0] == xp


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=False),
)
def test_fitted_attrs_like(namespace, device_name, dtype_name):
    """Attributes are moved to the requested namespace on first read only."""
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    X_np = numpy.asarray([[1.3, 4.5]], dtype=dtype_name)
    est = MixedAttributesEstimator().fit(X_np)

    with config_context(array_api_dispatch=True):
        X = xp.asarray(X_np, device=device)
        # `device` is a name, `array_device` returns the namespace's device object.
        device_reference = array_device(X)
        fitted = _fitted_attrs_like(est, X, xp=xp, device=device)

        moved = fitted.array_
        assert get_namespace(moved)[0] == xp
        assert array_device(moved) == device_reference
        # The estimator itself is not touched, the view holds the moved copy.
        assert isinstance(est.array_, numpy.ndarray)
        # A second read of the same attribute does not pay for another transfer.
        assert fitted.array_ is moved

        # Containers are walked like `_fitted_attrs_as_numpy` walks them.
        assert get_namespace(fitted.list_[0])[0] == xp
        assert get_namespace(fitted.dict_["X"])[0] == xp
        # Nested estimators convert themselves, the view does not descend.
        assert fitted.nested_ is est.nested_

        assert fitted.none_ is None
        assert fitted.int_ == 3
        assert fitted.str_ == "auto"


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=False),
)
def test_fitted_attrs_like_follows_floating_dtype_of_X(
    namespace, device_name, dtype_name
):
    """Floating attributes are cast to the floating dtype of `X`.

    Fitting on NumPy gives float64 attributes, while GPU inputs are usually
    float32. Namespaces like PyTorch do not promote mixed float dtypes in
    operations such as `matmul`, so the attributes have to follow `X`.
    """
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    est = MixedAttributesEstimator().fit(numpy.asarray([[1.3, 4.5]]))
    est.labels_ = numpy.asarray([0, 1])

    with config_context(array_api_dispatch=True):
        X = xp.asarray([[1.3, 4.5]], dtype=getattr(xp, dtype_name), device=device)
        fitted = _fitted_attrs_like(est, X)

        assert fitted.array_.dtype == X.dtype
        assert fitted.list_[0].dtype == X.dtype
        assert xp.isdtype(fitted.labels_.dtype, "integral")


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("dtype", [numpy.float32, numpy.float64])
def test_fitted_attrs_like_keeps_dtype_for_numpy_X(dtype):
    """NumPy promotes mixed float dtypes, so the attributes keep their dtype.

    This keeps the output dtype of NumPy inputs the same with and without
    array API dispatch.
    """
    est = MixedAttributesEstimator().fit(numpy.asarray([[1.3, 4.5]]))
    X = numpy.asarray([[1.3, 4.5]], dtype=dtype)

    for dispatch in (False, True):
        with config_context(array_api_dispatch=dispatch):
            fitted = _fitted_attrs_like(est, X)
            assert fitted.array_.dtype == numpy.float64


def test_fitted_attrs_like_resolves_namespace_from_X():
    """`xp`/`device` are derived from `X` when the caller has not resolved them."""
    X_np = numpy.asarray([[1.3, 4.5]])
    est = MixedAttributesEstimator().fit(X_np)

    fitted = _fitted_attrs_like(est, X_np)
    assert fitted.array_ is est.array_


def test_fitted_attrs_like_is_read_only():
    X = numpy.asarray([[1.3, 4.5]])
    est = MixedAttributesEstimator().fit(X)
    fitted = _fitted_attrs_like(est, X, xp=np_compat, device="cpu")

    with pytest.raises(AttributeError, match="read-only"):
        fitted.array_ = numpy.asarray([1.0])

    with pytest.raises(AttributeError):
        fitted.does_not_exist_


def test_fitted_attrs_like_refuses_classes():
    """`classes_` is not read through the view, which would cast float labels.

    The error is not an `AttributeError`, so that `hasattr` and `getattr` with a
    default do not silently report `classes_` as missing.
    """
    X = numpy.asarray([[1.3, 4.5]])
    est = MixedAttributesEstimator().fit(X)
    est.classes_ = numpy.asarray([0.5, 1.5])
    fitted = _fitted_attrs_like(est, X)

    with pytest.raises(TypeError, match="_take_classes"):
        fitted.classes_
    with pytest.raises(TypeError, match="_take_classes"):
        hasattr(fitted, "classes_")


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=False),
)
def test_move_state(namespace, device_name, dtype_name):
    """Arrays, containers of arrays and scalars are moved; other values are kept."""
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)

    with config_context(array_api_dispatch=True):
        reference = xp.asarray([0.0], device=device)
        floats = numpy.asarray([1.0, 2.0])
        ints = numpy.asarray([1, 2])
        moved_floats, moved_ints, (container, scalar), python_int, none = _move_state(
            floats,
            ints,
            (floats, numpy.float64(3.0)),
            3,
            None,
            xp=xp,
            device=device,
        )

        for array in (moved_floats, moved_ints, container[0], scalar):
            assert get_namespace(array)[0] == xp
            assert array_device(array) == array_device(reference)
        # Without `dtype` the arrays keep their dtype, apart from the downcast of
        # float64 that `move_to` does on devices without float64.
        assert moved_floats.dtype == move_to(floats, xp=xp, device=device).dtype
        assert xp.isdtype(moved_ints.dtype, "integral")
        assert python_int == 3
        assert none is None


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(include_numpy_namespaces=False),
)
def test_move_state_dtype(namespace, device_name, dtype_name):
    """With `dtype`, real floating arrays are cast to it and other arrays are not."""
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    dtype = getattr(xp, dtype_name)

    with config_context(array_api_dispatch=True):
        floats, ints = _move_state(
            numpy.asarray([1.0, 2.0]),
            numpy.asarray([1, 2]),
            xp=xp,
            device=device,
            dtype=dtype,
        )

        assert floats.dtype == dtype
        assert xp.isdtype(ints.dtype, "integral")


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("dispatch", [False, True])
def test_move_state_ignores_dtype_for_numpy(dispatch):
    """NumPy promotes mixed float dtypes, so arrays moved to NumPy are not cast.

    This keeps the behaviour of NumPy inputs the same with and without array API
    dispatch, like `_fitted_attrs_like` does.
    """
    array = numpy.asarray([1.0, 2.0])

    with config_context(array_api_dispatch=dispatch):
        moved = _move_state(array, xp=np_compat, device="cpu", dtype=numpy.float32)

    assert moved is array


def test_move_state_single_value_and_no_op():
    """A single value is returned on its own, and nothing is copied when the
    arrays are already in the target namespace and device."""
    array = numpy.asarray([1.0, 2.0])

    moved = _move_state(array, xp=np_compat, device="cpu")

    assert moved is array


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize(
    "classes", [[3, 5, 7], [0.5, 1.5, 2.5], [True, False, True]], ids=str
)
def test_take_classes_numeric(namespace, device_name, dtype_name, classes):
    """Numeric labels follow the namespace and device of the indices."""
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    classes = numpy.asarray(classes)

    with config_context(array_api_dispatch=True):
        indices = xp.asarray([2, 0, 0], device=device)
        y_pred = _take_classes(classes, indices, xp=xp, device=device)

        assert get_namespace(y_pred)[0] == xp
        assert array_device(y_pred) == array_device(indices)
        assert_array_equal(_convert_to_numpy(y_pred, xp=xp), classes[[2, 0, 0]])


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize(
    "classes", [["a", "b"], numpy.asarray(["a", "b"], dtype=object)]
)
@pytest.mark.parametrize("n_samples", [0, 3])
def test_take_classes_strings(namespace, device_name, dtype_name, classes, n_samples):
    """Labels that the namespace of the indices cannot hold are returned as NumPy.

    The dtype of `classes` decides, so empty predictions work as well.
    """
    xp, device = _array_api_for_tests(namespace, device_name, dtype_name)
    classes = numpy.asarray(classes)

    with config_context(array_api_dispatch=True):
        indices = xp.asarray([1, 0, 1][:n_samples], dtype=xp.int64, device=device)
        y_pred = _take_classes(classes, indices, xp=xp, device=device)

    assert isinstance(y_pred, numpy.ndarray)
    assert_array_equal(y_pred, classes[[1, 0, 1][:n_samples]])


@skip_if_array_api_compat_not_configured
def test_take_classes_from_array_api_classes():
    """`classes` that already follow `y` work, for estimators not converted yet.

    TODO(#34604): delete once every estimator stores `classes_` as NumPy.
    """
    xp = pytest.importorskip("array_api_strict")

    with config_context(array_api_dispatch=True):
        classes = xp.asarray([3, 5])
        indices = xp.asarray([1, 0])
        y_pred = _take_classes(classes, indices, xp=xp, device=array_device(indices))

        assert get_namespace(y_pred)[0] == xp
        assert_array_equal(_convert_to_numpy(y_pred, xp=xp), [5, 3])


@pytest.mark.parametrize(
    "estimator, n_classes, scoring, target_dtype",
    [
        (Ridge(), None, ["r2", "neg_mean_absolute_error"], numpy.float32),
        (
            LinearDiscriminantAnalysis(),
            2,
            ["d2_brier_score", "d2_log_loss_score", "accuracy"],
            numpy.int32,
        ),
        (
            RidgeClassifier(),
            3,
            ["accuracy", "average_precision"],
            str,
        ),
    ],
    ids=["Ridge", "LinearDiscriminantAnalysis", "RidgeClassifier"],
)
@pytest.mark.parametrize("cv", [None, 3, 5])
@pytest.mark.parametrize(
    "namespace, device_name, dtype_name", yield_namespace_device_dtype_combinations()
)
def test_cross_validate_array_api_pipeline(
    estimator, n_classes, scoring, target_dtype, cv, namespace, device_name, dtype_name
):
    """Integration test for `cross_validate` with array API arrays.

    The goal of this test is to ensure that `cross_validate` works as expected
    when using array API compatible estimators and multiple scorers at once.

    It is a bit redundant with individual tests for array API compliance of
    estimators and scorers but the purpose is to check that array API
    compatibility is preserved when composing these building blocks together,
    in particular when only X is moved to the array API namespace via the
    pipeline usage pattern.
    """

    xp, device_ = _array_api_for_tests(namespace, device_name, dtype_name)
    if is_classifier(estimator):
        X_np, y_np = make_classification(
            n_samples=100,
            n_features=5,
            n_classes=n_classes,
            n_informative=3,
            random_state=42,
        )
    else:
        X_np, y_np = make_regression(
            n_samples=100, n_features=5, n_informative=3, random_state=42
        )

    X_np = X_np.astype(dtype_name)
    y_np = y_np.astype(target_dtype)
    X_xp = xp.asarray(X_np, device=device_)

    xp_pipeline = make_pipeline(
        FunctionTransformer(partial(xp.asarray, device=device_)),
        estimator,
    )

    cv_params = {
        "cv": cv,
        "return_estimator": True,
        "return_train_score": True,
        "error_score": "raise",
        "scoring": scoring,
    }

    cv_results_np = cross_validate(estimator, X_np, y_np, **cv_params)
    with config_context(array_api_dispatch=True):
        cv_results_xp = cross_validate(xp_pipeline, X_np, y_np, **cv_params)
        expected_device = array_device(X_xp)
        expected_dtype = X_xp.dtype

    for est_xp, est_np in zip(
        cv_results_xp["estimator"], cv_results_np["estimator"], strict=True
    ):
        # Ensure that the estimators returned can predict when fed with the
        # same kind of array API inputs they were trained on and that their
        # predictions are consistent with the NumPy baseline.
        with config_context(array_api_dispatch=False):
            preds_np = est_np.predict(X_np)
        with config_context(array_api_dispatch=True):
            if is_classifier(est_xp):
                preds_xp = est_xp.predict(X_np)
                # Classifier `predict` returns class labels. String labels
                # cannot be represented by array API namespaces, so they stay
                # as NumPy arrays on CPU (namespace/device of `y`, typically
                # unicode or object dtype). Integer class ids follow `X`
                # (same library and device).
                if target_dtype is str:
                    assert _is_numpy_namespace(get_namespace(preds_xp)[0])
                    assert array_device(preds_xp) == array_device(y_np)
                    assert preds_xp.dtype.kind in ("U", "S", "O")
                else:
                    assert (
                        get_namespace(preds_xp)[0].__name__
                        == get_namespace(X_xp)[0].__name__
                    )
                    assert array_device(preds_xp) == expected_device
                assert_array_equal(move_to(preds_xp, xp=numpy, device="cpu"), preds_np)

                if hasattr(est_xp, "predict_proba"):
                    proba_xp = est_xp.predict_proba(X_np)
                    assert array_device(proba_xp) == expected_device
                    assert proba_xp.dtype == expected_dtype

                raw_preds_xp = est_xp.decision_function(X_np)
                assert array_device(raw_preds_xp) == expected_device
                assert raw_preds_xp.dtype == expected_dtype
            else:
                # For regressors, also check that the prediction dtype is
                # preserved.
                preds_xp = est_xp.predict(X_np)
                assert preds_xp.dtype == expected_dtype
                assert array_device(preds_xp) == expected_device
                assert_allclose(
                    move_to(preds_xp, xp=numpy, device="cpu"),
                    preds_np,
                    rtol=1e-4 if dtype_name == "float32" else 1e-6,
                    atol=_atol_for_type(dtype_name),
                )

    for score_name in cv_params["scoring"]:
        for key in [f"test_{score_name}", f"train_{score_name}"]:
            assert_allclose(
                cv_results_xp[key],
                cv_results_np[key],
                rtol=1e-4 if dtype_name == "float32" else 1e-6,
                atol=_atol_for_type(dtype_name),
                err_msg=key,
            )
