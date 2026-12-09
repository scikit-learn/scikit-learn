"""Tools to support array_api."""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import inspect
import itertools
import math
import os
import sys
from collections import namedtuple
from functools import partial

import numpy
import scipy
import scipy.sparse as sp

from sklearn._config import config_context, get_config
from sklearn.externals import array_api_compat
from sklearn.externals import array_api_extra as xpx
from sklearn.externals.array_api_compat import numpy as np_compat
from sklearn.utils._dataframe import is_df_or_series
from sklearn.utils.fixes import parse_version

# TODO: complete __all__
__all__ = ["xpx"]  # we import xpx here just to re-export it, need this to appease ruff

_NUMPY_NAMESPACE_NAMES = {"numpy", "sklearn.externals.array_api_compat.numpy"}
REMOVE_TYPES_DEFAULT = (
    str,
    list,
    tuple,
)

NamespaceAndDevice = namedtuple("NamespaceAndDevice", ["xp", "device"])


def yield_namespaces(include_numpy_namespaces=True):
    """Yield supported namespace.

    This is meant to be used for testing purposes only.

    Parameters
    ----------
    include_numpy_namespaces : bool, default=True
        If True, also yield numpy namespaces.

    Returns
    -------
    array_namespace : str
        The name of the Array API namespace.
    """
    for array_namespace in [
        # The following is used to test the array_api_compat wrapper when
        # array_api_dispatch is enabled: in particular, the arrays used in the
        # tests are regular numpy arrays without any "device" attribute.
        "numpy",
        # Stricter NumPy-based Array API implementation. The
        # array_api_strict.Array instances always have a dummy "device" attribute.
        "array_api_strict",
        "cupy",
        "torch",
        "dpnp",
    ]:
        if not include_numpy_namespaces and array_namespace in _NUMPY_NAMESPACE_NAMES:
            continue
        yield array_namespace


def yield_namespace_device_dtype_combinations(include_numpy_namespaces=True):
    """Yield supported namespace, device_name, dtype_name tuples for testing.

    Use this to test that an estimator works with all combinations.
    Pass the yielded values to `_array_api_for_tests` which returns (xp, device)
    for array allocation.

    Parameters
    ----------
    include_numpy_namespaces : bool, default=True
        If True, also yield numpy namespaces.

    Returns
    -------
    array_namespace : str
        The name of the Array API namespace.

    device_name : str or None
        The name of the device on which to allocate the arrays. Can be None to
        indicate that the default value should be used.

    dtype_name : str
        The name of the data type to use for arrays. Can be None to indicate
        that the default value should be used.
    """
    for array_namespace in yield_namespaces(
        include_numpy_namespaces=include_numpy_namespaces
    ):
        if array_namespace == "torch":
            for device_name, dtype in itertools.product(
                ("cpu", "cuda", "xpu"), ("float64", "float32")
            ):
                yield array_namespace, device_name, dtype
            yield array_namespace, "mps", "float32"

        elif array_namespace == "dpnp":  # pragma: nocover
            # XXX: add "accelerator" device type?
            for device_name, dtype in itertools.product(
                ("cpu", "gpu"), ("float64", "float32")
            ):
                yield array_namespace, device_name, dtype

        elif array_namespace == "array_api_strict":
            # Always yield strings for consistent parametrization; _array_api_for_tests
            # creates Device objects when needed.
            yield array_namespace, "CPU_DEVICE", "float64"
            yield array_namespace, "device1", "float32"
        else:
            yield array_namespace, None, None


def yield_mixed_namespace_input_permutations():
    """Yield mixed namespace and device inputs for testing.

    We do not test for all possible permutations of namespace/device from
    `yield_namespace_device_dtype_combinations` (excluding dtype variations, this is
    P(8,2)=56), to avoid slow testing and maintenance burden.

    The included selection ensures that the following conversions are tested:

    * non-NumPy to NumPy (including GPU to CPU)
    * NumPy to non-NumPy (including CPU to GPU)
    * non-NumPy to non-NumPy (GPU to GPU)
    * array-api-strict to non-NumPy (this pair also has no special hardware
      requirements to allow for local testing)
    """
    yield (
        NamespaceAndDevice("cupy", None),
        NamespaceAndDevice("torch", "cuda"),
        "cupy to torch cuda",
    )
    yield (
        NamespaceAndDevice("torch", "mps"),
        NamespaceAndDevice("numpy", None),
        "torch mps to numpy",
    )
    yield (
        NamespaceAndDevice("numpy", None),
        NamespaceAndDevice("torch", "cuda"),
        "numpy to torch cuda",
    )
    yield (
        NamespaceAndDevice("numpy", None),
        NamespaceAndDevice("torch", "mps"),
        "numpy to torch mps",
    )
    yield (
        NamespaceAndDevice("numpy", None),
        NamespaceAndDevice("cupy", None),
        "numpy to cupy",
    )

    yield (
        NamespaceAndDevice("array_api_strict", "device1"),
        NamespaceAndDevice("torch", "cpu"),
        "array_api_strict to torch cpu",
    )


def _check_array_api_dispatch(array_api_dispatch):
    """Checks that array API support is functional.

    In particular scipy needs to be recent enough and the environment variable
    needs to be set: SCIPY_ARRAY_API=1.
    """
    if not array_api_dispatch:
        return

    scipy_version = parse_version(scipy.__version__)
    min_scipy_version = "1.14.0"
    if scipy_version < parse_version(min_scipy_version):
        raise ImportError(
            f"SciPy must be {min_scipy_version} or newer"
            f" (found {scipy.__version__}) to dispatch array using"
            " the array API specification"
        )

    if os.environ.get("SCIPY_ARRAY_API") != "1":
        raise RuntimeError(
            "Scikit-learn array API support was enabled but scipy's own support is "
            "not enabled. Please set the SCIPY_ARRAY_API=1 environment variable "
            "before importing sklearn or scipy. More details at: "
            "https://docs.scipy.org/doc/scipy/dev/api-dev/array_api.html"
        )


def _single_array_device(array):
    """Hardware device where the array data resides on."""
    if (
        not hasattr(array, "device")
        # When array API dispatch is disabled, we expect the scikit-learn code
        # to use np.asarray so that the resulting NumPy array will implicitly use the
        # CPU. In this case, scikit-learn should stay as device neutral as possible,
        # hence the use of `device=None` which is accepted by all libraries, before
        # and after the expected conversion to NumPy via np.asarray.
        or not get_config()["array_api_dispatch"]
    ):
        return None
    else:
        return array.device


def array_device(*array_list, remove_none=True, remove_types=REMOVE_TYPES_DEFAULT):
    """Hardware device where the array data resides on.

    If the hardware device is not the same for all arrays, an error is raised.

    Parameters
    ----------
    *array_list : arrays
        List of array instances from NumPy or an array API compatible library.

    remove_none : bool, default=True
        Whether to ignore None objects passed in array_list.

    remove_types : tuple or list, default=(str, list, tuple)
        Types to ignore in array_list.

    Returns
    -------
    out : device
        `device` object (see the "Device Support" section of the array API spec).
    """
    array_list = _remove_non_arrays(
        *array_list, remove_none=remove_none, remove_types=remove_types
    )

    if not array_list:
        return None

    device = _single_array_device(array_list[0])

    # Note: here we cannot simply use a Python `set` as it requires
    # hashable members which is not guaranteed for Array API device
    # objects. In particular, CuPy devices are not hashable at the
    # time of writing.
    for array in array_list[1:]:
        device_other = _single_array_device(array)
        if device != device_other:
            raise ValueError(
                f"Input arrays use different devices: {device}, {device_other}"
            )

    return device


def assert_same_namespace_and_device(array, expected, name=None):
    """Assert `array` has the namespace and device of `expected`."""
    with config_context(array_api_dispatch=True):
        xp_array, _, device_array = get_namespace_and_device(array)
        xp_expected, _, device_expected = get_namespace_and_device(expected)

    if name is None:
        caller_locals = sys._getframe(1).f_locals
        # Non-local variables (e.g., `.classes_`) get named "array"
        name = next((k for k, v in caller_locals.items() if v is array), "array")

    prefix = f"{array_api_compat.__name__}."
    expected_ns = xp_expected.__name__.removeprefix(prefix)
    actual_ns = xp_array.__name__.removeprefix(prefix)
    assert xp_array == xp_expected, (
        f"`{name}` is in the wrong namespace, expected: {expected_ns}, got: {actual_ns}"
    )
    assert device_array == device_expected, (
        f"`{name}` is in the wrong device, expected: {device_expected}, got: "
        f"{device_array}"
    )


def size(x):
    """Return the total number of elements of x.

    Parameters
    ----------
    x : array
        Array instance from NumPy or an array API compatible library.

    Returns
    -------
    out : int
        Total number of elements.
    """
    return math.prod(x.shape)


def _is_numpy_namespace(xp):
    """Return True if xp is backed by NumPy."""
    return xp.__name__ in _NUMPY_NAMESPACE_NAMES


def supported_float_dtypes(xp, device=None):
    """Supported floating point types for the namespace.

    Parameters
    ----------
    xp : module
        Array namespace to inspect.

    device : str or device instance from xp, default=None
        Device to use for dtype selection. If ``None``, then a default device
        is assumed.

    Returns
    -------
    supported_dtypes : tuple
        Tuple of real floating data types supported by the provided array namespace,
        ordered from the highest precision to lowest.

    See Also
    --------
    max_precision_float_dtype : Maximum float dtype for a namespace/device pair.

    Notes
    -----
    `float16` is not officially part of the Array API spec at the
    time of writing but scikit-learn estimators and functions can choose
    to accept it when xp.float16 is defined.

    Additionally, some devices available within a namespace may not support
    all floating-point types that the namespace provides.

    https://data-apis.org/array-api/latest/API_specification/data_types.html
    """
    dtypes_dict = xp.__array_namespace_info__().dtypes(
        kind="real floating", device=device
    )
    valid_float_dtypes = []
    for dtype_key in ("float64", "float32"):
        if dtype_key in dtypes_dict:
            valid_float_dtypes.append(dtypes_dict[dtype_key])

    if hasattr(xp, "float16"):
        valid_float_dtypes.append(xp.float16)

    return tuple(valid_float_dtypes)


def _remove_non_arrays(*arrays, remove_none=True, remove_types=REMOVE_TYPES_DEFAULT):
    """Filter arrays to exclude None and/or specific types.

    Sparse arrays are always filtered out.

    Parameters
    ----------
    *arrays : array objects
        Array objects.

    remove_none : bool, default=True
        Whether to ignore None objects passed in arrays.

    remove_types : tuple or list, default=(str, list, tuple)
        Types to ignore in the arrays.

    Returns
    -------
    filtered_arrays : list
        List of arrays filtered as requested. An empty list is returned if no input
        passes the filters.
    """
    filtered_arrays = []
    remove_types = tuple(remove_types)
    for array in arrays:
        if remove_none and array is None:
            continue
        if isinstance(array, remove_types):
            continue
        if sp.issparse(array):
            continue
        if is_df_or_series(array):
            continue
        filtered_arrays.append(array)

    return filtered_arrays


def _unwrap_memoryviewslices(*arrays):
    # Since _cyutility._memoryviewslice is an implementation detail of the
    # Cython runtime, we would rather not introduce a possibly brittle
    # import statement to run `isinstance`-based filtering, hence the
    # attribute-based type inspection.
    unwrapped = []
    for a in arrays:
        a_type = type(a)
        if (
            a_type.__module__ == "_cyutility"
            and a_type.__name__ == "_memoryviewslice"
            and hasattr(a, "base")
        ):
            a = a.base
        unwrapped.append(a)
    return unwrapped


def get_namespace(
    *arrays, remove_none=True, remove_types=REMOVE_TYPES_DEFAULT, xp=None
):
    """Get namespace of arrays.

    Introspect `arrays` arguments and return their common Array API compatible
    namespace object, if any.

    Note that sparse arrays are filtered by default.

    See: https://numpy.org/neps/nep-0047-array-api-standard.html

    If `arrays` are regular numpy arrays, `array_api_compat.numpy` is returned instead.

    Namespace support is not enabled by default. To enabled it call:

      sklearn.set_config(array_api_dispatch=True)

    or:

      with sklearn.config_context(array_api_dispatch=True):
          # your code here

    Otherwise `array_api_compat.numpy` is
    always returned irrespective of the fact that arrays implement the
    `__array_namespace__` protocol or not.

    Note that if no arrays pass the set filters, ``array_api_compat.numpy, False``
    is returned.

    Parameters
    ----------
    *arrays : array objects
        Array objects.

    remove_none : bool, default=True
        Whether to ignore None objects passed in arrays.

    remove_types : tuple or list, default=(str, list, tuple)
        Types to ignore in the arrays.

    xp : module, default=None
        Precomputed array namespace module. When passed, typically from a caller
        that has already performed inspection of its own inputs, skips array
        namespace inspection.

    Returns
    -------
    namespace : module
        Namespace shared by array objects. If any of the `arrays` are not arrays,
        the namespace defaults to the NumPy namespace.

    is_array_api_compliant : bool
        True if the arrays are containers that implement the array API spec (see
        https://data-apis.org/array-api/latest/index.html).
        Always False when array_api_dispatch=False.
    """
    array_api_dispatch = get_config()["array_api_dispatch"]
    if not array_api_dispatch:
        if xp is not None:
            return xp, False
        else:
            return np_compat, False

    if xp is not None:
        return xp, True

    arrays = _remove_non_arrays(
        *arrays,
        remove_none=remove_none,
        remove_types=remove_types,
    )

    # get_namespace can be called by helper functions that are used both in
    # array API compatible code and non-array API Cython related code. To
    # support the latter on NumPy inputs without raising a TypeError, we
    # unwrap potential Cython memoryview slices here.
    arrays = _unwrap_memoryviewslices(*arrays)

    if not arrays:
        return np_compat, False

    _check_array_api_dispatch(array_api_dispatch)

    namespace = array_api_compat.get_namespace(*arrays)
    is_array_api_compliant = True

    if namespace.__name__ == "array_api_strict" and hasattr(
        namespace, "set_array_api_strict_flags"
    ):
        namespace.set_array_api_strict_flags(api_version="2025.12")

    return namespace, is_array_api_compliant


def get_namespace_and_device(
    *array_list, remove_none=True, remove_types=REMOVE_TYPES_DEFAULT, xp=None
):
    """Combination into one single function of `get_namespace` and `device`.

    Parameters
    ----------
    *array_list : array objects
        Array objects.
    remove_none : bool, default=True
        Whether to ignore None objects passed in arrays.
    remove_types : tuple or list, default=(str, list, tuple)
        Types to ignore in the arrays.
    xp : module, default=None
        Precomputed array namespace module. When passed, typically from a caller
        that has already performed inspection of its own inputs, skips array
        namespace inspection.

    Returns
    -------
    namespace : module
        Namespace shared by array objects. If any of the `arrays` are not arrays,
        the namespace defaults to NumPy.
    is_array_api_compliant : bool
        True if the arrays are containers that implement the Array API spec.
        Always False when array_api_dispatch=False.
    device : device
        `device` object (see the "Device Support" section of the array API spec).
    """
    skip_remove_kwargs = dict(remove_none=False, remove_types=[])

    array_list = _remove_non_arrays(
        *array_list,
        remove_none=remove_none,
        remove_types=remove_types,
    )
    arrays_device = array_device(*array_list, **skip_remove_kwargs)

    if xp is None:
        xp, is_array_api = get_namespace(*array_list, **skip_remove_kwargs)
    else:
        xp, is_array_api = xp, True

    if is_array_api:
        return xp, is_array_api, arrays_device
    else:
        return xp, False, arrays_device


def move_to(*arrays, xp, device):
    """Move all arrays to `xp` and `device`.

    Each array will be moved to the reference namespace and device if
    it is not already using it. Otherwise the array is left unchanged.

    `arrays` may contain `None` entries, these are left unchanged.

    Sparse arrays are accepted (as pass through) if the reference namespace is
    NumPy, in which case they are returned unchanged. Otherwise a `TypeError`
    is raised.

    Parameters
    ----------
    *arrays : iterable of arrays
        Arrays to (potentially) move.

    xp : namespace
        Array API namespace to move arrays to.

    device : device
        Array API device to move arrays to.

    Returns
    -------
    arrays : tuple or array
        Tuple of arrays with the same namespace and device as reference. Single array
        returned if only one `arrays` input.
    """
    # Short cut for the common case of source and target being Numpy
    if _is_numpy_namespace(xp) and (device is None or device == "cpu"):
        if all(isinstance(array, (numpy.ndarray, numpy.generic)) for array in arrays):
            # NumPy arrays are already where they need to be.
            # The general path below is lossy for `ndarray` subclasses because
            # it round trips through dlpack. A masked array would
            # come back as a plain `ndarray` with its mask silently dropped, which
            # matters for e.g. `GridSearchCV.cv_results_["param_*"]`.
            return arrays[0] if len(arrays) == 1 else arrays

    if isinstance(device, str) and device == "xpu":  # pragma: nocover
        # XXX: Workaround for PyTorch XPU bug for `from_dlpack` calls with
        # device strings that do not include any device number suffix.
        # https://github.com/pytorch/pytorch/issues/181140
        device += ":0"

    sparse_mask = [sp.issparse(array) for array in arrays]
    none_mask = [array is None for array in arrays]
    if any(sparse_mask) and not _is_numpy_namespace(xp):
        raise TypeError(
            "Sparse arrays are only accepted (and passed through) when the target "
            "namespace is Numpy"
        )

    arrays_ = arrays
    # Down cast float64 `arrays` when highest precision of `xp`/`device` is float32
    if _max_precision_float_dtype(xp, device) == xp.float32:
        arrays_ = []
        for array in arrays:
            xp_array, _ = get_namespace(array)
            if getattr(array, "dtype", None) == xp_array.float64:
                arrays_.append(xp_array.astype(array, xp_array.float32))
            else:
                arrays_.append(array)

    converted_arrays = []
    for array, is_sparse, is_none in zip(arrays_, sparse_mask, none_mask):
        if is_none:
            converted_arrays.append(None)
        elif is_sparse:
            converted_arrays.append(array)
        else:
            xp_array, _, device_array = get_namespace_and_device(array)
            if xp == xp_array and device == device_array:
                converted_arrays.append(array)
            else:
                if (
                    _is_numpy_namespace(xp_array)
                    and not _is_numpy_namespace(xp)
                    and not isinstance(array, numpy.ndarray)
                ):
                    # Other array-like containers (e.g. Python lists, pandas Series...)
                    # are first converted to numpy arrays to ensure dlpack
                    # compatibility.
                    array = numpy.asarray(array)

                if (
                    _is_xp_namespace(xp, "torch")
                    and _is_numpy_namespace(xp_array)
                    and any(stride < 0 for stride in array.strides)
                ):
                    # Work around PyTorch aborting the process when importing
                    # negative-strided NumPy arrays with DLPack. Remove this once
                    # https://github.com/pytorch/pytorch/issues/188023 is fixed.
                    # See also https://github.com/scikit-learn/scikit-learn/issues/34307
                    array = numpy.ascontiguousarray(array)
                try:
                    # The dlpack protocol is the future proof and library agnostic
                    # method to transfer arrays across namespace and device boundaries
                    # hence this method is attempted first and going through NumPy is
                    # only used as fallback in case of failure.
                    # Note: copy=None is the default since array-api 2023.12. Namespace
                    # libraries should only trigger a copy automatically if needed.
                    array_converted = xp.from_dlpack(array, device=device)
                    # `AttributeError` occurs when `__dlpack__` and `__dlpack_device__`
                    # methods are not present on the input array
                    # `TypeError` and `NotImplementedError` for packages that do not
                    # yet support dlpack 1.0
                    # (i.e. the `device`/`copy` kwargs, e.g., torch <= 2.8.0)
                    # See https://github.com/data-apis/array-api/pull/741 for
                    # more details about the introduction of the `copy` and `device`
                    # kwargs in the from_dlpack method and their expected
                    # meaning by namespaces implementing the array API spec.
                    # TODO: try removing this once DLPack v1 more widely supported
                    # TODO: ValueError not needed once min NumPy >=2.4.0:
                    # https://github.com/numpy/numpy/issues/30341
                except (
                    AttributeError,
                    TypeError,
                    NotImplementedError,
                    BufferError,
                    ValueError,
                ):
                    # Converting to numpy is tricky, handle this via dedicated function
                    if _is_numpy_namespace(xp):
                        array_converted = _convert_to_numpy(array, xp_array)
                    # Convert from numpy, all array libraries can do this
                    elif _is_numpy_namespace(xp_array):
                        array_converted = xp.asarray(array, device=device)
                    else:
                        # There is no generic way to convert from namespace A to B
                        # So we first convert from A to numpy and then from numpy to B
                        # The way to avoid this round trip is to lobby for DLpack
                        # support in libraries A and B
                        array_np = _convert_to_numpy(array, xp_array)
                        array_converted = xp.asarray(array_np, device=device)
                converted_arrays.append(array_converted)

    return (
        converted_arrays[0] if len(converted_arrays) == 1 else tuple(converted_arrays)
    )


def _expit(x, out=None, xp=None):
    # The out argument for exp and hence expit is only supported for numpy,
    # but not in the Array API specification.
    xp, _ = get_namespace(x, xp=xp)
    if _is_numpy_namespace(xp):
        from scipy.special import expit  # lazy import, speeds up `import sklearn`

        return expit(x, out=out)

    return 1.0 / (1.0 + xp.exp(-x))


def _logit(x, out=None, xp=None):
    # The out argument for log and hence logit is only supported for numpy,
    # but not in the Array API specification.
    xp, _ = get_namespace(x, xp=xp)
    if _is_numpy_namespace(xp):
        from scipy.special import logit  # lazy import, speeds up `import sklearn`

        return logit(x, out=out)

    # See https://github.com/scipy/xsf/blob/e0c4d22d6ae768b39efc69586f1e8d5560a32fc5/include/xsf/log_exp.h#L30
    def logit_v2(x):
        s = 2 * (x - 0.5)
        return xp.log1p(s) - xp.log1p(-s)

    return xp.where(
        xp.logical_or(x < 0.3, x > 0.65),
        xp.log(x / (1 - x)),
        logit_v2(x),
    )


def _validate_diagonal_args(array, value, xp):
    """Validate arguments to `_fill_diagonal`/`_add_to_diagonal`."""
    if array.ndim != 2:
        raise ValueError(
            f"`array` should be 2D. Got array with shape {tuple(array.shape)}"
        )

    value = xp.asarray(value, dtype=array.dtype, device=array_device(array))
    if value.ndim not in [0, 1]:
        raise ValueError(
            "`value` needs to be a scalar or a 1D array, "
            f"got a {value.ndim}D array instead."
        )
    min_rows_columns = min(array.shape)
    if value.ndim == 1 and value.shape[0] != min_rows_columns:
        raise ValueError(
            "`value` needs to be a scalar or 1D array of the same length as the "
            f"diagonal of `array` ({min_rows_columns}). Got {value.shape[0]}"
        )

    return value, min_rows_columns


def _fill_diagonal(array, value, xp):
    """Minimal implementation of `numpy.fill_diagonal`.

    `wrap` is not supported (i.e. always False). `value` should be a scalar or
    1D of greater or equal length as the diagonal (i.e., `value` is never repeated
    when shorter).

    Note `array` is altered in place.
    """
    value, min_rows_columns = _validate_diagonal_args(array, value, xp)

    if _is_numpy_namespace(xp):
        xp.fill_diagonal(array, value, wrap=False)
        return

    diag_idx = xp.arange(min_rows_columns, device=array_device(array))
    try:
        # Setting items with integer arrays is not specified by the array API
        # yet (see https://github.com/data-apis/array-api/issues/864), but most
        # namespaces support it. It is a single operation, while the loop
        # below costs one device write per diagonal element.
        array[diag_idx, diag_idx] = value
    except (IndexError, TypeError, NotImplementedError):
        if value.ndim == 0:
            for i in range(min_rows_columns):
                array[i, i] = value
        else:
            for i in range(min_rows_columns):
                array[i, i] = value[i]


def _add_to_diagonal(array, value, xp):
    """Add `value` to diagonal of `array`.

    Related to `fill_diagonal`. `value` should be a scalar or
    1D of greater or equal length as the diagonal (i.e., `value` is never repeated
    when shorter).

    Note `array` is altered in place.
    """
    value, _ = _validate_diagonal_args(array, value, xp)

    if _is_numpy_namespace(xp):
        step = array.shape[1] + 1
        # Ensure we do not wrap
        end = array.shape[1] * array.shape[1]
        array.flat[:end:step] += value
        return

    _fill_diagonal(array, xp.linalg.diagonal(array) + value, xp)


def _is_xp_namespace(xp, name):
    return xp.__name__ in (
        name,
        f"array_api_compat.{name}",
        f"sklearn.externals.array_api_compat.{name}",
    )


def _max_precision_float_dtype(xp, device):
    """Return the float dtype with the highest precision supported by the device.

    Note that scikit-learn only considers float32 and float64 as suitable
    floating point dtypes.
    """
    if _is_numpy_namespace(xp):
        # Special case NumPy for backward compat with older versions that do
        # not implement __array_namespace_info__.
        return xp.float64

    floating_dtypes = xp.__array_namespace_info__().dtypes(
        kind="real floating", device=device
    )
    if "float64" in floating_dtypes:
        return xp.float64

    return xp.float32


def _find_matching_floating_dtype(*arrays, xp):
    """Find a suitable floating point dtype when computing with arrays.

    If any of the arrays are floating point, return the dtype with the highest
    precision by following official type promotion rules:

    https://data-apis.org/array-api/latest/API_specification/type_promotion.html

    If there are no floating point input arrays (all integral inputs for
    instance), return the default floating point dtype for the namespace.
    """
    dtyped_arrays = [xp.asarray(a) for a in arrays if hasattr(a, "dtype")]
    floating_dtypes = [
        a.dtype for a in dtyped_arrays if xp.isdtype(a.dtype, "real floating")
    ]
    if floating_dtypes:
        # Return the floating dtype with the highest precision:
        return xp.result_type(*floating_dtypes)

    # If none of the input arrays have a floating point dtype, they must be all
    # integer arrays or containers of Python scalars: return the default
    # floating point dtype for the namespace (implementation specific).
    return xp.asarray(0.0).dtype


def _average(a, axis=None, weights=None, normalize=True, xp=None):
    """Partial port of np.average to support the Array API.

    It does a best effort at mimicking the return dtype rule described at
    https://numpy.org/doc/stable/reference/generated/numpy.average.html but
    only for the common cases needed in scikit-learn.
    """
    xp, _, device = get_namespace_and_device(a, weights, xp=xp)

    if _is_numpy_namespace(xp):
        if normalize:
            return xp.asarray(numpy.average(a, axis=axis, weights=weights))
        elif axis is None and weights is not None:
            return xp.asarray(numpy.dot(a, weights))

    a = xp.asarray(a, device=device)
    if weights is not None:
        weights = xp.asarray(weights, device=device)

    if weights is not None and a.shape != weights.shape:
        if axis is None:
            raise TypeError(
                f"Axis must be specified when the shape of a {tuple(a.shape)} and "
                f"weights {tuple(weights.shape)} differ."
            )

        if tuple(weights.shape) != (a.shape[axis],):
            raise ValueError(
                f"Shape of weights weights.shape={tuple(weights.shape)} must be "
                f"consistent with a.shape={tuple(a.shape)} and {axis=}."
            )

        # If weights are 1D, add singleton dimensions for broadcasting
        shape = [1] * a.ndim
        shape[axis] = a.shape[axis]
        weights = xp.reshape(weights, tuple(shape))

    if xp.isdtype(a.dtype, "complex floating"):
        raise NotImplementedError(
            "Complex floating point values are not supported by average."
        )
    if weights is not None and xp.isdtype(weights.dtype, "complex floating"):
        raise NotImplementedError(
            "Complex floating point values are not supported by average."
        )

    output_dtype = _find_matching_floating_dtype(a, weights, xp=xp)
    a = xp.astype(a, output_dtype)

    if weights is None:
        return (xp.mean if normalize else xp.sum)(a, axis=axis)

    weights = xp.astype(weights, output_dtype)

    sum_ = xp.sum(xp.multiply(a, weights), axis=axis)

    if not normalize:
        return sum_

    scale = xp.sum(weights, axis=axis)
    if xp.any(scale == 0.0):
        raise ZeroDivisionError("Weights sum to zero, can't be normalized")

    return sum_ / scale


def _cov(X, *, ddof=0, mean=None, xp=None):
    """Compute covariance matrix using post-hoc centering.

    Computes ``X.T @ X`` then subtracts the outer product of means, avoiding
    allocation of a full centered copy of X.

    Note: ``xp.cov`` does not exist in the Array API
    standard: https://github.com/data-apis/array-api/issues/43

    Parameters
    ----------
    X : array of shape (n_samples, n_features)
        Data matrix. Assumed NOT centered.

    ddof : int, default=0
        Degrees of freedom correction. 0 for population covariance,
        1 for sample covariance.

    mean : array of shape (n_features,), default=None
        Pre-computed mean of X. If None, computed from X.

    xp : module, default=None
        Array namespace.

    Returns
    -------
    covariance : array of shape (n_features, n_features)
    """
    xp, _ = get_namespace(X, xp=xp)
    n_samples = X.shape[0]
    if mean is None:
        mean = xp.mean(X, axis=0)
    covariance = X.T @ X
    covariance -= n_samples * (xp.reshape(mean, (-1, 1)) * xp.reshape(mean, (1, -1)))
    covariance /= n_samples - ddof
    return covariance


def _median(x, axis=None, keepdims=False, xp=None):
    # XXX: `median` is not included in the array API spec, but is implemented
    # in most array libraries, and all that we support (as of May 2025).
    # TODO: consider simplifying this code to use scipy instead once the oldest
    # supported SciPy version provides `scipy.stats.quantile` with native array API
    # support (likely scipy 1.16 at the time of writing). Proper benchmarking of
    # either option with popular array namespaces is required to evaluate the
    # impact of this choice.
    xp, _, device = get_namespace_and_device(x, xp=xp)

    # `torch.median` takes the lower of the two medians when `x` has even number
    # of elements, thus we use `torch.quantile(q=0.5)`, which gives mean of the two
    if array_api_compat.is_torch_namespace(xp):
        # torch `quantile` only accepts floats
        if not xp.isdtype(x.dtype, "real floating"):
            x = xp.astype(x, _find_matching_floating_dtype(x, xp=xp), copy=False)
        return xp.quantile(x, q=0.5, dim=axis, keepdim=keepdims)

    if hasattr(xp, "median"):
        return xp.median(x, axis=axis, keepdims=keepdims)

    # Intended mostly for array-api-strict (which has no "median", as per the spec).
    x_np = move_to(x, xp=numpy, device="cpu")
    return xp.asarray(numpy.median(x_np, axis=axis, keepdims=keepdims), device=device)


def _xlogy(x, y, xp=None):
    # TODO: Remove this once https://github.com/scipy/scipy/issues/21736 is fixed
    xp, _, device = get_namespace_and_device(x, y, xp=xp)

    with numpy.errstate(divide="ignore", invalid="ignore"):
        temp = x * xp.log(y)
    return xp.where(x == 0.0, xp.asarray(0.0, dtype=temp.dtype, device=device), temp)


def _asarray_with_order(
    array, dtype=None, order=None, copy=None, *, xp=None, device=None
):
    """Helper to support the order kwarg only for NumPy-backed arrays

    Memory layout parameter `order` is not exposed in the Array API standard,
    however some input validation code in scikit-learn needs to work both
    for classes and functions that will leverage Array API only operations
    and for code that inherently relies on NumPy backed data containers with
    specific memory layout constraints (e.g. our own Cython code). The
    purpose of this helper is to make it possible to share code for data
    container validation without memory copies for both downstream use cases:
    the `order` parameter is only enforced if the input array implementation
    is NumPy based, otherwise `order` is just silently ignored.
    """
    xp, _ = get_namespace(array, xp=xp)
    if _is_numpy_namespace(xp):
        # Use NumPy API to support order
        if copy is True:
            array = numpy.array(array, order=order, dtype=dtype)
        else:
            array = numpy.asarray(array, order=order, dtype=dtype)

        # At this point array is a NumPy ndarray. We convert it to an array
        # container that is consistent with the input's namespace.
        return xp.asarray(array)
    else:
        return xp.asarray(array, dtype=dtype, copy=copy, device=device)


def _ravel(array, xp=None):
    """Array API compliant version of np.ravel.

    For non numpy namespaces, it just returns a flattened array, that might
    be or not be a copy.
    """
    xp, _ = get_namespace(array, xp=xp)
    if _is_numpy_namespace(xp):
        array = numpy.asarray(array)
        return xp.asarray(numpy.ravel(array, order="C"))

    return xp.reshape(array, shape=(-1,))


def _convert_to_numpy(array, xp):
    """Convert X into a NumPy ndarray on the CPU.

    This function uses library-specific methods to convert the array to a NumPy
    ndarray on the CPU. It is only meant as a fallback when move_to fails to use the
    DLPACK protocol.

    This function is not meant to be called directly and
    `move_to(array, xp=np, device="cpu")` should be used instead.
    """
    if _is_xp_namespace(xp, "torch"):
        return array.cpu().numpy()
    elif _is_xp_namespace(xp, "cupy"):  # pragma: nocover
        return array.get()
    elif _is_xp_namespace(xp, "array_api_strict"):
        return numpy.asarray(xp.asarray(array, device=xp.Device("CPU_DEVICE")))
    elif _is_xp_namespace(xp, "dpnp"):  # pragma: nocover
        return array.asnumpy()

    return numpy.asarray(array)


def _convert_arrays(obj, converter, recurse_estimators=True):
    """Apply `converter` to every array reachable from `obj`.

    Containers are recursed into. Estimators are cloned and recursed into via
    their ``vars()``, so an array nested in e.g. a dict attribute of a
    sub-estimator is converted too. Anything that is not an array, a container or
    an estimator is left unchanged.

    Objects defining ``__sklearn_array_api_convert__`` are asked to convert
    themselves. This is the escape hatch for objects that hold arrays but are
    neither containers nor estimators.

    Parameters
    ----------
    obj : object
        Estimator, container or array to convert.

    converter : callable
        Callable that takes an array and returns the converted array.

    recurse_estimators : bool, default=True
        Whether to descend into nested estimators. Callers that run after every
        fit pass False, because each nested estimator converts itself when its
        own fit returns and descending would repeat that work once per
        sub-estimator.

    Returns
    -------
    converted : object
        `obj` with its arrays converted.
    """
    # Inline import to avoid circular import
    from sklearn.base import clone

    if hasattr(obj, "__sklearn_array_api_convert__") and not inspect.isclass(obj):
        return obj.__sklearn_array_api_convert__(converter)

    obj_type = type(obj)

    if obj_type is dict:
        return {
            k: _convert_arrays(v, converter, recurse_estimators) for k, v in obj.items()
        }

    if obj_type in (list, tuple, set, frozenset):
        return obj_type(_convert_arrays(v, converter, recurse_estimators) for v in obj)

    if hasattr(obj, "__dlpack__") or isinstance(obj, (numpy.ndarray, numpy.generic)):
        return converter(obj)

    if not hasattr(obj, "get_params") or isinstance(obj, type):
        return obj

    if not recurse_estimators:
        return obj

    new_obj = clone(obj)
    for key, attribute in vars(obj).items():
        setattr(new_obj, key, _convert_arrays(attribute, converter, recurse_estimators))
    return new_obj


def _estimator_with_converted_arrays(estimator, converter):
    """Create a new estimator with converted array attributes.

    All attributes that are arrays will be converted using the provided converter.

    Parameters
    ----------
    estimator : Estimator
        Estimator to convert

    converter : callable
        Callable that takes an array attribute and returns the converted array.

    Returns
    -------
    new_estimator : Estimator
        A clone of the estimator with converted array attributes.
    """
    return _convert_arrays(estimator, converter)


# TODO(#34604): delete this, and the check that reads it, once every array API
# estimator's inference methods have been moved onto `_fitted_attrs_like`. Until
# then converting unconditionally would break the estimators whose inference
# still reads fitted attributes straight off `self`.
_NUMPY_FITTED_ATTRS = frozenset(
    {"CalibratedClassifierCV", "LogisticRegression", "LogisticRegressionCV"}
)


def _fitted_attrs_as_numpy(estimator):
    """Convert `estimator`'s fitted arrays to NumPy arrays, in place.

    Called at the end of every fit method so that the arrays an estimator exposes
    do not depend on the namespace and device of the data it was fitted on.
    Inference still happens in the namespace and device of `X`, see
    `_fitted_attrs_like`.

    Nested estimators are left alone: each one converts itself when its own fit
    returns, so descending into them would re-walk every sub-estimator of an
    ensemble on top of the walks they already did. Constructor parameters are left
    alone as well, even when they are arrays.

    Parameters
    ----------
    estimator : estimator object
        The estimator to convert. Modified in place.
    """
    if type(estimator).__name__ not in _NUMPY_FITTED_ATTRS:
        return

    if not get_config()["array_api_dispatch"]:
        # Without dispatch every input has already been converted to NumPy by
        # `check_array`, so there is nothing to do and no reason to pay for a walk.
        return

    converter = partial(move_to, xp=np_compat, device="cpu")
    # Fit must not change constructor parameters, which also live in `vars()`.
    params = estimator.get_params(deep=False)
    # `vars()` is a live view, so materialise it before assigning back into it.
    for name, value in list(vars(estimator).items()):
        if name in params:
            continue
        converted = _convert_arrays(value, converter, recurse_estimators=False)
        if converted is not value:
            setattr(estimator, name, converted)


def move_estimator_to(estimator, xp, device):
    """Move estimator array attributes to the given namespace and device.

    Attributes which are not arrays are left unchanged.

    Parameters
    ----------
    estimator : estimator object
        The estimator whose attributes should be converted.

    xp : array namespace
        The target array API namespace.

    device : device or None
        The target device.

    Returns
    -------
    new_estimator : estimator object
        A clone of the estimator with array attributes moved.
    """
    return _estimator_with_converted_arrays(
        estimator, partial(move_to, xp=xp, device=device)
    )


def _move_state(*values, xp, device, dtype=None):
    """Move arrays to the namespace and device where a computation happens.

    Use this for arrays that a fit method computes with and writes back to the
    estimator: fitted state read back by `partial_fit` or with `warm_start=True`,
    array-valued constructor parameters used as initial values, `classes_`
    combined with `y`. Read fitted attributes for an inference method with
    `_fitted_attrs_like` instead.

    Unlike `move_to`, this accepts containers (`dict`, `list`, `tuple`, ...) of
    arrays, which are walked like `_fitted_attrs_as_numpy` walks fitted
    attributes, and leaves values that are not arrays, such as Python scalars,
    unchanged.

    Parameters
    ----------
    *values : arrays, containers of arrays or other objects
        The values to move.

    xp : array namespace
        Array API namespace to move the arrays to.

    device : device
        Array API device to move the arrays to.

    dtype : dtype, default=None
        If given, real floating point arrays are also cast to `dtype`. Pass the
        dtype that the estimator would use for this computation in a fresh fit,
        for example the floating dtype of `X`. Leave it as None to keep the dtype
        of the stored state, for example for accumulators that are kept in a
        higher precision than `X`. Arrays of other dtypes are never cast.

        `dtype` is ignored when `xp` is NumPy, like `_fitted_attrs_like` does not
        cast for NumPy `X`: NumPy promotes mixed float dtypes, so NumPy inputs
        keep the behaviour they have without array API dispatch. Cast explicitly
        where a NumPy computation needs a specific dtype.

    Returns
    -------
    moved : object or tuple of objects
        The moved values, a single one if a single value was passed.
    """
    if _is_numpy_namespace(xp):
        dtype = None

    def convert(array):
        array = move_to(array, xp=xp, device=device)
        if (
            dtype is not None
            and array.dtype != dtype
            and xp.isdtype(array.dtype, "real floating")
        ):
            array = xp.astype(array, dtype)
        return array

    moved = tuple(
        _convert_arrays(value, convert, recurse_estimators=False) for value in values
    )
    return moved[0] if len(moved) == 1 else moved


class _FittedAttrsLike:
    """Read-only view of an estimator's fitted attributes in `xp` on `device`.

    Attributes are moved when they are first read and the result is remembered, so
    a method that uses the same attribute twice only pays for one transfer.

    Read attributes through this view when they take part in a computation, and
    through the estimator itself when only their metadata is needed
    (``self.coef_.ndim``, ``self.classes_.shape[0]``), since metadata is the same
    either way and reading it here would trigger a pointless transfer.

    When `dtype` is given, floating point attributes are also cast to it. Reading
    `classes_` raises a `TypeError`, because class labels must not be cast; see
    `_take_classes`.
    """

    def __init__(self, estimator, xp, device, dtype=None):
        self._estimator = estimator
        self._xp = xp
        self._device = device
        self._dtype = dtype

    def __getattr__(self, name):
        if name == "classes_":
            # Not an `AttributeError`: `hasattr` and `getattr(..., default)` would
            # swallow it and report the attribute as missing.
            raise TypeError(
                "Read `classes_` from the estimator, not from a fitted attribute "
                "view: the view casts floating point attributes to the dtype of "
                "`X`, but labels are compared by value. Use `_take_classes` to turn "
                "predicted indices into labels, and `move_to(self.classes_, ...)` "
                "to compare `classes_` with labels."
            )
        value = _move_state(
            getattr(self._estimator, name),
            xp=self._xp,
            device=self._device,
            dtype=self._dtype,
        )
        # `__getattr__` is only consulted for names that are not already in the
        # instance dict, so writing to it makes the next access "cached".
        self.__dict__[name] = value
        return value

    def __setattr__(self, name, value):
        if name not in ("_estimator", "_xp", "_device", "_dtype"):
            raise AttributeError(
                "Fitted attribute views are read-only, assign to the estimator instead."
            )
        object.__setattr__(self, name, value)


def _fitted_attrs_like(estimator, X, *, xp=None, device=None):
    """Return `estimator`'s fitted attributes in the namespace and device of `X`.

    For non-NumPy `X` with a real floating dtype, floating point attributes are
    also cast to the dtype of `X`.

    Pass `xp` and `device` directly when the caller has already resolved them, to
    avoid inspecting `X` twice.

    Parameters
    ----------
    estimator : estimator object
        The fitted estimator.

    X : array
        The validated data the method was called with.

    xp : namespace, default=None
        Array API namespace to move attributes to. Resolved from `X` when None.

    device : device, default=None
        Array API device to move attributes to. Resolved from `X` when `xp` is None.

    Returns
    -------
    fitted : _FittedAttrsLike
        Read-only view of the fitted attributes.
    """
    if xp is None:
        xp, _, device = get_namespace_and_device(X)
    # NumPy promotes mixed float dtypes, so NumPy inputs keep the output dtype they
    # had before fitted attributes were stored as NumPy, with or without dispatch.
    # Other namespaces, for example PyTorch, refuse to mix float dtypes in `matmul`.
    dtype = None
    if not _is_numpy_namespace(xp) and xp.isdtype(X.dtype, "real floating"):
        dtype = X.dtype
    return _FittedAttrsLike(estimator, xp, device, dtype)


def _take_classes(classes, indices, *, xp, device):
    """Return the class labels at `indices`, for use in `predict`.

    Numeric labels are returned in `xp` on `device`, the namespace and device of
    `indices`. Labels that cannot be represented there, for example strings, are
    returned as a NumPy array.

    Parameters
    ----------
    classes : array of shape (n_classes,)
        The class labels, usually the fitted `classes_` attribute.

    indices : array of shape (n_samples,)
        Integer indices into `classes`, in `xp` on `device`.

    xp : namespace
        Array API namespace of `indices`.

    device : device
        Array API device of `indices`.

    Returns
    -------
    y_pred : array of shape (n_samples,)
        The labels at `indices`.
    """
    if isinstance(classes, numpy.ndarray) and classes.dtype.kind not in "biuf":
        indices = move_to(indices, xp=np_compat, device="cpu")
        return classes[indices]
    # `classes` is small, moving it is cheaper than moving `indices` to the CPU
    # and the labels back.
    classes = move_to(classes, xp=xp, device=device)
    return xp.take(classes, indices, axis=0)


def check_same_namespace(X, estimator, *, attribute, method):
    """Check that estimator's fitted attribute is compatible with X.

    Use this to check that an estimator was fitted using the same array
    namespace and device as ``X``. This is done by comparing the namespace and
    device of ``X`` and the provided ``attribute``.

    Parameters
    ----------
    X : array-like
        The data passed to the fitted estimator's method, e.g. to ``predict``.

    estimator : estimator object
        The fitted estimator.

    attribute : str
        The name of the fitted attribute to check; for example it could be
        ``"coef_"`` for a linear model. This function will check that ``X`` is
        in a namespace and device that are consistent with the attribute.

    method : str
        The name of the calling method (e.g. ``"predict"``). It is used to
        write the error message if the check fails.
    """
    if not get_config()["array_api_dispatch"]:
        return

    attr = getattr(estimator, attribute)
    a_xp, _, a_device = get_namespace_and_device(attr)

    X_xp, _, X_device = get_namespace_and_device(X)

    if X_xp == a_xp and X_device == a_device:
        return

    if _is_numpy_namespace(a_xp) and _is_numpy_namespace(X_xp):
        # this condition is reached when either:
        # - `X` is array-like or sparse-matrix and the estimator was fitted with numpy
        # - `attr` is a sparse matrix and `X` is a numpy array
        # in which case devices are different (None vs "cpu") but
        # `check_same_namespace` should not raise
        return

    if X_device is None:
        type_name = "sparse array" if sp.issparse(X) else "array-like"
        msg = (
            f"Array namespace used during fit ({a_xp.__name__}) "
            f"is not compatible with the {type_name} input passed to {method}. "
            f"Only the NumPy namespace is compatible with {type_name} inputs."
        )
    elif X_xp != a_xp:
        msg = (
            f"Array namespaces used during fit ({a_xp.__name__}) "
            f"and {method} ({X_xp.__name__}) differ."
        )
    else:  # pragma: no cover
        msg = f"Devices used during fit ({a_device}) and {method} ({X_device}) differ."

    raise ValueError(
        f"Inputs passed to {estimator.__class__.__name__}.{method}() "
        "must use the same namespace and the same device as those passed to fit(). "
        f"{msg} "
        "You can move the estimator to the same namespace and device as X with: "
        "'from sklearn.utils._array_api import get_namespace_and_device, "
        "move_estimator_to; "
        "xp, _, device = get_namespace_and_device(X); "
        "estimator = move_estimator_to(estimator, xp, device)'"
    )


def _atol_for_type(dtype_or_dtype_name):
    """Return the absolute tolerance for a given numpy dtype."""
    if dtype_or_dtype_name is None:
        # If no dtype is specified when running tests for a given namespace, we
        # expect the same floating precision level as NumPy's default floating
        # point dtype.
        dtype_or_dtype_name = numpy.float64
    # Since pytest 9.2.0, pytest.approx rejects np.float32 as an absolute tolerance.
    return float(numpy.finfo(dtype_or_dtype_name).eps * 1000)


def indexing_dtype(xp):
    """Return a platform-specific integer dtype suitable for indexing.

    On 32-bit platforms, this will typically return int32 and int64 otherwise.

    Note: using dtype is recommended for indexing transient array
    datastructures. For long-lived arrays, such as the fitted attributes of
    estimators, it is instead recommended to use platform-independent int32 if
    we do not expect to index more 2B elements. Using fixed dtypes simplifies
    the handling of serialized models, e.g. to deploy a model fit on a 64-bit
    platform to a target 32-bit platform such as WASM/pyodide.
    """
    # Currently this is implemented with simple hack that assumes that
    # following "may be" statements in the Array API spec always hold:
    # > The default integer data type should be the same across platforms, but
    # > the default may vary depending on whether Python is 32-bit or 64-bit.
    # > The default array index data type may be int32 on 32-bit platforms, but
    # > the default should be int64 otherwise.
    # https://data-apis.org/array-api/latest/API_specification/data_types.html#default-data-types
    # TODO: once sufficiently adopted, we might want to instead rely on the
    # newer inspection API: https://github.com/data-apis/array-api/issues/640
    return xp.asarray(0).dtype


def _count_nonzero(X, axis=None, sample_weight=None, xp=None, device=None):
    """A variant of `sklearn.utils.sparsefuncs.count_nonzero` for the Array API.

    If the array `X` is sparse, and we are using the numpy namespace then we
    simply call the original function. This function only supports 2D arrays.
    """
    from sklearn.utils.sparsefuncs import count_nonzero

    xp, _ = get_namespace(X, sample_weight, xp=xp)
    if _is_numpy_namespace(xp) and sp.issparse(X):
        return count_nonzero(X, axis=axis, sample_weight=sample_weight)

    assert X.ndim == 2

    weights = xp.ones_like(X, device=device)
    if sample_weight is not None:
        sample_weight = xp.asarray(sample_weight, device=device)
        sample_weight = xp.reshape(sample_weight, (sample_weight.shape[0], 1))
        weights = xp.astype(weights, sample_weight.dtype) * sample_weight

    zero_scalar = xp.asarray(0, device=device, dtype=weights.dtype)
    return xp.sum(xp.where(X != 0, weights, zero_scalar), axis=axis)


def _modify_in_place_if_numpy(xp, func, *args, out=None, **kwargs):
    if _is_numpy_namespace(xp):
        func(*args, out=out, **kwargs)
    else:
        out = func(*args, **kwargs)
    return out


def _bincount(array, weights=None, minlength=0, xp=None):
    # TODO: update if bincount is ever adopted in a future version of the standard:
    # https://github.com/data-apis/array-api/issues/812
    xp, _ = get_namespace(array, xp=xp)
    if hasattr(xp, "bincount"):
        return xp.bincount(array, weights=weights, minlength=minlength)

    array_np = move_to(array, xp=numpy, device="cpu")
    if weights is not None:
        weights_np = move_to(weights, xp=numpy, device="cpu")
    else:
        weights_np = None
    bin_out = numpy.bincount(array_np, weights=weights_np, minlength=minlength)
    return xp.asarray(bin_out, device=array_device(array))


def _logsumexp(array, axis=None, xp=None):
    # TODO replace by scipy.special.logsumexp when
    # https://github.com/scipy/scipy/pull/22683 is part of a release.
    # The following code is strongly inspired and simplified from
    # scipy.special._logsumexp.logsumexp
    xp, _, device = get_namespace_and_device(array, xp=xp)
    axis = tuple(range(array.ndim)) if axis is None else axis

    supported_dtypes = supported_float_dtypes(xp, device=device)
    if array.dtype not in supported_dtypes:
        array = xp.asarray(array, dtype=supported_dtypes[0], device=device)

    array_max = xp.max(array, axis=axis, keepdims=True)
    index_max = array == array_max

    array = xp.asarray(array, copy=True)
    array[index_max] = -xp.inf
    i_max_dt = xp.astype(index_max, array.dtype)
    m = xp.sum(i_max_dt, axis=axis, keepdims=True, dtype=array.dtype)
    # Specifying device explicitly is the fix for https://github.com/scipy/scipy/issues/22680
    shift = xp.where(xp.isfinite(array_max), array_max, 0)
    exp = xp.exp(array - shift)
    s = xp.sum(exp, axis=axis, keepdims=True, dtype=exp.dtype)
    s = xp.where(s == 0, s, s / m)
    out = xp.log1p(s) + xp.log(m) + array_max
    out = xp.squeeze(out, axis=axis)
    out = out[()] if out.ndim == 0 else out

    return out


def _cholesky(covariance, xp):
    if _is_numpy_namespace(xp):
        return scipy.linalg.cholesky(covariance, lower=True)
    else:
        return xp.linalg.cholesky(covariance)


def _linalg_solve(cov_chol, eye_matrix, xp):
    if _is_numpy_namespace(xp):
        return scipy.linalg.solve_triangular(cov_chol, eye_matrix, lower=True)
    else:
        return xp.linalg.solve(cov_chol, eye_matrix)


def _matching_numpy_dtype(X, xp=None):
    xp, _, device = get_namespace_and_device(X, xp=xp)
    if _is_numpy_namespace(xp):
        return X.dtype

    dtypes_dict = xp.__array_namespace_info__().dtypes(device=device)
    reversed_dtypes_dict = {dtype: name for name, dtype in dtypes_dict.items()}
    dtype_name = reversed_dtypes_dict[X.dtype]
    return np_compat.__array_namespace_info__().dtypes()[dtype_name]


def _interp(x, xp, fp, left=None, right=None):
    """Partial port of `numpy.interp` for array API."""
    # TODO: Replace with `scipy.interpolate` once it supports array API:
    # https://scipy.github.io/devdocs/dev/api-dev/array_api_modules_tables/interpolate.html
    xp_ns, _, device = get_namespace_and_device(xp, fp)
    fp = move_to(fp, xp=xp_ns, device=device)

    if xp.ndim != 1 or fp.ndim != 1:
        raise ValueError("Data points must be 1-D sequences")
    if xp.shape[0] != fp.shape[0]:
        raise ValueError("fp and xp are not of the same length")

    x = xp_ns.asarray(x, device=device)

    # Complex floating-point dtypes are not supported. Here, we check `x`'s own dtype
    # before casting to the floating dtype below. Otherwise, a complex `x` will not
    # raise the `NotImplementedError`.
    for dtype_to_check in (xp.dtype, fp.dtype, x.dtype):
        if xp_ns.isdtype(dtype_to_check, "complex floating"):
            raise NotImplementedError(
                "Complex floating-point values are not supported by interp."
            )

    dtype = _find_matching_floating_dtype(xp, fp, xp=xp_ns)
    x = xp_ns.astype(x, dtype)

    # Match NumPy when `xp` or `fp` is empty
    if xp.shape[0] == 0 or fp.shape[0] == 0:
        if size(x) == 0:
            return x
        raise ValueError("array of sample points is empty")

    if _is_numpy_namespace(xp_ns):
        return xp_ns.interp(x, xp, fp, left, right)

    left_value = (
        fp[0] if left is None else xp_ns.asarray(left, dtype=dtype, device=device)
    )
    right_value = (
        fp[-1] if right is None else xp_ns.asarray(right, dtype=dtype, device=device)
    )

    # A single sample point has no interval to interpolate within.
    if xp.shape[0] == 1:
        return xp_ns.where(
            x < xp[0],
            left_value,
            xp_ns.where(x > xp[0], right_value, fp[0]),
        )

    # Clipping avoids out-of-bounds indexing when `x` is outside the range of `xp`.
    stop = xp_ns.clip(xp_ns.searchsorted(xp, x, side="right"), 1, xp.shape[0] - 1)
    x0 = xp[stop - 1]
    x1 = xp[stop]
    y0 = fp[stop - 1]
    y1 = fp[stop]
    denom = x1 - x0

    interp_y = xp_ns.where(
        x == x0,
        y0,
        xp_ns.where(x == x1, y1, y0 + (x - x0) * (y1 - y0) / denom),
    )

    interp_y = xp_ns.where(x < xp[0], left_value, interp_y)
    interp_y = xp_ns.where(x > xp[-1], right_value, interp_y)

    return interp_y


def _swapaxes(array, axis1, axis2, /, xp=None):
    xp, _ = get_namespace(array)
    if hasattr(xp, "swapaxes"):
        return xp.swapaxes(array, axis1, axis2)

    ndim = array.ndim
    a1 = axis1 if axis1 >= 0 else axis1 + ndim
    a2 = axis2 if axis2 >= 0 else axis2 + ndim
    axes = list(range(ndim))
    axes[a1], axes[a2] = axes[a2], axes[a1]
    return xp.permute_dims(array, axes=tuple(axes))


def _unravel_index(indices, shape, /, xp=None):
    # TODO: remove this and use the respective array-api-extra function when
    # version 0.11.1 is released.
    # https://data-apis.org/array-api-extra/generated/array_api_extra.unravel_index.html
    xp, _ = get_namespace(indices)
    if hasattr(xp, "unravel_index"):
        return xp.unravel_index(indices, shape)

    coordinates = []
    for dim in reversed(shape):
        coordinates.append(indices % dim)
        indices = indices // dim
    return tuple(reversed(coordinates))
