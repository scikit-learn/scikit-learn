"""Global configuration state and functions for management"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import os
import threading
from contextlib import contextmanager as contextmanager

_global_config = {
    "assume_finite": bool(os.environ.get("SKLEARN_ASSUME_FINITE", False)),
    "working_memory": int(os.environ.get("SKLEARN_WORKING_MEMORY", 1024)),
    "print_changed_only": True,
    "display": "diagram",
    "pairwise_dist_chunk_size": int(
        os.environ.get("SKLEARN_PAIRWISE_DIST_CHUNK_SIZE", 256)
    ),
    "enable_cython_pairwise_dist": True,
    "array_api_dispatch": False,
    "transform_output": "default",
    "enable_metadata_routing": False,
    "enable_metadata_auto_requests": True,
    "skip_parameter_validation": False,
    "sparse_interface": "spmatrix",
    "default_callbacks": ("progressbar",),
}
_threadlocal = threading.local()


def _get_threadlocal_config():
    """Get a threadlocal **mutable** configuration. If the configuration
    does not exist, copy the default global configuration."""
    if not hasattr(_threadlocal, "global_config"):
        _threadlocal.global_config = _global_config.copy()
    return _threadlocal.global_config


def _validate_default_callbacks(callbacks):
    """Utility to validate the callbacks to be set as default callbacks."""
    from sklearn.callback._base import BaseCallback

    if not isinstance(callbacks, (tuple, list)):
        raise TypeError(
            "callbacks must be a tuple or list of callback instances or str, "
            f"got {type(callbacks).__name__} instead."
        )

    for i, cb in enumerate(callbacks):
        if isinstance(cb, str):
            is_valid = cb == "progressbar"
        else:
            # isinstance for a Protocol returns True for classes too.
            is_valid = isinstance(cb, BaseCallback) and not isinstance(cb, type)

        if not is_valid:
            raise ValueError(
                "Default callbacks must be callback instances or str in "
                f"['progressbar'], got {cb!r} instead."
            )

        if not isinstance(cb, str) and any(cb is other for other in callbacks[i + 1 :]):
            raise ValueError(
                "The same instance was provided multiple times for the callback "
                f"{cb.__class__.__name__}. An instance can only be registered once."
            )
    return tuple(callbacks)


def get_config():
    """Retrieve the current scikit-learn configuration.

    This reflects the effective global configurations as established by default upon
    library import, or modified via :func:`set_config` or :func:`config_context`.

    Returns
    -------
    config : dict
        Keys are parameter names that can be passed to :func:`set_config`.

    See Also
    --------
    config_context : Context manager for global scikit-learn configuration.
    set_config : Set global scikit-learn configuration.

    Examples
    --------
    >>> import sklearn
    >>> config = sklearn.get_config()
    >>> config.keys()
    dict_keys([...])
    """
    # Return a copy of the threadlocal configuration so that users will
    # not be able to modify the configuration with the returned dict.
    return _get_threadlocal_config().copy()


def set_config(
    assume_finite=None,
    working_memory=None,
    print_changed_only=None,
    display=None,
    pairwise_dist_chunk_size=None,
    enable_cython_pairwise_dist=None,
    array_api_dispatch=None,
    transform_output=None,
    enable_metadata_routing=None,
    enable_metadata_auto_requests=None,
    skip_parameter_validation=None,
    sparse_interface=None,
    default_callbacks=None,
):
    """Set global scikit-learn configuration.

    These settings control the behaviour of scikit-learn functions during a library
    usage session. Global configuration defaults (as described in the parameter list
    below) take effect when scikit-learn is imported.

    This function can be used to modify the global scikit-learn configuration at
    runtime. Passing `None` as an argument (the default) leaves the corresponding
    setting unchanged. This allows users to selectively update the global configuration
    values without affecting the others.

    Parameters
    ----------
    assume_finite : bool, default=None
        If True, validation for finiteness will be skipped,
        saving time, but leading to potential crashes. If
        False, validation for finiteness will be performed,
        avoiding error. Global default: False.

    working_memory : int, default=None
        If set, scikit-learn will attempt to limit the size of temporary arrays
        to this number of MiB (per job when parallelised), often saving both
        computation time and memory on expensive operations that can be
        performed in chunks. Global default: 1024.

    print_changed_only : bool, default=None
        If True, only the parameters that were set to non-default
        values will be printed when printing an estimator. For example,
        ``print(SVC())`` while True will only print 'SVC()' while the default
        behaviour would be to print 'SVC(C=1.0, cache_size=200, ...)' with
        all the non-changed parameters. Global default: True.

    display : {'text', 'diagram'}, default=None
        If 'diagram', estimators will be displayed as a diagram in a Jupyter
        lab or notebook context. If 'text', estimators will be displayed as
        text. Global default: 'diagram'.

    pairwise_dist_chunk_size : int, default=None
        The number of row vectors per chunk for the accelerated pairwise-
        distances reduction backend. Global default: 256 (suitable for most of
        modern laptops' caches and architectures).

        Intended for easier benchmarking and testing of scikit-learn internals.
        End users are not expected to benefit from customizing this configuration
        setting.

        .. versionadded:: 1.1

    enable_cython_pairwise_dist : bool, default=None
        Use the accelerated pairwise-distances reduction backend when
        possible. Global default: True.

        Intended for easier benchmarking and testing of scikit-learn internals.
        End users are not expected to benefit from customizing this configuration
        setting.

        .. versionadded:: 1.1

    array_api_dispatch : bool, default=None
        Use Array API dispatching when inputs follow the Array API standard.
        Global default: False.

        See the :ref:`User Guide <array_api>` for more details.

        .. versionadded:: 1.2

    transform_output : str, default=None
        Configure output of `transform` and `fit_transform`.

        Refer to the :ref:`user guide <df_output_transform>` for more details
        and :ref:`sphx_glr_auto_examples_miscellaneous_plot_set_output.py` for an
        example on how to use the API.

        - `"default"`: Default output format of a transformer
        - `"pandas"`: DataFrame output
        - `"polars"`: Polars output
        - `None`: Transform configuration is unchanged

        Global default: "default".

        .. versionadded:: 1.2
        .. versionadded:: 1.4
            `"polars"` option was added.

    enable_metadata_routing : bool, default=None
        Enable metadata routing. By default this feature is disabled.

        Refer to :ref:`metadata routing user guide <metadata_routing>` for more
        details.

        - `True`: Metadata routing is enabled
        - `False`: Metadata routing is disabled, use the old syntax.
        - `None`: Configuration is unchanged

        Global default: False.

        .. versionadded:: 1.3

    enable_metadata_auto_requests : bool, default=None
        Configure the auto metadata request policy.

        Consumer objects, i.e. estimators, splitters, and scorers, can automatically
        request metadata for convenience. Note that these are subject to change and
        stability guarantees applied to the rest of the scikit-learn API do not apply
        here. Set this to `False` to require explicit `set_{method}_request` calls.

        - `False`: auto-requests are not enabled
        - `True`: Metadata are requested per each consumer's internal policy
        - `None`: configuration is unchanged

        Global default: `True`.

        Refer to the :ref:`Metadata Routing User Guide
        <metadata_routing_auto_request_user>` for usage, and to
        :ref:`metadata_routing_auto_request` for the developer API.

        .. versionadded:: 1.10

    skip_parameter_validation : bool, default=None
        If `True`, disable the validation of the hyper-parameters' types and values in
        the fit method of estimators and for arguments passed to public helper
        functions. It can save time in some situations but can lead to low level
        crashes and exceptions with confusing error messages.
        Global default: False.

        Note that for data parameters, such as `X` and `y`, only type validation is
        skipped but validation with `check_array` will continue to run.

        .. versionadded:: 1.3

    sparse_interface : str, default="spmatrix"

        The sparse interface used for every sparse object that scikit-learn produces,
        e.g., function returns, estimator attributes, estimator properties, etc.

        - `"sparray"`: Return sparse as SciPy sparse array
        - `"spmatrix"`: Return sparse as SciPy sparse matrix

        .. versionadded:: 1.9

    default_callbacks : tuple of str or callback instances, default=None
        Default callbacks to attach to callback compatible estimators by default.
        Callback instances are shared by all estimators they are registered on. String
        values will generate a new callback instance with pre-defined parameters for
        each estimator.
        The possible string values are:

        - "progressbar": A :class:`~sklearn.callback.ProgressBar` with `min_duration=1`
            is generated.

        .. versionadded:: 1.10

    See Also
    --------
    config_context : Context manager for global scikit-learn configuration.
    get_config : Retrieve current values of the global configuration.

    Examples
    --------
    >>> from sklearn import set_config
    >>> set_config(display='diagram')  # doctest: +SKIP
    """
    local_config = _get_threadlocal_config()

    if assume_finite is not None:
        local_config["assume_finite"] = assume_finite
    if working_memory is not None:
        local_config["working_memory"] = working_memory
    if print_changed_only is not None:
        local_config["print_changed_only"] = print_changed_only
    if display is not None:
        local_config["display"] = display
    if pairwise_dist_chunk_size is not None:
        local_config["pairwise_dist_chunk_size"] = pairwise_dist_chunk_size
    if enable_cython_pairwise_dist is not None:
        local_config["enable_cython_pairwise_dist"] = enable_cython_pairwise_dist
    if array_api_dispatch is not None:
        from sklearn.utils._array_api import _check_array_api_dispatch

        _check_array_api_dispatch(array_api_dispatch)
        local_config["array_api_dispatch"] = array_api_dispatch
    if transform_output is not None:
        local_config["transform_output"] = transform_output
    if enable_metadata_routing is not None:
        local_config["enable_metadata_routing"] = enable_metadata_routing
    if enable_metadata_auto_requests is not None:
        local_config["enable_metadata_auto_requests"] = enable_metadata_auto_requests
    if skip_parameter_validation is not None:
        local_config["skip_parameter_validation"] = skip_parameter_validation
    if sparse_interface is not None:
        local_config["sparse_interface"] = sparse_interface
    if default_callbacks is not None:
        local_config["default_callbacks"] = _validate_default_callbacks(
            default_callbacks
        )


@contextmanager
def config_context(
    *,
    assume_finite=None,
    working_memory=None,
    print_changed_only=None,
    display=None,
    pairwise_dist_chunk_size=None,
    enable_cython_pairwise_dist=None,
    array_api_dispatch=None,
    transform_output=None,
    enable_metadata_routing=None,
    enable_metadata_auto_requests=None,
    skip_parameter_validation=None,
    sparse_interface=None,
    default_callbacks=None,
):
    """Context manager to temporarily change the global scikit-learn configuration.

    This context manager can be used to apply scikit-learn configuration changes within
    the scope of the with statement. Once the context exits, the global configuration is
    restored again.

    The default global configurations (which take effect when scikit-learn is imported)
    are defined below in the parameter list.

    Parameters
    ----------
    assume_finite : bool, default=None
        If True, validation for finiteness will be skipped,
        saving time, but leading to potential crashes. If
        False, validation for finiteness will be performed,
        avoiding error. If None, the existing configuration won't change.
        Global default: False.

    working_memory : int, default=None
        If set, scikit-learn will attempt to limit the size of temporary arrays
        to this number of MiB (per job when parallelised), often saving both
        computation time and memory on expensive operations that can be
        performed in chunks. If None, the existing configuration won't change.
        Global default: 1024.

    print_changed_only : bool, default=None
        If True, only the parameters that were set to non-default
        values will be printed when printing an estimator. For example,
        ``print(SVC())`` while True will only print 'SVC()', but would print
        'SVC(C=1.0, cache_size=200, ...)' with all the non-changed parameters
        when False. If None, the existing configuration won't change.
        Global default: True.

    display : {'text', 'diagram'}, default=None
        If 'diagram', estimators will be displayed as a diagram in a Jupyter
        lab or notebook context. If 'text', estimators will be displayed as
        text. If None, the existing configuration won't change.
        Global default: 'diagram'.

    pairwise_dist_chunk_size : int, default=None
        The number of row vectors per chunk for the accelerated pairwise-
        distances reduction backend. Global default: 256 (suitable for most of
        modern laptops' caches and architectures).

        Intended for easier benchmarking and testing of scikit-learn internals.
        End users are not expected to benefit from customizing this configuration
        setting.

        .. versionadded:: 1.1

    enable_cython_pairwise_dist : bool, default=None
        Use the accelerated pairwise-distances reduction backend when
        possible. Global default: True.

        Intended for easier benchmarking and testing of scikit-learn internals.
        End users are not expected to benefit from customizing this configuration
        setting.

        .. versionadded:: 1.1

    array_api_dispatch : bool, default=None
        Use Array API dispatching when inputs follow the Array API standard.
        Global default: False.

        See the :ref:`User Guide <array_api>` for more details.

        .. versionadded:: 1.2

    transform_output : str, default=None
        Configure output of `transform` and `fit_transform`.

        Refer to the :ref:`user guide <df_output_transform>` for more details
        and :ref:`sphx_glr_auto_examples_miscellaneous_plot_set_output.py` for an
        example on how to use the API.

        - `"default"`: Default output format of a transformer
        - `"pandas"`: DataFrame output
        - `"polars"`: Polars output
        - `None`: Transform configuration is unchanged

        Global default: "default".

        .. versionadded:: 1.2
        .. versionadded:: 1.4
            `"polars"` option was added.

    enable_metadata_routing : bool, default=None
        Enable metadata routing. By default this feature is disabled.

        Refer to :ref:`metadata routing user guide <metadata_routing>` for more
        details.

        - `True`: Metadata routing is enabled
        - `False`: Metadata routing is disabled, use the old syntax.
        - `None`: Configuration is unchanged

        Global default: False.

        .. versionadded:: 1.3

    enable_metadata_auto_requests : bool, default=None
        Configure the auto metadata request policy.

        Consumer objects, i.e. estimators, splitters, and scorers, can automatically
        request metadata for convenience. Note that these are subject to change and
        stability guarantees applied to the rest of the scikit-learn API do not apply
        here. Set this to `False` to require explicit `set_{method}_request` calls.

        - `False`: auto-requests are not enabled
        - `True`: Metadata are requested per each consumer's internal policy
        - `None`: configuration is unchanged

        Global default: `True`.

        Refer to the :ref:`Metadata Routing User Guide
        <metadata_routing_auto_request_user>` for usage, and to
        :ref:`metadata_routing_auto_request` for the developer API.

        .. versionadded:: 1.10

    skip_parameter_validation : bool, default=None
        If `True`, disable the validation of the hyper-parameters' types and values in
        the fit method of estimators and for arguments passed to public helper
        functions. It can save time in some situations but can lead to low level
        crashes and exceptions with confusing error messages.
        Global default: False.

        Note that for data parameters, such as `X` and `y`, only type validation is
        skipped but validation with `check_array` will continue to run.

        .. versionadded:: 1.3

    sparse_interface : str, default="spmatrix"

        The sparse interface used for every sparse object that scikit-learn produces,
        e.g., function returns, estimator attributes, estimator properties, etc.

        - `"sparray"`: Return sparse as SciPy sparse array
        - `"spmatrix"`: Return sparse as SciPy sparse matrix

        .. versionadded:: 1.8

    default_callbacks : tuple of str or callback instances, default=None
        Default callbacks to attach to callback compatible estimators by default.
        Callback instances are shared by all estimators they are registered on. String
        valued will generate a new callback instance with pre-defined parameters for
        each estimator.
        The possible string values are:

        - "progressbar": A :class:`~sklearn.callback.ProgressBar` with `min_duration=1`
            is generated.

        .. versionadded:: 1.10

    Yields
    ------
    None.

    See Also
    --------
    set_config : Set global scikit-learn configuration.
    get_config : Retrieve current values of the global configuration.

    Notes
    -----
    All settings, not just those presently modified, will be returned to
    their previous values when the context manager is exited.

    Examples
    --------
    >>> import sklearn
    >>> from sklearn.utils.validation import assert_all_finite
    >>> with sklearn.config_context(assume_finite=True):
    ...     assert_all_finite([float('nan')])
    >>> with sklearn.config_context(assume_finite=True):
    ...     with sklearn.config_context(assume_finite=False):
    ...         assert_all_finite([float('nan')])
    Traceback (most recent call last):
    ...
    ValueError: Input contains NaN...
    """
    old_config = get_config()
    set_config(
        assume_finite=assume_finite,
        working_memory=working_memory,
        print_changed_only=print_changed_only,
        display=display,
        pairwise_dist_chunk_size=pairwise_dist_chunk_size,
        enable_cython_pairwise_dist=enable_cython_pairwise_dist,
        array_api_dispatch=array_api_dispatch,
        transform_output=transform_output,
        enable_metadata_routing=enable_metadata_routing,
        enable_metadata_auto_requests=enable_metadata_auto_requests,
        skip_parameter_validation=skip_parameter_validation,
        sparse_interface=sparse_interface,
        default_callbacks=default_callbacks,
    )

    try:
        yield
    finally:
        set_config(**old_config)
