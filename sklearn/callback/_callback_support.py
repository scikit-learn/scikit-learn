# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import functools
import inspect
import sys
from collections import UserList
from contextlib import contextmanager

from sklearn import get_config
from sklearn.callback._base import AutoPropagatedCallbackMixin, FitCallback
from sklearn.callback._callback_context import CallbackContext
from sklearn.callback._progressbar import ProgressBar
from sklearn.utils import Bunch
from sklearn.utils._optional_dependencies import _RICH_AVAILABLE
from sklearn.utils.fixes import _IS_WASM
from sklearn.utils.metadata_routing import MetadataRouter, MethodMapping


def _callbacks_by_default():
    """Return the callbacks to attach by default to compatible estimators.

    Returns
    -------
    callbacks : list of callbacks
        A list with the callbacks to attach by default to estimators, it
        defaults to an empty list.
    """
    callbacks = []

    for cb in get_config().get("default_callbacks", []):
        # Do not use progress bars on WASM, in non-interactive environments, or if rich
        # is not available
        if (isinstance(cb, ProgressBar) or cb == "progressbar") and (
            _IS_WASM or not hasattr(sys, "ps1") or not _RICH_AVAILABLE
        ):
            continue
        if cb == "progressbar":
            cb = ProgressBar(min_duration=1)

        callbacks.append(cb)

    return callbacks


class MultiCallback(UserList):
    """A class wrapping the callback list, to make the metadata routing cleaner."""

    def get_metadata_routing(self):
        router = MetadataRouter(owner=self).add(
            **{f"callback_{i}": callback for i, callback in enumerate(self.data)},
            method_mapping=MethodMapping()
            .add(caller="on_fit_task_begin", callee="on_fit_task_begin")
            .add(caller="on_fit_task_end", callee="on_fit_task_end"),
        )
        return router


def validate_callbacks(callbacks):
    """Validate that callbacks inherit from `FitCallback` and implement valid hooks.

    Also check that the same callback instance is not provided multiple times.
    """
    for i, callback in enumerate(callbacks):
        callback_name = callback.__class__.__name__
        if callback in callbacks[i + 1 :]:
            raise ValueError(
                "The same instance was provided multiple times for the callback "
                f"{callback_name}. An instance can only be registered once."
            )

        if not isinstance(callback, FitCallback):
            raise TypeError(
                f"Callbacks must be instances of FitCallback. Got {callback_name}."
            )

        for hook_name in ("setup", "teardown", "on_fit_task_begin", "on_fit_task_end"):
            hook = getattr(callback, hook_name)
            params = list(inspect.signature(hook).parameters.values())

            positional = [
                p.name for p in params if p.kind not in (p.KEYWORD_ONLY, p.VAR_KEYWORD)
            ]
            expected_positional = ["estimator", "context"]
            if positional != expected_positional:
                raise TypeError(
                    f"Hook {hook_name!r} of the callback {callback_name} must have "
                    f"exactly the positional parameters {expected_positional}, got "
                    f"{positional}."
                )

            if hook_name in ("setup", "teardown"):
                if len(params) > 2:
                    raise TypeError(
                        f"The signature of the {hook_name!r} hook of the callback "
                        f"{callback_name} must be {hook_name}(self, estimator, context)"
                    )
                continue


class CallbackSupportMixin:
    """Mixin class to add callback support to an estimator.

    .. document the private method
    .. automethod:: _init_callback_context
    """

    def set_callbacks(self, *callbacks):
        """Set callbacks for the estimator.

        Parameters
        ----------
        *callbacks : callback instances
            The callbacks to set.

        Returns
        -------
        self : estimator instance
            The estimator instance itself.
        """
        validate_callbacks(callbacks)
        self.__dict__.pop("_skl_default_callbacks", None)
        return self._set_callbacks(callbacks)

    def _set_callbacks(self, callbacks):
        """set_callbacks without validation."""
        if callbacks:
            self._skl_callbacks = MultiCallback(list(callbacks))
        else:
            self.__dict__.pop("_skl_callbacks", None)

        return self

    def _init_callback_context(
        self, task_name="fit", task_id=0, max_subtasks=0, sequential_subtasks=True
    ):
        """Initialize the callback context for the estimator and setup its callbacks.

        This method should be called once, at the beginning of the fit method.

        It will only setup callbacks that are not propagated from a meta-estimator.

        Parameters
        ----------
        task_name : str, default="fit"
            The name of the root task.

        task_id : int, default=0
            Identifier for the root task.

        max_subtasks : int or None, default=0
            The maximum number of subtasks that can be children of the root task. None
            means the maximum number of subtasks is not known in advance. 0 means it's a
            leaf.

        sequential_subtasks : bool, default=True
            Whether the root context has sequential subtasks. If True, children contexts
            of the root context, created via `subcontext`, will have automatically
            assigned consecutive integer task_ids starting from 0.

        Returns
        -------
        callback_fit_ctx : CallbackContext
            The root callback context for the estimator.
        """
        # Setup callbacks. We store callbacks for which setup has started in order to
        # only tear those down after fit.
        self._skl_callbacks_to_teardown = []

        # Default callbacks are registered along with the other callbacks, but they are
        # re-evaluated from the configuration at each fit: the ones registered by a
        # previous fit, tracked in `_skl_default_callbacks`, are dropped first.
        # Callbacks propagated from a meta-estimator are kept, even if they are default
        # callbacks of the meta-estimator.
        previous_default_callbacks = getattr(self, "_skl_default_callbacks", [])
        propagated_callbacks = getattr(
            getattr(self, "_parent_callback_ctx", None), "_propagated_callbacks", []
        )
        registered_callbacks = [
            cb
            for cb in getattr(self, "_skl_callbacks", [])
            if cb not in previous_default_callbacks or cb in propagated_callbacks
        ]
        default_callbacks = [
            cb for cb in _callbacks_by_default() if cb not in registered_callbacks
        ]
        if hasattr(self, "_parent_callback_ctx"):
            default_callbacks = [
                cb
                for cb in default_callbacks
                if not isinstance(cb, AutoPropagatedCallbackMixin)
            ]
        # Default callbacks come first so that the explicitly registered ones take
        # precedence when the order matters, e.g. for the progress bar.
        if default_callbacks:
            self._skl_default_callbacks = default_callbacks
        else:
            self.__dict__.pop("_skl_default_callbacks", None)
        self._set_callbacks(default_callbacks + registered_callbacks)

        self._callback_fit_ctx = CallbackContext._from_estimator(
            estimator=self,
            task_name=task_name,
            task_id=task_id,
            max_subtasks=max_subtasks,
            sequential_subtasks=sequential_subtasks,
        )

        for callback in getattr(self, "_skl_callbacks", []):
            # Only call the setup hook of callbacks that are not propagated from a
            # meta-estimator.
            if not (
                isinstance(callback, AutoPropagatedCallbackMixin)
                and hasattr(self, "_parent_callback_ctx")
            ):
                self._skl_callbacks_to_teardown.append(callback)
                callback.setup(estimator=self, context=self._callback_fit_ctx)

        return self._callback_fit_ctx

    def _add_callback_routing(self, router, callers=("fit",)):
        """Utility method to add the routing to callbacks to the estimator's router.

        `callers` are the methods of the estimator that call the callback hooks. The
        `partial_fit` method is added if the estimator has one.
        """
        method_mapping = MethodMapping()
        for caller in callers:
            method_mapping.add(caller=caller, callee="on_fit_task_begin").add(
                caller=caller, callee="on_fit_task_end"
            )
        if hasattr(self, "partial_fit"):
            method_mapping.add(caller="partial_fit", callee="on_fit_task_begin").add(
                caller="partial_fit", callee="on_fit_task_end"
            )
        router.add(
            callback=getattr(self, "_skl_callbacks", MultiCallback()),
            method_mapping=method_mapping,
        )
        return router

    def get_metadata_routing(self):
        """Get metadata routing of this object.

        Please check :ref:`User Guide <metadata_routing>` on how the routing
        mechanism works.

        Returns
        -------
        routing : MetadataRouter
            A :class:`~sklearn.utils.metadata_routing.MetadataRouter` encapsulating
            routing information.
        """
        router = MetadataRouter(owner=self).add_self_request(self)
        return self._add_callback_routing(router)

    def _get_manual_callback_params(self, sample_weight):
        # TODO(slep006): remove when metadata routing is the only way
        """Build the shared callback params used when metadata routing is disabled.

        This is used to forward sample_weight to callback hooks that accept them even
        if metadata routing is disabled.

        This is the first of the two manual-routing steps. Pass the result to
        `_manual_routing` as the ``callback`` child::

            params = self._get_manual_callback_params(sample_weight)
            routed_params = _manual_routing({"callback": params})

        Parameters
        ----------
        sample_weight : array-like or None
            Sample weights passed to `fit`. ``None`` forwards nothing.

        Returns
        -------
        callback_params : dict
            ``{"on_fit_task_begin": params, "on_fit_task_end": params}``. ``params``
            is empty, or ``{"sample_weight": sample_weight}`` when some callback
            accepts it on that hook.
        """
        callback_params = {"on_fit_task_begin": Bunch(), "on_fit_task_end": Bunch()}
        if sample_weight is None:
            return callback_params
        for hook_name in ("on_fit_task_begin", "on_fit_task_end"):
            for cb in getattr(self, "_skl_callbacks", []):
                if cb._accept_sample_weight(hook_name):
                    callback_params[hook_name] = {"sample_weight": sample_weight}
                    break
        return callback_params


@contextmanager
def callback_management_context(estimator):
    """Context manager to manage callback lifecycle around estimator fit.

    The context manager is responsible for calling the callbacks `teardown` hook in a
    `try finally` block, which guarantees that callbacks teardown will always be called,
    whether the estimator's fit exits successfully or not.

    Parameters
    ----------
    estimator : estimator instance
        The estimator being fitted.

    Yields
    ------
    None.
    """
    try:
        yield
    finally:
        if hasattr(estimator, "_callback_fit_ctx"):
            teardown_errors = []
            for callback in estimator._skl_callbacks_to_teardown:
                try:
                    callback.teardown(
                        estimator=estimator, context=estimator._callback_fit_ctx
                    )
                except Exception as exc:
                    teardown_errors.append(exc)

            del estimator._skl_callbacks_to_teardown
            del estimator._callback_fit_ctx
            if len(teardown_errors) == 1:
                raise teardown_errors[0]
            if teardown_errors:
                raise ExceptionGroup(
                    "The following callback teardown errors occurred",
                    teardown_errors,
                )


def with_callbacks(method):
    """Decorator to run the method within a callback context manager.

    This decorator is responsible for calling the callbacks `teardown` hooks of
    callbacks in a `try finally` block, which guarantees that callbacks teardown will
    always be called, whether the estimator's method exits successfully or not.

    It will only teardown callbacks that are not propagated from a meta-estimator.

    Parameters
    ----------
    method : method
        The method to decorate.

    Returns
    -------
    decorated_method : method
        The decorated method.
    """

    @functools.wraps(method)
    def callback_managed_method(estimator, *args, **kwargs):
        with callback_management_context(estimator):
            return method(estimator, *args, **kwargs)

    return callback_managed_method
