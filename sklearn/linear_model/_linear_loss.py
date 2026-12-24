"""
Loss functions for linear models with raw_prediction = X @ coef
"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import warnings

import numpy as np
from scipy import sparse

from sklearn.externals import array_api_compat
from sklearn.utils._array_api import (
    _add_to_diagonal,
    _is_numpy_namespace,
    _ravel,
    get_namespace,
    get_namespace_and_device,
    move_to,
)
from sklearn.utils._sparse import _align_api_if_sparse
from sklearn.utils.extmath import safe_sparse_dot, squared_norm


def sandwich_dot(X, W):
    """Compute the sandwich product X.T @ diag(W) @ X."""
    # TODO: This "sandwich product" is the main computational bottleneck for solvers
    # that use the full hessian matrix. Here, thread parallelism would pay-off the
    # most.
    # While a dedicated Cython routine could exploit the symmetry, it is very hard to
    # beat BLAS GEMM, even though the latter cannot exploit the symmetry.
    # For non-negative W, one could pay the price of taking square roots and implement
    #    sqrtWX = sqrt(W)[:, None] * X
    #    return sqrtWX.T @ sqrtWX
    # for which numpy detects the symmetry and uses BLAS SYRK under the hood. This was
    # tried in https://github.com/scikit-learn/scikit-learn/pull/35283: With a single
    # thread, SYRK is up to 1.8 times faster than GEMM. But for n_samples >> n_features,
    # SYRK scales much worse with the number of threads than GEMM (OpenBLAS and MKL),
    # resulting in slowdowns of a factor of 2 and more on multi-core machines.
    n_samples = X.shape[0]
    if sparse.issparse(X):
        return _align_api_if_sparse(
            safe_sparse_dot(
                X.T,
                sparse.dia_array((W, 0), shape=(n_samples, n_samples)) @ X,
                dense_output=True,
            )
        )
    else:
        # np.einsum may use less memory but the following, using BLAS matrix
        # multiplication (GEMM), is by far faster.
        WX = W[:, None] * X
        return X.T @ WX


class LinearModelLoss:
    """General class for loss functions with raw_prediction = X @ coef + intercept.

    Note that raw_prediction is also known as linear predictor.

    The loss is the average of per sample losses and includes a term for L1 and L2
    regularization::

        loss = 1 / s_sum * sum_i s_i loss(y_i, X_i @ coef + intercept)
               + 1/2 * l2_reg_strength * ||coef||_2^2
               + l1_reg_strength * ||coef||_1

    with sample weights s_i=1 if sample_weight=None and s_sum=sum_i s_i.
    Note that the L1 penalty is not taken into account for gradient and hessian.

    Gradient and hessian, for simplicity without intercept, are::

        gradient = 1 / s_sum * X.T @ loss.gradient + l2_reg_strength * coef
        hessian = 1 / s_sum * X.T @ diag(loss.hessian) @ X
                  + l2_reg_strength * identity

    The L1 penalty NEVER enters gradient or hessian, only loss.

    Conventions:
        if fit_intercept:
            n_dof =  n_features + 1
        else:
            n_dof = n_features

        if base_loss.is_multiclass:
            coef.shape = (n_classes, n_dof) or ravelled (n_classes * n_dof,)
        else:
            coef.shape = (n_dof,)

        The intercept term is at the end of the coef array:
        if base_loss.is_multiclass:
            if coef.shape (n_classes, n_dof):
                intercept = coef[:, -1]
            if coef.shape (n_classes * n_dof,)
                intercept = coef[n_classes * n_features:] = coef[(n_dof-1):]
            intercept.shape = (n_classes,)
        else:
            intercept = coef[-1]

        Shape of gradient follows shape of coef.
        gradient.shape = coef.shape

        But hessian (to make our lives simpler) are always 2-d:
        if base_loss.is_multiclass:
            hessian.shape = (n_classes * n_dof, n_classes * n_dof)
        else:
            hessian.shape = (n_dof, n_dof)

    Note: if coef has shape (n_classes * n_dof,), the classes are expected to be
    contiguous, i.e. the 2d-array can be reconstructed as

        coef.reshape((n_classes, -1), order="F")

    The option order="F" makes coef[:, i] contiguous. This, in turn, makes the
    coefficients without intercept, coef[:, :-1], contiguous and speeds up
    matrix-vector computations.

    Note: If the average loss per sample is wanted instead of the sum of the loss per
    sample, one can simply use a rescaled sample_weight such that
    sum(sample_weight) = 1.

    Parameters
    ----------
    base_loss : instance of class BaseLoss from sklearn._loss.
    fit_intercept : bool
    """

    def __init__(self, base_loss, fit_intercept):
        self.base_loss = base_loss
        self.fit_intercept = fit_intercept

    def init_zero_coef(self, X, dtype=None, xp=None, device=None):
        """Allocate coef of correct shape with zeros.

        Parameters:
        -----------
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.
        dtype : data-type, default=None
            Overrides the data type of coef. With dtype=None, coef will have the same
            dtype as X.
        xp : module, default=None
            Array API namespace used to allocate coef. With xp=None, the namespace
            of `self.base_loss` is used, `xp=None` selects numpy.
        device : device, default=None
            Device used to allocate coef. Only used together with an explicit
            `xp`. With `xp=None`, the device of `base_loss` is used.

        Returns
        -------
        coef : ndarray of shape (n_dof,) or (n_classes, n_dof)
            Coefficients of a linear model.
        """
        n_features = X.shape[1]
        n_classes = self.base_loss.n_classes
        if xp is None:
            xp, device = self.base_loss.xp, self.base_loss.device
        if xp is None:
            xp = array_api_compat.numpy
        if self.fit_intercept:
            n_dof = n_features + 1
        else:
            n_dof = n_features
        if self.base_loss.is_multiclass:
            if _is_numpy_namespace(xp):
                coef = np.zeros(shape=(n_classes, n_dof), dtype=dtype, order="F")
            else:
                # Needs to be F-contiguous which only numpy provides. We init a
                # ravelled array instead.
                coef = xp.zeros(shape=(n_classes * n_dof), dtype=dtype, device=device)
        else:
            coef = xp.zeros(shape=n_dof, dtype=dtype, device=device)
        return coef

    def weight_intercept(self, coef):
        """Helper function to get coefficients and intercept.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").

        Returns
        -------
        weights : ndarray of shape (n_features,) or (n_classes, n_features)
            Coefficients without intercept term.
        intercept : float or ndarray of shape (n_classes,)
            Intercept terms.
        """
        if not self.base_loss.is_multiclass:
            if self.fit_intercept:
                intercept = coef[-1]
                weights = coef[:-1]
            else:
                intercept = 0.0
                weights = coef
        else:
            # reshape to (n_classes, n_dof)
            if coef.ndim == 1:
                xp, _ = get_namespace(coef)
                if _is_numpy_namespace(xp):
                    weights = coef.reshape((self.base_loss.n_classes, -1), order="F")
                else:
                    weights = xp.reshape(coef, (-1, self.base_loss.n_classes)).T
            else:
                weights = coef
            if self.fit_intercept:
                intercept = weights[:, -1]
                weights = weights[:, :-1]
            else:
                intercept = 0.0

        return weights, intercept

    def weight_intercept_raw(self, coef, X):
        """Helper function to get coefficients, intercept and raw_prediction.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.

        Returns
        -------
        weights : ndarray of shape (n_features,) or (n_classes, n_features)
            Coefficients without intercept term.
        intercept : float or ndarray of shape (n_classes,)
            Intercept terms.
        raw_prediction : ndarray of shape (n_samples,) or \
            (n_samples, n_classes)
        """
        weights, intercept = self.weight_intercept(coef)
        xp, _, device = get_namespace_and_device(X)

        # The `weights` and `intercept` are only converted internally to the
        # array API because the relevant `scipy.optimize` functions do not
        # currently support the array API and we have to ensure that the final
        # values returned to the respective `scipy.optimize` function are in
        # the `numpy` namespace. This happens for solver="lbfgs".
        weights_xp = xp.asarray(weights, dtype=X.dtype, device=device)
        intercept_xp = xp.asarray(intercept, dtype=X.dtype, device=device)
        if not self.base_loss.is_multiclass:
            raw_prediction = X @ weights_xp + intercept_xp
        else:
            # weights has shape (n_classes, n_dof)
            raw_prediction = X @ weights_xp.T + intercept_xp

        return weights, intercept, raw_prediction

    def l1_penalty(self, weights, l1_reg_strength):
        """Compute L1 penalty term: l1_reg_strength * ||w||_1."""
        # TODO(numpy 2.0): use np.linalg.vector_norm
        if weights.ndim == 1:
            norm1_w = np.linalg.norm(weights, ord=1)
        else:
            norm1_w = np.sum(np.abs(weights))
        return float(l1_reg_strength * norm1_w)

    def l2_penalty(self, weights, l2_reg_strength):
        """Compute L2 penalty term l2_reg_strength / 2 * ||w||_2^2."""
        norm2_w = weights @ weights if weights.ndim == 1 else squared_norm(weights)
        return float(0.5 * l2_reg_strength * norm2_w)

    def loss(
        self,
        coef,
        X,
        y,
        sample_weight=None,
        l1_reg_strength=0.0,
        l2_reg_strength=0.0,
        n_threads=1,
        raw_prediction=None,
    ):
        """Compute the loss as weighted average over point-wise losses.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.
        y : contiguous array of shape (n_samples,)
            Observed, true target values.
        sample_weight : None or contiguous array of shape (n_samples,), default=None
            Sample weights.
        l1_reg_strength : float, default=0.0
            L1 regularization strength
        l2_reg_strength : float, default=0.0
            L2 regularization strength
        n_threads : int, default=1
            Number of OpenMP threads to use.
        raw_prediction : C-contiguous array of shape (n_samples,) or array of \
            shape (n_samples, n_classes)
            Raw prediction values (in link space). If provided, these are used. If
            None, then raw_prediction = X @ coef + intercept is calculated.

        Returns
        -------
        loss : float
            Weighted average of losses per sample, plus penalty.
        """
        n_samples = X.shape[0]
        if raw_prediction is None:
            weights, intercept, raw_prediction = self.weight_intercept_raw(coef, X)
        else:
            weights, intercept = self.weight_intercept(coef)

        loss = self.base_loss.loss(
            y_true=y,
            raw_prediction=raw_prediction,
            sample_weight=sample_weight,
            n_threads=n_threads,
        )
        xp, _ = get_namespace(X, y, sample_weight)
        sw_sum = n_samples if sample_weight is None else xp.sum(sample_weight)
        loss = float(xp.sum(loss) / sw_sum)

        if l1_reg_strength > 0:
            loss += self.l1_penalty(weights, l1_reg_strength)
        if l2_reg_strength > 0:
            loss += self.l2_penalty(weights, l2_reg_strength)
        return loss

    def loss_gradient(
        self,
        coef,
        X,
        y,
        sample_weight=None,
        l1_reg_strength=0.0,
        l2_reg_strength=0.0,
        n_threads=1,
        raw_prediction=None,
    ):
        """Computes the sum of loss and gradient w.r.t. coef.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.
        y : contiguous array of shape (n_samples,)
            Observed, true target values.
        sample_weight : None or contiguous array of shape (n_samples,), default=None
            Sample weights.
        l1_reg_strength : float, default=0.0
            L1 regularization strength
        l2_reg_strength : float, default=0.0
            L2 regularization strength
        n_threads : int, default=1
            Number of OpenMP threads to use.
        raw_prediction : C-contiguous array of shape (n_samples,) or array of \
            shape (n_samples, n_classes)
            Raw prediction values (in link space). If provided, these are used. If
            None, then raw_prediction = X @ coef + intercept is calculated.

        Returns
        -------
        loss : float
            Weighted average of losses per sample, plus penalty.

        gradient : ndarray of shape coef.shape
             The gradient of the loss.
        """
        (n_samples, n_features), n_classes = X.shape, self.base_loss.n_classes
        n_dof = n_features + int(self.fit_intercept)

        if raw_prediction is None:
            weights, intercept, raw_prediction = self.weight_intercept_raw(coef, X)
        else:
            weights, intercept = self.weight_intercept(coef)

        loss, grad_pointwise = self.base_loss.loss_gradient(
            y_true=y,
            raw_prediction=raw_prediction,
            sample_weight=sample_weight,
            n_threads=n_threads,
        )
        xp, _ = get_namespace(X, y, sample_weight)
        sw_sum = n_samples if sample_weight is None else xp.sum(sample_weight)
        loss = float(xp.sum(loss) / sw_sum)
        if l1_reg_strength > 0:
            loss += self.l1_penalty(weights, l1_reg_strength)
        if l2_reg_strength > 0:
            loss += self.l2_penalty(weights, l2_reg_strength)

        grad_pointwise /= sw_sum

        # L-BFGS passes NumPy coefficients and needs a NumPy gradient. Newton
        # passes backend-native coefficients and can keep the gradient on device.
        coef_xp, _ = get_namespace(coef)
        if not _is_numpy_namespace(coef_xp):
            return loss, self._assemble_gradient(
                coef, X, grad_pointwise, weights, l2_reg_strength, xp
            )

        if not self.base_loss.is_multiclass:
            grad = np.empty_like(coef, dtype=weights.dtype)
            X_grad = X.T @ grad_pointwise
            grad[:n_features] = (
                move_to(X_grad, xp=np, device="cpu") + l2_reg_strength * weights
            )
            if self.fit_intercept:
                grad[-1] = xp.sum(grad_pointwise)
        else:
            grad = np.empty((n_classes, n_dof), dtype=weights.dtype, order="F")
            # grad_pointwise.shape = (n_samples, n_classes)
            grad_X = grad_pointwise.T @ X
            grad[:, :n_features] = (
                move_to(grad_X, xp=np, device="cpu") + l2_reg_strength * weights
            )
            if self.fit_intercept:
                grad[:, -1] = move_to(
                    xp.sum(grad_pointwise, axis=0), xp=np, device="cpu"
                )
            if coef.ndim == 1:
                grad = grad.ravel(order="F")

        return loss, grad

    def _assemble_gradient(self, coef, X, grad_pointwise, weights, l2_reg_strength, xp):
        if not self.base_loss.is_multiclass:
            grad = xp.empty_like(coef, dtype=weights.dtype)
            grad[: X.shape[1]] = X.T @ grad_pointwise + l2_reg_strength * weights
            if self.fit_intercept:
                grad[-1] = xp.sum(grad_pointwise)
            return grad

        grad = grad_pointwise.T @ X + l2_reg_strength * weights
        if self.fit_intercept:
            grad = xp.concat((grad, xp.sum(grad_pointwise, axis=0)[:, None]), axis=1)
        return _ravel(grad.T, xp=xp) if coef.ndim == 1 else grad

    # Note: From here on, l1_reg_strength is unused. But we still want to ensure the
    # same function signature across all related functions.
    def gradient(
        self,
        coef,
        X,
        y,
        sample_weight=None,
        l1_reg_strength=0.0,
        l2_reg_strength=0.0,
        n_threads=1,
        raw_prediction=None,
    ):
        """Computes the gradient w.r.t. coef.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.
        y : contiguous array of shape (n_samples,)
            Observed, true target values.
        sample_weight : None or contiguous array of shape (n_samples,), default=None
            Sample weights.
        l1_reg_strength : float, default=0.0
            Unused L1 regularization strength.
        l2_reg_strength : float, default=0.0
            L2 regularization strength
        n_threads : int, default=1
            Number of OpenMP threads to use.
        raw_prediction : C-contiguous array of shape (n_samples,) or array of \
            shape (n_samples, n_classes)
            Raw prediction values (in link space). If provided, these are used. If
            None, then raw_prediction = X @ coef + intercept is calculated.

        Returns
        -------
        gradient : ndarray of shape coef.shape
             The gradient of the loss.
        """
        (n_samples, n_features), n_classes = X.shape, self.base_loss.n_classes
        n_dof = n_features + int(self.fit_intercept)

        if raw_prediction is None:
            weights, intercept, raw_prediction = self.weight_intercept_raw(coef, X)
        else:
            weights, intercept = self.weight_intercept(coef)

        grad_pointwise = self.base_loss.gradient(
            y_true=y,
            raw_prediction=raw_prediction,
            sample_weight=sample_weight,
            n_threads=n_threads,
        )
        xp, _, device = get_namespace_and_device(X, y, sample_weight)
        sw_sum = n_samples if sample_weight is None else xp.sum(sample_weight)
        grad_pointwise /= sw_sum

        if not _is_numpy_namespace(xp):
            return self._assemble_gradient(
                coef, X, grad_pointwise, weights, l2_reg_strength, xp
            )
        if not self.base_loss.is_multiclass:
            grad = xp.empty_like(coef, dtype=weights.dtype, device=device)
            grad[:n_features] = X.T @ grad_pointwise + l2_reg_strength * weights
            if self.fit_intercept:
                grad[-1] = xp.sum(grad_pointwise)
            return grad

        grad = np.empty((n_classes, n_dof), dtype=weights.dtype, order="F")
        grad[:, :n_features] = grad_pointwise.T @ X + l2_reg_strength * weights
        if self.fit_intercept:
            grad[:, -1] = xp.sum(grad_pointwise, axis=0)
        return grad.ravel(order="F") if coef.ndim == 1 else grad

    def gradient_hessian(
        self,
        coef,
        X,
        y,
        sample_weight=None,
        l1_reg_strength=0.0,
        l2_reg_strength=0.0,
        n_threads=1,
        gradient_out=None,
        hessian_out=None,
        grad_pointwise_out=None,
        hess_pointwise_out=None,
        raw_prediction=None,
    ):
        """Computes gradient and hessian w.r.t. coef.

        Output buffers are only supported for NumPy inputs.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.
        y : contiguous array of shape (n_samples,)
            Observed, true target values.
        sample_weight : None or contiguous array of shape (n_samples,), default=None
            Sample weights.
        l1_reg_strength : float, default=0.0
            Unused L1 regularization strength.
        l2_reg_strength : float, default=0.0
            L2 regularization strength
        n_threads : int, default=1
            Number of OpenMP threads to use.
        gradient_out : None or ndarray of shape coef.shape
            A location into which the gradient is stored. If None, a new array
            might be created.
        hessian_out : None or ndarray of shape (n_dof, n_dof) or \
            (n_classes * n_dof, n_classes * n_dof)
            A location into which the hessian is stored. If None, a new array
            might be created.
        grad_pointwise_out : None or ndarray of shape (n_samples,) or
            (n_samples, n_classes)
            Array into which the pointwise gradients are written.
        hess_pointwise_out : None or ndarray of shape (n_samples,) or
            (n_samples, n_classes)
            Array into which the pointwise hessians are written. For the multinomial
            loss, it is not the hessians but the predicted probabilities.
        raw_prediction : C-contiguous array of shape (n_samples,) or array of \
            shape (n_samples, n_classes)
            Raw prediction values (in link space). If provided, these are used. If
            None, then raw_prediction = X @ coef + intercept is calculated.

        Returns
        -------
        gradient : ndarray of shape coef.shape
             The gradient of the loss.

        hessian : array of shape (n_dof, n_dof) or \
            (n_classes * n_dof, n_classes * n_dof), or None
            Hessian matrix. For non-NumPy inputs, None is returned if
            hessian_warning is True.

        hessian_warning : bool
            True for single-output losses if the weighted average of
            ``curvature <= 0`` exceeds 0.25 after normalization.
        """
        (n_samples, n_features), n_classes = X.shape, self.base_loss.n_classes
        n_dof = n_features + int(self.fit_intercept)
        if raw_prediction is None:
            weights, intercept, raw_prediction = self.weight_intercept_raw(coef, X)
        else:
            weights, intercept = self.weight_intercept(coef)
        xp, _, device = get_namespace_and_device(X)
        if not _is_numpy_namespace(xp):
            if any(
                out is not None
                for out in (
                    gradient_out,
                    hessian_out,
                    grad_pointwise_out,
                    hess_pointwise_out,
                )
            ):
                raise ValueError("Output buffers are only supported for NumPy inputs.")
            return self._gradient_hessian_array_api(
                coef,
                X,
                y,
                sample_weight,
                l2_reg_strength,
                raw_prediction,
                weights,
                xp,
                device,
            )

        sw_sum = n_samples if sample_weight is None else np.sum(sample_weight)

        # Allocate gradient.
        if gradient_out is None:
            grad = np.empty_like(coef, dtype=weights.dtype, order="F")
        elif gradient_out.shape != coef.shape:
            raise ValueError(
                f"gradient_out is required to have shape coef.shape = {coef.shape}; "
                f"got {gradient_out.shape}."
            )
        elif self.base_loss.is_multiclass and not gradient_out.flags.f_contiguous:
            raise ValueError("gradient_out must be F-contiguous.")
        else:
            grad = gradient_out
        # Allocate hessian.
        n = coef.size  # for multinomial this equals n_dof * n_classes
        if hessian_out is None:
            hess = np.empty((n, n), dtype=weights.dtype)
        elif hessian_out.shape != (n, n):
            raise ValueError(
                f"hessian_out is required to have shape ({n, n}); got "
                f"{hessian_out.shape=}."
            )
        elif self.base_loss.is_multiclass and (
            not hessian_out.flags.c_contiguous and not hessian_out.flags.f_contiguous
        ):
            raise ValueError("hessian_out must be contiguous.")
        else:
            hess = hessian_out

        if not self.base_loss.is_multiclass:
            grad_pointwise, hess_pointwise = self.base_loss.gradient_hessian(
                y_true=y,
                raw_prediction=raw_prediction,
                sample_weight=sample_weight,
                gradient_out=grad_pointwise_out,
                hessian_out=hess_pointwise_out,
                n_threads=n_threads,
            )
            grad_pointwise /= sw_sum
            hess_pointwise /= sw_sum

            # For non-canonical link functions and far away from the optimum, the
            # pointwise hessian can be negative. We take care that 75% of the hessian
            # entries are positive.
            hessian_warning = (
                np.average(hess_pointwise <= 0, weights=sample_weight) > 0.25
            )
            hess_pointwise = np.abs(hess_pointwise)

            grad[:n_features] = X.T @ grad_pointwise + l2_reg_strength * weights
            if self.fit_intercept:
                grad[-1] = grad_pointwise.sum()

            if hessian_warning:
                # Exit early without computing the hessian.
                return grad, hess, hessian_warning

            hess[:n_features, :n_features] = sandwich_dot(X, hess_pointwise)

            if l2_reg_strength > 0:
                # The L2 penalty enters the Hessian on the diagonal only. To add those
                # terms, we use a flattened view of the array.
                order = "C" if hess.flags.c_contiguous else "F"
                hess.reshape(-1, order=order)[: (n_features * n_dof) : (n_dof + 1)] += (
                    l2_reg_strength
                )

            if self.fit_intercept:
                # With intercept included as added column to X, the hessian becomes
                # hess = (X, 1)' @ diag(h) @ (X, 1)
                #      = (X' @ diag(h) @ X, X' @ h)
                #        (           h @ X, sum(h))
                # The left upper part has already been filled, it remains to compute
                # the last row and the last column.
                Xh = X.T @ hess_pointwise
                hess[:-1, -1] = Xh
                hess[-1, :-1] = Xh
                hess[-1, -1] = hess_pointwise.sum()
        else:
            # Here we may safely assume HalfMultinomialLoss aka categorical
            # cross-entropy.
            # HalfMultinomialLoss computes only the diagonal part of the hessian, i.e.
            # diagonal in the classes. Here, we want the full hessian. Therefore, we
            # call gradient_proba.
            grad_pointwise, proba = self.base_loss.gradient_proba(
                y_true=y,
                raw_prediction=raw_prediction,
                sample_weight=sample_weight,
                gradient_out=grad_pointwise_out,
                proba_out=hess_pointwise_out,
                n_threads=n_threads,
            )
            grad_pointwise /= sw_sum
            grad = grad.reshape((n_classes, n_dof), order="F")
            grad[:, :n_features] = grad_pointwise.T @ X + l2_reg_strength * weights
            if self.fit_intercept:
                grad[:, -1] = grad_pointwise.sum(axis=0)
            if coef.ndim == 1:
                grad = grad.ravel(order="F")

            # The full hessian matrix, i.e. not only the diagonal part, dropping most
            # indices, is given by:
            #
            #   hess = X' @ h @ X
            #
            # Here, h is a priori a 4-dimensional matrix of shape
            # (n_samples, n_samples, n_classes, n_classes). It is diagonal its first
            # two dimensions (the ones with n_samples), i.e. it is
            # effectively a 3-dimensional matrix (n_samples, n_classes, n_classes).
            #
            #   h = diag(p) - p' p
            #
            # or with indices k and l for classes
            #
            #   h_kl = p_k * delta_kl - p_k * p_l
            #
            # with p_k the (predicted) probability for class k. Only the dimension in
            # n_samples multiplies with X.
            # For 3 classes and n_samples = 1, this looks like ("@" is a bit misused
            # here):
            #
            #   hess = X' @ (h00 h10 h20) @ X
            #               (h10 h11 h12)
            #               (h20 h12 h22)
            #        = (X' @ diag(h00) @ X, X' @ diag(h10), X' @ diag(h20))
            #          (X' @ diag(h10) @ X, X' @ diag(h11), X' @ diag(h12))
            #          (X' @ diag(h20) @ X, X' @ diag(h12), X' @ diag(h22))
            #
            # Now coef of shape (n_classes * n_dof) is contiguous in n_classes.
            # Therefore, we want the hessian to follow this convention, too, i.e.
            #     hess[:n_classes, :n_classes] = (x0' @ h00 @ x0, x0' @ h10 @ x0, ..)
            #                                    (x0' @ h10 @ x0, x0' @ h11 @ x0, ..)
            #                                    (x0' @ h20 @ x0, x0' @ h12 @ x0, ..)
            # is the first feature, x0, for all classes. In our implementation, we
            # still want to take advantage of BLAS "X.T @ X". Therefore, we have some
            # index/slicing battle to fight.
            if sample_weight is not None:
                sw = sample_weight / sw_sum
            else:
                sw = 1.0 / sw_sum

            for k in range(n_classes):
                # Diagonal terms (in classes) hess_kk.
                # Note that this also writes to some of the lower triangular part.
                h = proba[:, k] * (1 - proba[:, k]) * sw
                hess[
                    k : n_classes * n_features : n_classes,
                    k : n_classes * n_features : n_classes,
                ] = sandwich_dot(X, h)
                if self.fit_intercept:
                    # See above in the non multiclass case.
                    Xh = X.T @ h
                    hess[
                        k : n_classes * n_features : n_classes,
                        n_classes * n_features + k,
                    ] = Xh
                    hess[
                        n_classes * n_features + k,
                        k : n_classes * n_features : n_classes,
                    ] = Xh
                    hess[n_classes * n_features + k, n_classes * n_features + k] = (
                        h.sum()
                    )
                # Off diagonal terms (in classes) hess_kl.
                for l in range(k + 1, n_classes):
                    # Upper triangle (in classes).
                    h = -proba[:, k] * proba[:, l] * sw
                    hess[
                        k : n_classes * n_features : n_classes,
                        l : n_classes * n_features : n_classes,
                    ] = sandwich_dot(X, h)
                    if self.fit_intercept:
                        Xh = X.T @ h
                        hess[
                            k : n_classes * n_features : n_classes,
                            n_classes * n_features + l,
                        ] = Xh
                        hess[
                            n_classes * n_features + k,
                            l : n_classes * n_features : n_classes,
                        ] = Xh
                        hess[n_classes * n_features + k, n_classes * n_features + l] = (
                            h.sum()
                        )
                    # Fill lower triangle (in classes).
                    hess[l::n_classes, k::n_classes] = hess[k::n_classes, l::n_classes]

            if l2_reg_strength > 0:
                # See above in the non multiclass case.
                order = "C" if hess.flags.c_contiguous else "F"
                hess.reshape(-1, order=order)[
                    : (n_classes**2 * n_features * n_dof) : (n_classes * n_dof + 1)
                ] += l2_reg_strength

            # The pointwise hessian is always non-negative for the multinomial loss.
            hessian_warning = False

        return grad, hess, hessian_warning

    def _gradient_hessian_array_api(
        self,
        coef,
        X,
        y,
        sample_weight,
        l2_reg_strength,
        raw_prediction,
        weights,
        xp,
        device,
    ):
        weight_sum = X.shape[0] if sample_weight is None else xp.sum(sample_weight)
        if self.base_loss.is_multiclass:
            grad_pointwise, probabilities = self.base_loss.gradient_proba(
                y_true=y, raw_prediction=raw_prediction, sample_weight=sample_weight
            )
            grad = self._assemble_gradient(
                coef, X, grad_pointwise / weight_sum, weights, l2_reg_strength, xp
            )
            hess = self._multinomial_hessian_array_api(
                X, probabilities, sample_weight, weight_sum, l2_reg_strength, xp, device
            )
            return grad, hess, False

        grad_pointwise, curvature = self.base_loss.gradient_hessian(
            y_true=y, raw_prediction=raw_prediction, sample_weight=sample_weight
        )
        grad = self._assemble_gradient(
            coef, X, grad_pointwise / weight_sum, weights, l2_reg_strength, xp
        )

        # A negative weight sum reverses the sign of the pointwise curvature.
        curvature = curvature / weight_sum
        nonpositive = xp.astype(curvature <= 0, X.dtype)
        if sample_weight is not None:
            nonpositive = nonpositive * sample_weight
        if xp.sum(nonpositive) / weight_sum > 0.25:
            return grad, None, True

        curvature = xp.abs(curvature)
        hess = sandwich_dot(X, curvature)
        if l2_reg_strength > 0:
            _add_to_diagonal(hess, l2_reg_strength, xp)
        if self.fit_intercept:
            cross = X.T @ curvature
            last_row = xp.concat((cross, xp.reshape(xp.sum(curvature), (1,))))
            hess = xp.concat(
                (xp.concat((hess, cross[:, None]), axis=1), last_row[None, :]),
                axis=0,
            )
        return grad, hess, False

    def _multinomial_hessian_array_api(
        self, X, probabilities, sample_weight, weight_sum, l2_reg_strength, xp, device
    ):
        design = X
        if self.fit_intercept:
            ones = xp.ones((X.shape[0], 1), dtype=X.dtype, device=device)
            design = xp.concat((X, ones), axis=1)
        n_classes = probabilities.shape[1]
        weighted_probabilities = probabilities / weight_sum
        if sample_weight is not None:
            weighted_probabilities = weighted_probabilities * sample_weight[:, None]

        # Each block is a weighted Gram matrix of the design. For classes k and l,
        # the weights are w * p_k * (delta_kl - p_l) / sum(w).
        blocks = []
        for k in range(n_classes):
            row = []
            for l in range(n_classes):
                if l < k:
                    block = blocks[l][k]
                else:
                    curvature = weighted_probabilities[:, k] * (
                        (1 if k == l else 0) - probabilities[:, l]
                    )
                    block = sandwich_dot(design, curvature)
                row.append(block)
            blocks.append(row)
        # Stack as (feature, class, feature, class) so flattening each axis
        # pair matches the coefficient order, with class varying fastest.
        hess = xp.stack([xp.stack(row, axis=2) for row in blocks], axis=1)
        size = design.shape[1] * n_classes
        hess = xp.reshape(hess, (size, size))
        if l2_reg_strength > 0:
            penalty = xp.full((size,), l2_reg_strength, dtype=X.dtype, device=device)
            if self.fit_intercept:
                penalty[-n_classes:] = 0
            _add_to_diagonal(hess, penalty, xp)
        return hess

    def gradient_hessian_product(
        self,
        coef,
        X,
        y,
        sample_weight=None,
        l1_reg_strength=0.0,
        l2_reg_strength=0.0,
        n_threads=1,
    ):
        """Computes gradient and hessp (hessian product function) w.r.t. coef.

        Parameters
        ----------
        coef : ndarray of shape (n_dof,), (n_classes, n_dof) or (n_classes * n_dof,)
            Coefficients of a linear model.
            If shape (n_classes * n_dof,), the classes of one feature are contiguous,
            i.e. one reconstructs the 2d-array via
            coef.reshape((n_classes, -1), order="F").
        X : {array-like, sparse matrix} of shape (n_samples, n_features)
            Training data.
        y : contiguous array of shape (n_samples,)
            Observed, true target values.
        sample_weight : None or contiguous array of shape (n_samples,), default=None
            Sample weights.
        l1_reg_strength : float, default=0.0
            Unused L1 regularization strength.
        l2_reg_strength : float, default=0.0
            L2 regularization strength
        n_threads : int, default=1
            Number of OpenMP threads to use.

        Returns
        -------
        gradient : ndarray of shape coef.shape
             The gradient of the loss.

        hessp : callable
            Function that takes in a vector input of shape of gradient and
            and returns matrix-vector product with hessian.
        """
        (n_samples, n_features), n_classes = X.shape, self.base_loss.n_classes
        n_dof = n_features + int(self.fit_intercept)
        weights, intercept, raw_prediction = self.weight_intercept_raw(coef, X)
        xp, _, device = get_namespace_and_device(X, y, sample_weight)
        is_numpy_ns = _is_numpy_namespace(xp)
        sw_sum = n_samples if sample_weight is None else xp.sum(sample_weight)

        if not self.base_loss.is_multiclass:
            grad_pointwise, hess_pointwise = self.base_loss.gradient_hessian(
                y_true=y,
                raw_prediction=raw_prediction,
                sample_weight=sample_weight,
                n_threads=n_threads,
            )
            grad_pointwise /= sw_sum
            hess_pointwise /= sw_sum
            grad = xp.empty_like(coef, dtype=weights.dtype)
            grad[:n_features] = X.T @ grad_pointwise + l2_reg_strength * weights
            if self.fit_intercept:
                grad[-1] = xp.sum(grad_pointwise)

            # Precompute as much as possible: hX, hX_sum and hessian_sum
            hessian_sum = xp.sum(hess_pointwise)
            if sparse.issparse(X):
                hX = (
                    sparse.dia_array((hess_pointwise, 0), shape=(n_samples, n_samples))
                    @ X
                )
            else:
                hX = hess_pointwise[:, None] * X

            if self.fit_intercept:
                # Calculate the double derivative with respect to the intercept.
                if sparse.issparse(X):
                    # Note: In case hX is sparse, hX.sum is a matrix object.
                    hX_sum = xp.asarray(hX.sum(axis=0))
                else:
                    hX_sum = xp.sum(hX, axis=0)

            # With intercept included and l2_reg_strength = 0, hessp returns
            # res = (X, 1)' @ diag(h) @ (X, 1) @ s
            #     = (X, 1)' @ (hX @ s[:n_features], sum(h) * s[-1])
            # res[:n_features] = X' @ hX @ s[:n_features] + sum(h) * s[-1]
            # res[-1] = 1' @ hX @ s[:n_features] + sum(h) * s[-1]
            def hessp(s):
                ret = xp.empty_like(s)
                if sparse.issparse(X):
                    ret[:n_features] = X.T @ (hX @ s[:n_features])
                else:
                    if is_numpy_ns:
                        ret[:n_features] = np.linalg.multi_dot(
                            [X.T, hX, s[:n_features]]
                        )
                    else:
                        ret[:n_features] = X.T @ (hX @ s[:n_features])
                ret[:n_features] += l2_reg_strength * s[:n_features]

                if self.fit_intercept:
                    ret[:n_features] += s[-1] * hX_sum
                    ret[-1] = hX_sum @ s[:n_features] + hessian_sum * s[-1]
                return ret

        else:
            # Here we may safely assume HalfMultinomialLoss aka categorical
            # cross-entropy.
            # HalfMultinomialLoss computes only the diagonal part of the hessian, i.e.
            # diagonal in the classes. Here, we want the matrix-vector product of the
            # full hessian. Therefore, we call gradient_proba.
            grad_pointwise, proba = self.base_loss.gradient_proba(
                y_true=y,
                raw_prediction=raw_prediction,
                sample_weight=sample_weight,
                n_threads=n_threads,
            )
            grad_pointwise /= sw_sum
            if is_numpy_ns:
                grad = np.empty((n_classes, n_dof), dtype=weights.dtype, order="F")
            else:
                grad = xp.empty((n_classes, n_dof), dtype=weights.dtype, device=device)
            grad[:, :n_features] = grad_pointwise.T @ X + l2_reg_strength * weights
            if self.fit_intercept:
                grad[:, -1] = xp.sum(grad_pointwise, axis=0)

            # Full hessian-vector product, i.e. not only the diagonal part of the
            # hessian. Derivation with some index battle for input vector s:
            #   - sample index i
            #   - feature indices j, m
            #   - class indices k, l
            #   - 1_{k=l} is one if k=l else 0
            #   - p_i_k is the (predicted) probability that sample i belongs to class k
            #     for all i: sum_k p_i_k = 1
            #   - s_l_m is input vector for class l and feature m
            #   - X' = X transposed
            #
            # Note: Hessian with dropping most indices is just:
            #       X' @ p_k (1(k=l) - p_l) @ X
            #
            # result_{k j} = sum_{i, l, m} Hessian_{i, k j, m l} * s_l_m
            #   = sum_{i, l, m} (X')_{ji} * p_i_k * (1_{k=l} - p_i_l)
            #                   * X_{im} s_l_m
            #   = sum_{i, m} (X')_{ji} * p_i_k
            #                * (X_{im} * s_k_m - sum_l p_i_l * X_{im} * s_l_m)
            #
            # See also https://github.com/scikit-learn/scikit-learn/pull/3646#discussion_r17461411
            def hessp(s):
                if is_numpy_ns:
                    s = s.reshape(
                        (n_classes, -1), order="F"
                    )  # shape = (n_classes, n_dof)
                else:
                    s = xp.reshape(s, (-1, n_classes)).T
                if self.fit_intercept:
                    s_intercept = s[:, -1]
                    s = s[:, :-1]  # shape = (n_classes, n_features)
                else:
                    s_intercept = 0
                tmp = X @ s.T + s_intercept  # X_{im} * s_k_m
                tmp -= xp.sum(proba * tmp, axis=1)[:, None]  # - sum_l ..
                tmp *= proba  # * p_i_k
                if sample_weight is not None:
                    tmp *= sample_weight[:, None]
                # hess_prod = empty_like(grad), but we ravel grad below and this
                # function is run after that.
                if is_numpy_ns:
                    hess_prod = np.empty(
                        (n_classes, n_dof), dtype=weights.dtype, order="F"
                    )
                else:
                    hess_prod = xp.empty(
                        (n_classes, n_dof), dtype=weights.dtype, device=device
                    )
                hess_prod[:, :n_features] = (tmp.T @ X) / sw_sum + l2_reg_strength * s
                if self.fit_intercept:
                    hess_prod[:, -1] = xp.sum(tmp, axis=0) / sw_sum
                if coef.ndim == 1:
                    if is_numpy_ns:
                        return hess_prod.ravel(order="F")
                    else:
                        return _ravel(hess_prod.T, xp=xp)
                else:
                    return hess_prod

            if coef.ndim == 1:
                if is_numpy_ns:
                    return grad.ravel(order="F"), hessp
                else:
                    return _ravel(grad.T, xp=xp), hessp

        return grad, hessp


class Multinomial_LDL_Decomposition:
    """A class for symbolic LDL' decomposition of multinomial hessian.

    The pointwise hessian of the multinomial loss with c = n_classes is given by
        h = diag(p) - p' p
    or with indices i and j for classes
        h_ij = p_i * delta_ij - p_i * p_j
    This holds for every single point (sample). The LDL decomposition of this 2-dim
    matrix is given in [1] for p_i > 0 and sum(p) <= 1 as (math not Python indices)
        h = L D L'   with lower triangular L and diagonal D

        q_0 = 1
        q_i = 1 - sum(p_k, k=1..i)
        L_ii = 1
        for i > j:
            L_ij = -p_i / q_j
        D_ii = p_i * q_i / q_{i-1}

    If the p_i sum to 1, then q_c = 0 and D_cc = 0, with c = n_classes.
    The inverse L^-1 is also lower triangular and given by

        (L^-1)_ii = 1
        for i > j:
            (L^-1)_ij = f_i = p_i / q_{i-1} = -L_{i, i-1}

    Note that with Python indices (zero-based), we have: p_i = p[:, i-1],
    q_i = q[:, i-1] and we don't explicitly need q_0 = 1.

    The trick is to apply this LDL decomposition to all points (samples) at the same
    time. This class therefore provides methods to apply products with the matrices L
    and D to vectors/matrices. All objects have the 0-th dimension for n_samples and
    the 1st dimension for n_classes, i.e. shape (n_samples, n_classes).

    Parameters
    ----------
    proba : ndarray of shape (n_samples, n_classes)
        Array of predicted probabilities per class (and sample).

    Attributes
    ----------
    p : ndarray of shape (n_samples, n_classes)
        Array of predicted probabilities per class (and sample).

    q_inv : ndarray of shape (n_samples, n_classes)
        Helper array, inverse of q[:, j] = 1 - sum_{i=0}^j p[:, i], i.e. 1/q.

    sqrt_d : ndarray of shape (n_samples, n_classes)
        Square root of the diagonal matrix D, D_ii = p_i * q_i / q_{i-1}
        with q_{-1} = 1.

    proba_sum_to_1 : bool
        True if probabilities p sum to 1. This is most often expected to be true.

    References
    ----------
    .. [1] Kunio Tanabe and Masahiko Sagae. (1992) "An Exact Cholesky Decomposition and
           the Generalized Inverse of the Variance-Covariance Matrix of the Multinomial
           Distribution, with Applications"
           https://doi.org/10.1111/j.2517-6161.1992.tb01875.x
    """

    def __init__(self, *, proba, proba_sum_to_1=True):
        self.p = proba
        q = 1 - np.cumsum(self.p, axis=1)  # contiguity of p
        self.proba_sum_to_1 = proba_sum_to_1
        if self.p.dtype == np.float32:
            eps = 2 * np.finfo(np.float32).resolution
        else:
            eps = 2 * np.finfo(np.float64).resolution
        if not np.allclose(q[:, -1], 0, atol=eps):
            warnings.warn(
                "Probabilities 'proba' are assumed to sum to 1, but they don't.",
                UserWarning,
            )
        if self.proba_sum_to_1:
            # If np.sum(p, axis=1) = 1 then q[:, -1] = d[:, -1] = 0.
            q[:, -1] = 0.0
            # One might not need all classes for p to sum to 1, so we detect and
            # correct all values close to zero.
            q[q <= eps] = 0.0
            self.p[self.p <= eps] = 0.0
        d = self.p * q
        # From now on, q is always used in the denominator. We handle q == 0 by
        # setting q to 1 whenever q == 0 such that a division of q is a no-op in this
        # case.
        q[q == 0] = 1
        # And we use the inverse of q, 1/q.
        self.q_inv = 1 / q
        if self.proba_sum_to_1:
            # If q_{i - 1} = 0, then also q_i = 0.
            d[:, 1:-1] *= self.q_inv[:, :-2]  # d[:, -1] = 0 anyway.
        else:
            d[:, 1:] *= self.q_inv[:, :-1]
        self.sqrt_d = np.sqrt(d)

    def sqrt_D_Lt_matmul(self, x):
        """Compute sqrt(D) L' x from the multinomial LDL' decomposition.

        L' is the transpose of L, Lij is the i-th row and j-th column of L:
            Lij = -p[:, i] / q[:, j]

        For n_classes = 4, L' looks like

            L' = (1 L10 L20 L30)
                 (0   1 L21 L31)
                 (0   0   1 L32)
                 (0   0   0   1)

        The carried out operation is matmul over n_classes (1st dimension) and
        element-wise multiplication over n_samples (0th dimension):

            x_ij = sqrt_d_{i, j} * sum_k L'_{i, j, k} x_{i, k}

        Parameters
        ----------
        x : ndarray of shape (n_samples, n_classes)
            This array is overwritten with the result.

        Return
        ------
        x : ndarray of shape (n_samples, n_classes)
            Input array x, filled with the result.
        """
        n_classes = self.p.shape[1]
        # precompute
        px = np.einsum(
            "ij,ij->i",
            self.p[:, 1:],
            x[:, 1:],
            order="A",
        )
        for i in range(0, n_classes - 1):  # row i
            # L_ij = -p_i / q_j, we need transpose L'
            # for j in range(i + 1, n_classes):  # column j
            #     x[:, i] -= self.p[:, j] / self.q[:, i] * x[:, j]
            # The following is the same but faster.
            # px = np.einsum(
            #     "ij,ij->i",
            #     self.p[:, i + 1 : n_classes],
            #     x[:, i + 1 : n_classes],
            #     order="A",
            # )
            # And using precomputed px:
            x[:, i] -= px * self.q_inv[:, i]
            if i < n_classes - 2:
                px -= self.p[:, i + 1] * x[:, i + 1]
        x *= self.sqrt_d
        return x

    def L_sqrt_D_matmul(self, x):
        """Compute L sqrt(D) x from the multinomial LDL' decomposition.

        L is lower triangular and given by Lij = -p[:, i] / q[:, j]

        For n_classes = 4, L looks like

            L = (1     0   0 0)
                (L10   1   0 0)
                (L20 L21   1 0)
                (L30 L31 L32 1)

        The carried out operation is matmul over n_classes (1st dimension) and
        element-wise multiplication over n_samples (0th dimension):

            x_ij = sum_k L'_{i, j, k} sqrt_d_{i, k} x_{i, k}

        Parameters
        ----------
        x : ndarray of shape (n_samples, n_classes)
            This array is overwritten with the result.

        Return
        ------
        x : ndarray of shape (n_samples, n_classes)
            Input array x, filled with the result.
        """
        n_classes = self.p.shape[1]
        x *= self.sqrt_d
        # precompute
        qx = np.einsum("ij,ij->i", self.q_inv[:, :-1], x[:, :-1], order="A")
        for i in range(n_classes - 1, 0, -1):  # row i
            # L_ij = -p_i / q_j
            # for j in range(0, i):  # column j
            #     x[:, i] -= self.p[:, i] / self.q[:, j] * x[:, j]
            # The following is the same but faster.
            # qx = np.einsum("ij,ij->i", self.q_inv[:, :i], x[:, :i], order="A")
            # And using precomputed qx:
            x[:, i] -= qx * self.p[:, i]
            if i > 1:
                qx -= self.q_inv[:, i - 1] * x[:, i - 1]
        return x

    def inverse_L_sqrt_D_matmul(self, x):
        """Compute 1/sqrt(D) L^(-1) x from the multinomial LDL' decomposition.

        L^(-1) is again lower triangular and given by:
            L^(-1)_ij = f[:, i] = p[:, i] / q[:, i-1]

        For n_classes = 4, L^(-1) looks like

            L^(-1) = (1   0  0  0)
                     (f1  1  0  0)
                     (f2  f2 1  0)
                     (f3  f3 f3 1)

        Note that (L sqrt(D))^(-1) = 1/sqrt(D) L^(-1)

        Parameters
        ----------
        x : ndarray of shape (n_samples, n_classes)
            This array is overwritten with the result.

        Return
        ------
        x : ndarray of shape (n_samples, n_classes)
            Input array x, filled with the result.
        """
        n_classes = self.p.shape[1]
        x_sum = np.sum(x[:, :-1], axis=1)  # precomputation
        for i in range(n_classes - 1, 0, -1):  # row i, here i > 0.
            fj = self.p[:, i] * self.q_inv[:, i - 1]
            # for i = 0 we would set: fj = self.p[:, i]

            # for j in range(0, i):  # column j
            #     x[:, i] += fj * x[:, j]
            # The following is the same but faster.
            # x[:, i] += fj * np.sum(x[:, :i], axis=1)
            # Using precomputation
            x[:, i] += fj * x_sum
            if i > 1:
                x_sum -= x[:, i - 1]
        if self.proba_sum_to_1:
            # x[:, :-1] /= self.sqrt_d[:, :-1]
            mask = self.sqrt_d[:, :-1] == 0
            x[:, :-1] *= (~mask) / (self.sqrt_d[:, :-1] + mask)
            # Important Note:
            # Strictly speaking, the inverse of D does not exist.
            # We use 0 as the inverse of 0 and just set:
            # x[:, -1] = 0
            x[:, -1] = 0
        else:
            x /= self.sqrt_d
        return x
