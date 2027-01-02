import math
import re
from functools import partial
from inspect import signature
from itertools import chain, permutations, product
from typing import Tuple

import numpy as np
import pytest

from sklearn._config import config_context
from sklearn.datasets import make_multilabel_classification
from sklearn.exceptions import UndefinedMetricWarning
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    classification_report,
    cohen_kappa_score,
    confusion_matrix,
    confusion_matrix_at_thresholds,
    coverage_error,
    d2_absolute_error_score,
    d2_brier_score,
    d2_log_loss_score,
    d2_pinball_score,
    d2_tweedie_score,
    dcg_score,
    det_curve,
    explained_variance_score,
    f1_score,
    fbeta_score,
    hamming_loss,
    hinge_loss,
    jaccard_score,
    label_ranking_average_precision_score,
    label_ranking_loss,
    log_loss,
    matthews_corrcoef,
    max_error,
    mean_absolute_error,
    mean_absolute_percentage_error,
    mean_gamma_deviance,
    mean_gaussian_log_loss,
    mean_pinball_loss,
    mean_poisson_deviance,
    mean_squared_error,
    mean_squared_log_error,
    mean_tweedie_deviance,
    median_absolute_error,
    multilabel_confusion_matrix,
    ndcg_score,
    precision_recall_curve,
    precision_score,
    r2_score,
    recall_score,
    roc_auc_score,
    roc_curve,
    root_mean_squared_error,
    root_mean_squared_log_error,
    top_k_accuracy_score,
    zero_one_loss,
)
from sklearn.metrics._base import _average_binary_score
from sklearn.metrics._classification import _check_targets
from sklearn.metrics._regression import _check_reg_targets
from sklearn.metrics.pairwise import (
    additive_chi2_kernel,
    chi2_kernel,
    cosine_distances,
    cosine_similarity,
    distance_metrics,
    euclidean_distances,
    haversine_distances,
    kernel_metrics,
    laplacian_kernel,
    linear_kernel,
    manhattan_distances,
    nan_euclidean_distances,
    paired_cosine_distances,
    paired_distances,
    paired_euclidean_distances,
    paired_manhattan_distances,
    pairwise_distances,
    pairwise_distances_argmin,
    pairwise_distances_argmin_min,
    pairwise_distances_chunked,
    pairwise_kernels,
    polynomial_kernel,
    rbf_kernel,
    sigmoid_kernel,
)
from sklearn.preprocessing import LabelBinarizer
from sklearn.utils import shuffle
from sklearn.utils._array_api import (
    _atol_for_type,
    _convert_to_numpy,
    _max_precision_float_dtype,
    array_device,
    get_namespace,
    get_namespace_and_device,
    move_to,
    yield_mixed_namespace_input_permutations,
    yield_namespace_device_dtype_combinations,
)
from sklearn.utils._testing import (
    _array_api_for_tests,
    assert_allclose,
    assert_almost_equal,
    assert_array_equal,
    assert_array_less,
    ignore_warnings,
    skip_if_array_api_compat_not_configured,
)
from sklearn.utils.fixes import COO_CONTAINERS, parse_version, sp_version
from sklearn.utils.multiclass import type_of_target
from sklearn.utils.validation import _num_samples, check_random_state

# Note toward developers about metric testing
# -------------------------------------------
# It is often possible to write one general test for several metrics:
#
#   - invariance properties, e.g. invariance to sample order
#   - common behavior for an argument, e.g. the "normalize" with value True
#     will return the mean of the metrics and with value False will return
#     the sum of the metrics.
#
# In order to improve the overall metric testing, it is a good idea to write
# first a specific test for the given metric and then add a general test for
# all metrics that have the same behavior.
#
# Two types of datastructures are used in order to implement this system:
# dictionaries of metrics and lists of metrics with common properties.
#
# Dictionaries of metrics
# ------------------------
# The goal of having those dictionaries is to have an easy way to call a
# particular metric and associate a name to each function:
#
#   - REGRESSION_METRICS: all regression metrics.
#   - CLASSIFICATION_METRICS: all classification metrics
#     which compare a ground truth and the estimated targets as returned by
#     classifier.predict.
#   - CONTINUOUS_CLASSIFICATION_METRICS: all classification metrics which
#     compare a ground truth and a continuous score, either from predict_proba
#     or decision_function (format might vary)
#   - CURVE_METRICS: all metrics that output arrays for plotting performance curves
#     from continuous classification scores.
#
# Those dictionaries will be used to test systematically some invariance
# properties, e.g. invariance toward several input layout.
#


def unit_std_mean_gaussian_log_loss(
    y_true, y_pred, *, sample_weight=None, multioutput="uniform_average"
):
    """`mean_gaussian_log_loss` with a predictive standard deviation of one.

    The common tests call `metric(y_true, y_pred)`. This wrapper supplies the
    third argument so that they also cover `mean_gaussian_log_loss`.
    """
    # float32 exists on every device, including those without float64.
    y_std = np.ones(np.shape(y_pred), dtype=np.float32)
    return mean_gaussian_log_loss(
        y_true, y_pred, y_std, sample_weight=sample_weight, multioutput=multioutput
    )


REGRESSION_METRICS = {
    "max_error": max_error,
    "mean_absolute_error": mean_absolute_error,
    "mean_squared_error": mean_squared_error,
    "mean_squared_log_error": mean_squared_log_error,
    "mean_pinball_loss": mean_pinball_loss,
    "unit_std_mean_gaussian_log_loss": unit_std_mean_gaussian_log_loss,
    "median_absolute_error": median_absolute_error,
    "mean_absolute_percentage_error": mean_absolute_percentage_error,
    "explained_variance_score": explained_variance_score,
    "r2_score": partial(r2_score, multioutput="variance_weighted"),
    "root_mean_squared_error": root_mean_squared_error,
    "root_mean_squared_log_error": root_mean_squared_log_error,
    "mean_normal_deviance": partial(mean_tweedie_deviance, power=0),
    "mean_poisson_deviance": mean_poisson_deviance,
    "mean_gamma_deviance": mean_gamma_deviance,
    "mean_compound_poisson_deviance": partial(mean_tweedie_deviance, power=1.4),
    "mean_tweedie_deviance": mean_tweedie_deviance,
    "d2_tweedie_score": partial(d2_tweedie_score, power=1.4),
    "d2_pinball_score": d2_pinball_score,
    # The default `alpha=0.5` (median) masks differences between quantile methods,
    # so we also test `alpha=0.1` and `alpha=0.9` to ensure correctness
    # for non-median quantiles.
    "d2_pinball_score_01": partial(d2_pinball_score, alpha=0.1),
    "d2_pinball_score_09": partial(d2_pinball_score, alpha=0.9),
    "d2_absolute_error_score": d2_absolute_error_score,
}


def normalized_confusion_matrix(y_true, y_pred, *, labels=None, sample_weight=None):
    cm = confusion_matrix(y_true, y_pred, labels=labels, sample_weight=sample_weight)
    xp, _, device = get_namespace_and_device(cm)
    dtype_float = _max_precision_float_dtype(xp, device)
    # Only float allowed in __truediv__ in array API strict
    return (
        xp.astype(cm, dtype_float)
        / xp.astype(xp.sum(cm, axis=1), dtype_float)[:, xp.newaxis]
    )


CLASSIFICATION_METRICS = {
    "accuracy_score": accuracy_score,
    "balanced_accuracy_score": balanced_accuracy_score,
    "adjusted_balanced_accuracy_score": partial(balanced_accuracy_score, adjusted=True),
    "unnormalized_accuracy_score": partial(accuracy_score, normalize=False),
    "confusion_matrix": confusion_matrix,
    "normalized_confusion_matrix": normalized_confusion_matrix,
    "multilabel_confusion_matrix": multilabel_confusion_matrix,
    "multilabel_confusion_matrix_sample": partial(
        multilabel_confusion_matrix, samplewise=True
    ),
    "hamming_loss": hamming_loss,
    "zero_one_loss": zero_one_loss,
    "unnormalized_zero_one_loss": partial(zero_one_loss, normalize=False),
    # These are needed to test averaging
    "jaccard_score": jaccard_score,
    "precision_score": precision_score,
    "recall_score": recall_score,
    "f1_score": f1_score,
    "f2_score": partial(fbeta_score, beta=2),
    "f0.5_score": partial(fbeta_score, beta=0.5),
    "matthews_corrcoef_score": matthews_corrcoef,
    "weighted_f0.5_score": partial(fbeta_score, average="weighted", beta=0.5),
    "weighted_f1_score": partial(f1_score, average="weighted"),
    "weighted_f2_score": partial(fbeta_score, average="weighted", beta=2),
    "weighted_precision_score": partial(precision_score, average="weighted"),
    "weighted_recall_score": partial(recall_score, average="weighted"),
    "weighted_jaccard_score": partial(jaccard_score, average="weighted"),
    "micro_f0.5_score": partial(fbeta_score, average="micro", beta=0.5),
    "micro_f1_score": partial(f1_score, average="micro"),
    "micro_f2_score": partial(fbeta_score, average="micro", beta=2),
    "micro_precision_score": partial(precision_score, average="micro"),
    "micro_recall_score": partial(recall_score, average="micro"),
    "micro_jaccard_score": partial(jaccard_score, average="micro"),
    "macro_f0.5_score": partial(fbeta_score, average="macro", beta=0.5),
    "macro_f1_score": partial(f1_score, average="macro"),
    "macro_f2_score": partial(fbeta_score, average="macro", beta=2),
    "macro_precision_score": partial(precision_score, average="macro"),
    "macro_recall_score": partial(recall_score, average="macro"),
    "macro_jaccard_score": partial(jaccard_score, average="macro"),
    "samples_f0.5_score": partial(fbeta_score, average="samples", beta=0.5),
    "samples_f1_score": partial(f1_score, average="samples"),
    "samples_f2_score": partial(fbeta_score, average="samples", beta=2),
    "samples_precision_score": partial(precision_score, average="samples"),
    "samples_recall_score": partial(recall_score, average="samples"),
    "samples_jaccard_score": partial(jaccard_score, average="samples"),
    "cohen_kappa_score": cohen_kappa_score,
}


def precision_recall_curve_padded_thresholds(
    y_true, y_score, *, pos_label=None, sample_weight=None
):
    """
    The dimensions of precision-recall pairs and the threshold array as
    returned by the precision_recall_curve do not match. See
    :func:`sklearn.metrics.precision_recall_curve`

    This prevents implicit conversion of return value triple to a higher
    dimensional np.array of dtype('float64') (it will be of dtype('object)
    instead). This again is needed for assert_array_equal to work correctly.

    As a workaround we pad the threshold array with NaN values to match
    the dimension of precision and recall arrays respectively.
    """
    precision, recall, thresholds = precision_recall_curve(
        y_true, y_score, pos_label=pos_label, sample_weight=sample_weight
    )

    xp, _, device = get_namespace_and_device(precision, recall, thresholds)
    dtype_float = _max_precision_float_dtype(xp, device)

    pad_thresholds = precision.shape[0] - thresholds.shape[0]
    thresholds_padded = xp.concat(
        [
            xp.astype(thresholds, dtype_float),
            xp.full(pad_thresholds, xp.nan, device=device),
        ]
    )
    return xp.stack([precision, recall, thresholds_padded])


CURVE_METRICS = {
    "confusion_matrix_at_thresholds": confusion_matrix_at_thresholds,
    "roc_curve": roc_curve,
    "precision_recall_curve": precision_recall_curve_padded_thresholds,
    "det_curve": det_curve,
}

CONTINUOUS_CLASSIFICATION_METRICS = {
    "coverage_error": coverage_error,
    "label_ranking_loss": label_ranking_loss,
    "log_loss": log_loss,
    "unnormalized_log_loss": partial(log_loss, normalize=False),
    "hinge_loss": hinge_loss,
    "brier_score_loss": brier_score_loss,
    "roc_auc_score": roc_auc_score,  # default: average="macro"
    "weighted_roc_auc": partial(roc_auc_score, average="weighted"),
    "samples_roc_auc": partial(roc_auc_score, average="samples"),
    "micro_roc_auc": partial(roc_auc_score, average="micro"),
    "ovr_roc_auc": partial(roc_auc_score, average="macro", multi_class="ovr"),
    "weighted_ovr_roc_auc": partial(
        roc_auc_score, average="weighted", multi_class="ovr"
    ),
    "ovo_roc_auc": partial(roc_auc_score, average="macro", multi_class="ovo"),
    "weighted_ovo_roc_auc": partial(
        roc_auc_score, average="weighted", multi_class="ovo"
    ),
    "partial_roc_auc": partial(roc_auc_score, max_fpr=0.5),
    "average_precision_score": average_precision_score,  # default: average="macro"
    "weighted_average_precision_score": partial(
        average_precision_score, average="weighted"
    ),
    "samples_average_precision_score": partial(
        average_precision_score, average="samples"
    ),
    "micro_average_precision_score": partial(average_precision_score, average="micro"),
    "label_ranking_average_precision_score": label_ranking_average_precision_score,
    "ndcg_score": ndcg_score,
    "dcg_score": dcg_score,
    "top_k_accuracy_score": top_k_accuracy_score,
    "d2_brier_score": d2_brier_score,
    "d2_log_loss_score": d2_log_loss_score,
}

ALL_METRICS = dict()
ALL_METRICS.update(CONTINUOUS_CLASSIFICATION_METRICS)
ALL_METRICS.update(CLASSIFICATION_METRICS)
ALL_METRICS.update(REGRESSION_METRICS)
ALL_METRICS.update(CURVE_METRICS)

CLASSIFICATION_METRICS_REPORT = {
    **CLASSIFICATION_METRICS,
    "classification_report": classification_report,
}

# Note these are only used in array API tests
PAIRWISE_METRICS = {
    "additive_chi2_kernel": additive_chi2_kernel,
    "chi2_kernel": chi2_kernel,
    "cosine_distances": cosine_distances,
    "cosine_similarity": cosine_similarity,
    "distance_metrics": distance_metrics,
    "euclidean_distances": euclidean_distances,
    "haversine_distances": haversine_distances,
    "kernel_metrics": kernel_metrics,
    "laplacian_kernel": laplacian_kernel,
    "linear_kernel": linear_kernel,
    "manhattan_distances": manhattan_distances,
    "nan_euclidean_distances": nan_euclidean_distances,
    "paired_cosine_distances": paired_cosine_distances,
    "paired_distances": paired_distances,
    "paired_euclidean_distances": paired_euclidean_distances,
    "paired_manhattan_distances": paired_manhattan_distances,
    "pairwise_kernels": pairwise_kernels,
    "polynomial_kernel": polynomial_kernel,
    "rbf_kernel": rbf_kernel,
    "sigmoid_kernel": sigmoid_kernel,
    "pairwise_distances": pairwise_distances,
    "pairwise_distances_argmin": pairwise_distances_argmin,
    "pairwise_distances_argmin_min": pairwise_distances_argmin_min,
    "pairwise_distances_chunked": pairwise_distances_chunked,
}


def _metrics_with_param(param, metrics=ALL_METRICS):
    """Names of the metrics with parameter `param`, except partials that set it."""
    return {
        name
        for name, metric in metrics.items()
        if param in signature(metric).parameters
        and param not in getattr(metric, "keywords", {})
    }


# Lists of metrics with common properties
# ---------------------------------------
# Lists of metrics with common properties are used to test systematically some
# functionalities and invariance, e.g. SYMMETRIC_METRICS lists all metrics that
# are symmetric with respect to their input argument y_true and y_pred.
#
# When you add a new metric or functionality, check if a general test
# is already written.

# Those metrics don't support binary inputs
METRIC_UNDEFINED_BINARY = {
    "samples_f0.5_score",
    "samples_f1_score",
    "samples_f2_score",
    "samples_precision_score",
    "samples_recall_score",
    "samples_jaccard_score",
    "coverage_error",
    "multilabel_confusion_matrix_sample",
    "label_ranking_loss",
    "label_ranking_average_precision_score",
    "dcg_score",
    "ndcg_score",
}

# Those metrics don't support multiclass inputs
METRIC_UNDEFINED_MULTICLASS = {
    "micro_roc_auc",
    "samples_roc_auc",
    "partial_roc_auc",
    "roc_auc_score",
    "weighted_roc_auc",
    "jaccard_score",
    "label_ranking_loss",
    "label_ranking_average_precision_score",
    "dcg_score",
    "ndcg_score",
    "coverage_error",
    # with default average='binary', multiclass is prohibited
    "precision_score",
    "recall_score",
    "f1_score",
    "f2_score",
    "f0.5_score",
    # curves
    "confusion_matrix_at_thresholds",
    "roc_curve",
    "precision_recall_curve",
    "det_curve",
    # average='samples' only supports multilabel
    "multilabel_confusion_matrix_sample",
    "samples_f0.5_score",
    "samples_f1_score",
    "samples_f2_score",
    "samples_precision_score",
    "samples_recall_score",
    "samples_jaccard_score",
}

# Metric undefined with "binary" or "multiclass" input
METRIC_UNDEFINED_BINARY_MULTICLASS = METRIC_UNDEFINED_BINARY.union(
    METRIC_UNDEFINED_MULTICLASS
)

# Metrics with an "average" argument
METRICS_WITH_AVERAGING = _metrics_with_param("average", CLASSIFICATION_METRICS)

# Threshold-based metrics with an "average" argument
CONTINUOUS_CLASSIFICATION_METRICS_WITH_AVERAGING = _metrics_with_param(
    "average", CONTINUOUS_CLASSIFICATION_METRICS
)

# Metrics with a "pos_label" argument. For classification metrics, `pos_label` is
# only used with the default average="binary", which excludes the averaged variants.
METRICS_WITH_POS_LABEL = _metrics_with_param("pos_label") - (
    set(CLASSIFICATION_METRICS) - METRICS_WITH_AVERAGING
)

# Metrics with a "labels" argument
METRICS_WITH_LABELS = _metrics_with_param("labels")

# Metrics with a "normalize" option. The one of confusion_matrix is not a boolean.
METRICS_WITH_NORMALIZE_OPTION = _metrics_with_param("normalize") - {"confusion_matrix"}

# Threshold-based metrics with "multilabel-indicator" format support
CONTINUOUS_MULTILABEL_METRICS = {
    "log_loss",
    "unnormalized_log_loss",
    "brier_score_loss",
    "roc_auc_score",
    "weighted_roc_auc",
    "samples_roc_auc",
    "micro_roc_auc",
    "partial_roc_auc",
    "ovr_roc_auc",
    "weighted_ovr_roc_auc",
    "ovo_roc_auc",
    "weighted_ovo_roc_auc",
    "average_precision_score",
    "weighted_average_precision_score",
    "samples_average_precision_score",
    "micro_average_precision_score",
    "coverage_error",
    "label_ranking_loss",
    "ndcg_score",
    "dcg_score",
    "label_ranking_average_precision_score",
    "d2_log_loss_score",
    "d2_brier_score",
}

# Classification metrics with  "multilabel-indicator" format
MULTILABELS_METRICS = {
    "accuracy_score",
    "unnormalized_accuracy_score",
    "hamming_loss",
    "zero_one_loss",
    "unnormalized_zero_one_loss",
    "weighted_f0.5_score",
    "weighted_f1_score",
    "weighted_f2_score",
    "weighted_precision_score",
    "weighted_recall_score",
    "weighted_jaccard_score",
    "macro_f0.5_score",
    "macro_f1_score",
    "macro_f2_score",
    "macro_precision_score",
    "macro_recall_score",
    "macro_jaccard_score",
    "micro_f0.5_score",
    "micro_f1_score",
    "micro_f2_score",
    "micro_precision_score",
    "micro_recall_score",
    "micro_jaccard_score",
    "multilabel_confusion_matrix",
    "multilabel_confusion_matrix_sample",
    "samples_f0.5_score",
    "samples_f1_score",
    "samples_f2_score",
    "samples_precision_score",
    "samples_recall_score",
    "samples_jaccard_score",
}

# Regression metrics with "multioutput-continuous" format support
MULTIOUTPUT_METRICS = {
    "mean_absolute_error",
    "median_absolute_error",
    "mean_squared_error",
    "mean_squared_log_error",
    "r2_score",
    "root_mean_squared_error",
    "root_mean_squared_log_error",
    "explained_variance_score",
    "mean_absolute_percentage_error",
    "mean_pinball_loss",
    "unit_std_mean_gaussian_log_loss",
    "d2_pinball_score",
    "d2_pinball_score_01",
    "d2_pinball_score_09",
    "d2_absolute_error_score",
}

# Symmetric with respect to their input arguments y_true and y_pred
# metric(y_true, y_pred) == metric(y_pred, y_true).
SYMMETRIC_METRICS = {
    "accuracy_score",
    "unnormalized_accuracy_score",
    "hamming_loss",
    "zero_one_loss",
    "unnormalized_zero_one_loss",
    "micro_jaccard_score",
    "macro_jaccard_score",
    "jaccard_score",
    "samples_jaccard_score",
    "f1_score",
    "macro_f1_score",
    "samples_f1_score",
    "weighted_recall_score",
    "mean_squared_log_error",
    "mean_tweedie_deviance",
    "root_mean_squared_error",
    "root_mean_squared_log_error",
    # P = R = F = accuracy in multiclass case
    "micro_f0.5_score",
    "micro_f1_score",
    "micro_f2_score",
    "micro_precision_score",
    "micro_recall_score",
    "matthews_corrcoef_score",
    "mean_absolute_error",
    "mean_squared_error",
    "unit_std_mean_gaussian_log_loss",
    "median_absolute_error",
    "max_error",
    # Pinball loss is only symmetric for alpha=0.5 which is the default.
    "mean_pinball_loss",
    "cohen_kappa_score",
    "mean_normal_deviance",
}

# Asymmetric with respect to their input arguments y_true and y_pred
# metric(y_true, y_pred) != metric(y_pred, y_true).
NOT_SYMMETRIC_METRICS = {
    "balanced_accuracy_score",
    "adjusted_balanced_accuracy_score",
    "explained_variance_score",
    "r2_score",
    "confusion_matrix",
    "normalized_confusion_matrix",
    "confusion_matrix_at_thresholds",
    "roc_curve",
    "precision_recall_curve",
    "det_curve",
    "precision_score",
    "recall_score",
    "f2_score",
    "f0.5_score",
    "weighted_f0.5_score",
    "weighted_f1_score",
    "weighted_f2_score",
    "weighted_precision_score",
    "weighted_jaccard_score",
    "multilabel_confusion_matrix",
    "multilabel_confusion_matrix_sample",
    "macro_f0.5_score",
    "macro_f2_score",
    "macro_precision_score",
    "macro_recall_score",
    "samples_f0.5_score",
    "samples_f2_score",
    "samples_precision_score",
    "samples_recall_score",
    "hinge_loss",
    "mean_gamma_deviance",
    "mean_poisson_deviance",
    "mean_compound_poisson_deviance",
    "d2_tweedie_score",
    "d2_pinball_score",
    "d2_pinball_score_01",
    "d2_pinball_score_09",
    "d2_absolute_error_score",
    "mean_absolute_percentage_error",
}


# No sample weight support. This set is deliberately not derived from the signatures:
# a new metric without `sample_weight` should fail the tests, not be skipped silently.
METRICS_WITHOUT_SAMPLE_WEIGHT = {
    "max_error",
    "ovo_roc_auc",
    "weighted_ovo_roc_auc",
}

WEIGHT_SCALE_DEPENDENT_METRICS = {
    # 'confusion_matrix' metrics returns absolute `tps`, `fps` etc values, which
    # are scaled by weights, so will vary e.g., scaling by 3 will result in 3 * `tps`
    "confusion_matrix",
    "confusion_matrix_at_thresholds",
    "multilabel_confusion_matrix",
    "multilabel_confusion_matrix_sample",
    # Metrics where we set `normalize=False`
    "unnormalized_accuracy_score",
    "unnormalized_zero_one_loss",
    "unnormalized_log_loss",
}

METRICS_REQUIRE_POSITIVE_Y = {
    "mean_poisson_deviance",
    "mean_gamma_deviance",
    "mean_compound_poisson_deviance",
    "d2_tweedie_score",
}

# Metrics involving y = log(1+x)
METRICS_WITH_LOG1P_Y = {
    "mean_squared_log_error",
    "root_mean_squared_log_error",
}

# Metrics returning per sample output
METRICS_SAMPLEWISE = {
    "multilabel_confusion_matrix_sample",
}

# Metrics that do not *yet* support array API inputs
METRICS_NOT_SUPPORTING_ARRAY_API = {
    "dcg_score",
    "distance_metrics",
    "haversine_distances",
    "hinge_loss",
    "kernel_metrics",
    "label_ranking_average_precision_score",
    "label_ranking_loss",
    "nan_euclidean_distances",
    "ndcg_score",
    "paired_distances",
    "pairwise_distances_argmin_min",
    "pairwise_distances_chunked",
    "top_k_accuracy_score",
}


def _require_positive_targets(y1, y2):
    """Make targets strictly positive"""
    offset = abs(min(y1.min(), y2.min())) + 1
    y1 += offset
    y2 += offset
    return y1, y2


def _require_log1p_targets(y1, y2):
    """Make targets strictly larger than -1"""
    offset = abs(min(y1.min(), y2.min())) - 0.99
    y1 = y1.astype(np.float64)
    y2 = y2.astype(np.float64)
    y1 += offset
    y2 += offset
    return y1, y2


@pytest.mark.parametrize("name", sorted(ALL_METRICS))
def test_supported_target_types(name):
    # Check that the sets above, which state the supported types of targets, are in
    # line with the metrics: a metric raises exactly for the unsupported types.
    rng = check_random_state(0)
    n_samples, n_classes = 30, 3
    y_binary_true, y_binary_pred = rng.randint(2, size=(2, n_samples))
    y_multiclass_true, y_multiclass_pred = rng.randint(n_classes, size=(2, n_samples))
    y_multilabel_true, y_multilabel_pred = rng.randint(
        2, size=(2, n_samples, n_classes)
    )
    y_score = rng.uniform(size=(n_samples, n_classes))
    y_proba = y_score / y_score.sum(axis=1, keepdims=True)
    multilabel_metrics = MULTILABELS_METRICS | CONTINUOUS_MULTILABEL_METRICS
    # y_true, y_pred, y_score, whether this type of target is supported
    targets = [
        (
            y_binary_true,
            y_binary_pred,
            y_score[:, 0],
            name not in METRIC_UNDEFINED_BINARY,
        ),
        (
            y_multiclass_true,
            y_multiclass_pred,
            y_proba,
            name not in METRIC_UNDEFINED_MULTICLASS,
        ),
        (y_multilabel_true, y_multilabel_pred, y_score, name in multilabel_metrics),
    ]
    if name in REGRESSION_METRICS:
        # Multioutput. Strictly positive targets are valid for all regression metrics.
        targets = [(y_score + 1, y_proba + 1, None, name in MULTIOUTPUT_METRICS)]

    metric = ignore_warnings(ALL_METRICS[name])
    for y_true, y_pred, y_score, supported in targets:
        if name in CURVE_METRICS or name in CONTINUOUS_CLASSIFICATION_METRICS:
            y_pred = y_score
        if supported:
            metric(y_true, y_pred)
        else:
            with pytest.raises(ValueError):
                metric(y_true, y_pred)


def test_symmetry_consistency():
    # We shouldn't forget any metrics
    assert (
        SYMMETRIC_METRICS
        | NOT_SYMMETRIC_METRICS
        | set(CONTINUOUS_CLASSIFICATION_METRICS)
    ) == set(ALL_METRICS)

    assert (SYMMETRIC_METRICS & NOT_SYMMETRIC_METRICS) == set()


@pytest.mark.parametrize("name", sorted(SYMMETRIC_METRICS))
def test_symmetric_metric(name):
    # Test the symmetry of score and loss functions
    random_state = check_random_state(0)
    y_true = random_state.randint(0, 2, size=(20,))
    y_pred = random_state.randint(0, 2, size=(20,))

    if name in METRICS_REQUIRE_POSITIVE_Y:
        y_true, y_pred = _require_positive_targets(y_true, y_pred)

    elif name in METRICS_WITH_LOG1P_Y:
        y_true, y_pred = _require_log1p_targets(y_true, y_pred)

    y_true_bin = random_state.randint(0, 2, size=(20, 25))
    y_pred_bin = random_state.randint(0, 2, size=(20, 25))

    metric = ALL_METRICS[name]
    if name in METRIC_UNDEFINED_BINARY:
        if name in MULTILABELS_METRICS:
            assert_allclose(
                metric(y_true_bin, y_pred_bin),
                metric(y_pred_bin, y_true_bin),
                err_msg="%s is not symmetric" % name,
            )
        else:
            assert False, "This case is currently unhandled"
    else:
        assert_allclose(
            metric(y_true, y_pred),
            metric(y_pred, y_true),
            err_msg="%s is not symmetric" % name,
        )


@pytest.mark.parametrize("name", sorted(NOT_SYMMETRIC_METRICS))
def test_not_symmetric_metric(name):
    # Test the symmetry of score and loss functions
    random_state = check_random_state(0)
    metric = ALL_METRICS[name]

    # The metric can be accidentally symmetric on a random draw.
    # We run several random draws to check that at least of them
    # gives an asymmetric result.
    always_symmetric = True
    # Metrics that are undefined for binary targets get multilabel targets.
    shape = (20, 25) if name in METRIC_UNDEFINED_BINARY else (20,)
    for _ in range(5):
        y_true = random_state.randint(0, 2, size=shape)
        y_pred = random_state.randint(0, 2, size=shape)

        if name in METRICS_REQUIRE_POSITIVE_Y:
            y_true, y_pred = _require_positive_targets(y_true, y_pred)

        nominal = metric(y_true, y_pred)
        swapped = metric(y_pred, y_true)
        if not np.allclose(nominal, swapped):
            always_symmetric = False
            break

    if always_symmetric:
        raise ValueError(f"{name} seems to be symmetric")


def test_symmetry_tests():
    # check test_symmetric_metric and test_not_symmetric_metric
    sym = "accuracy_score"
    not_sym = "recall_score"
    # test_symmetric_metric passes on a symmetric metric
    # but fails on a not symmetric metric
    test_symmetric_metric(sym)
    with pytest.raises(AssertionError, match=f"{not_sym} is not symmetric"):
        test_symmetric_metric(not_sym)
    # test_not_symmetric_metric passes on a not symmetric metric
    # but fails on a symmetric metric
    test_not_symmetric_metric(not_sym)
    with pytest.raises(ValueError, match=f"{sym} seems to be symmetric"):
        test_not_symmetric_metric(sym)


@pytest.mark.parametrize(
    "name", sorted(set(ALL_METRICS) - METRIC_UNDEFINED_BINARY_MULTICLASS)
)
def test_sample_order_invariance(name):
    random_state = check_random_state(0)
    y_true = random_state.randint(0, 2, size=(20,))
    y_pred = random_state.randint(0, 2, size=(20,))

    if name in METRICS_REQUIRE_POSITIVE_Y:
        y_true, y_pred = _require_positive_targets(y_true, y_pred)
    elif name in METRICS_WITH_LOG1P_Y:
        y_true, y_pred = _require_log1p_targets(y_true, y_pred)

    y_true_shuffle, y_pred_shuffle = shuffle(y_true, y_pred, random_state=0)

    with ignore_warnings():
        metric = ALL_METRICS[name]
        assert_allclose(
            metric(y_true, y_pred),
            metric(y_true_shuffle, y_pred_shuffle),
            err_msg="%s is not sample order invariant" % name,
        )


def test_sample_order_invariance_multilabel_and_multioutput():
    random_state = check_random_state(0)

    # Generate some data
    y_true = random_state.randint(0, 2, size=(20, 25))
    y_pred = random_state.randint(0, 2, size=(20, 25))
    y_score = random_state.uniform(size=y_true.shape)

    # Some metrics (e.g. log_loss) require y_score to be probabilities (sum to 1)
    y_score /= y_score.sum(axis=1, keepdims=True)

    y_true_shuffle, y_pred_shuffle, y_score_shuffle = shuffle(
        y_true, y_pred, y_score, random_state=0
    )

    # `METRICS_SAMPLEWISE` computes the metric per sample, thus order of samples
    # affects output.
    for name in MULTILABELS_METRICS - METRICS_SAMPLEWISE:
        metric = ALL_METRICS[name]
        assert_allclose(
            metric(y_true, y_pred),
            metric(y_true_shuffle, y_pred_shuffle),
            err_msg="%s is not sample order invariant" % name,
        )

    for name in CONTINUOUS_MULTILABEL_METRICS:
        metric = ALL_METRICS[name]
        assert_allclose(
            metric(y_true, y_score),
            metric(y_true_shuffle, y_score_shuffle),
            err_msg="%s is not sample order invariant" % name,
        )

    for name in MULTIOUTPUT_METRICS:
        metric = ALL_METRICS[name]
        assert_allclose(
            metric(y_true, y_score),
            metric(y_true_shuffle, y_score_shuffle),
            err_msg="%s is not sample order invariant" % name,
        )
        assert_allclose(
            metric(y_true, y_pred),
            metric(y_true_shuffle, y_pred_shuffle),
            err_msg="%s is not sample order invariant" % name,
        )


@pytest.mark.parametrize(
    "name", sorted(set(ALL_METRICS) - METRIC_UNDEFINED_BINARY_MULTICLASS)
)
def test_format_invariance_with_1d_vectors(name):
    random_state = check_random_state(0)
    y1 = random_state.randint(0, 2, size=(20,))
    y2 = random_state.randint(0, 2, size=(20,))

    if name in METRICS_REQUIRE_POSITIVE_Y:
        y1, y2 = _require_positive_targets(y1, y2)
    elif name in METRICS_WITH_LOG1P_Y:
        y1, y2 = _require_log1p_targets(y1, y2)

    y1_list = list(y1)
    y2_list = list(y2)

    y1_1d, y2_1d = np.array(y1), np.array(y2)
    assert_array_equal(y1_1d.ndim, 1)
    assert_array_equal(y2_1d.ndim, 1)
    y1_column = np.reshape(y1_1d, (-1, 1))
    y2_column = np.reshape(y2_1d, (-1, 1))
    y1_row = np.reshape(y1_1d, (1, -1))
    y2_row = np.reshape(y2_1d, (1, -1))

    with ignore_warnings():
        metric = ALL_METRICS[name]

        measure = metric(y1, y2)

        assert_allclose(
            metric(y1_list, y2_list),
            measure,
            err_msg=f"{name} is not representation invariant with list",
        )

        assert_allclose(
            metric(y1_1d, y2_1d),
            measure,
            err_msg=f"{name} is not representation invariant with np-array-1d",
        )

        assert_allclose(
            metric(y1_column, y2_column),
            measure,
            err_msg=f"{name} is not representation invariant with np-array-column",
        )

        # Mix format support
        assert_allclose(
            metric(y1_1d, y2_list),
            measure,
            err_msg=(
                f"{name} is not representation invariant with mix np-array-1d and list"
            ),
        )

        assert_allclose(
            metric(y1_list, y2_1d),
            measure,
            err_msg=(
                f"{name} is not representation invariant with mix np-array-1d and list"
            ),
        )

        assert_allclose(
            metric(y1_1d, y2_column),
            measure,
            err_msg=(
                f"{name} is not representation invariant with mix "
                "np-array-1d and np-array-column"
            ),
        )

        assert_allclose(
            metric(y1_column, y2_1d),
            measure,
            err_msg=(
                f"{name} is not representation invariant with mix "
                "np-array-1d and np-array-column"
            ),
        )

        assert_allclose(
            metric(y1_list, y2_column),
            measure,
            err_msg=(
                f"{name} is not representation invariant with mix list and "
                "np-array-column"
            ),
        )

        assert_allclose(
            metric(y1_column, y2_list),
            measure,
            err_msg=(
                f"{name} is not representation invariant with mix list and "
                "np-array-column"
            ),
        )

        # These mix representations aren't allowed
        with pytest.raises(ValueError):
            metric(y1_1d, y2_row)
        with pytest.raises(ValueError):
            metric(y1_row, y2_1d)
        with pytest.raises(ValueError):
            metric(y1_list, y2_row)
        with pytest.raises(ValueError):
            metric(y1_row, y2_list)
        with pytest.raises(ValueError):
            metric(y1_column, y2_row)
        with pytest.raises(ValueError):
            metric(y1_row, y2_column)

        # NB: We do not test for y1_row, y2_row as these may be
        # interpreted as multilabel or multioutput data.
        if name not in (
            MULTIOUTPUT_METRICS | CONTINUOUS_MULTILABEL_METRICS | MULTILABELS_METRICS
        ):
            if "roc_auc" in name:
                # for consistency between the `roc_cuve` and `roc_auc_score`
                # np.nan is returned and an `UndefinedMetricWarning` is raised
                with pytest.warns(UndefinedMetricWarning):
                    assert math.isnan(metric(y1_row, y2_row))
            else:
                with pytest.raises(ValueError):
                    metric(y1_row, y2_row)


@pytest.mark.filterwarnings("ignore::sklearn.exceptions.UndefinedMetricWarning")
@pytest.mark.parametrize("name", sorted(MULTILABELS_METRICS))
@pytest.mark.parametrize("coo_container", COO_CONTAINERS)
def test_multilabel_representation_invariance(name, coo_container):
    # Check representation invariance for non-continuous multilabel metrics.
    n_classes = 4
    n_samples = 50

    _, y1 = make_multilabel_classification(
        n_features=1,
        n_classes=n_classes,
        random_state=0,
        n_samples=n_samples,
        allow_unlabeled=True,
    )
    _, y2 = make_multilabel_classification(
        n_features=1,
        n_classes=n_classes,
        random_state=1,
        n_samples=n_samples,
        allow_unlabeled=True,
    )

    # To make sure at least one empty label is present
    y1 = np.vstack([y1, [[0] * n_classes]])
    y2 = np.vstack([y2, [[0] * n_classes]])

    y1_sparse_indicator = coo_container(y1)
    y2_sparse_indicator = coo_container(y2)

    y1_list_array_indicator = list(y1)
    y2_list_array_indicator = list(y2)

    y1_list_list_indicator = [list(a) for a in y1_list_array_indicator]
    y2_list_list_indicator = [list(a) for a in y2_list_array_indicator]

    metric = ALL_METRICS[name]
    measure = metric(y1, y2)

    # Check representation invariance
    assert_allclose(
        metric(y1_sparse_indicator, y2_sparse_indicator),
        measure,
        err_msg=(
            f"{name} failed representation invariance between "
            "dense and sparse indicator formats."
        ),
    )
    assert_almost_equal(
        metric(y1_list_list_indicator, y2_list_list_indicator),
        measure,
        err_msg=(
            f"{name} failed representation invariance between dense array and "
            "list of list indicator formats."
        ),
    )
    assert_almost_equal(
        metric(y1_list_array_indicator, y2_list_array_indicator),
        measure,
        err_msg=(
            f"{name} failed representation invariance between dense and list of "
            "array indicator formats."
        ),
    )


@pytest.mark.parametrize("name", sorted(CONTINUOUS_MULTILABEL_METRICS))
def test_continuous_multilabel_representation_invariance(name):
    # Check representation invariance for continuous multilabel metrics.
    n_classes = 4
    random_state = check_random_state(0)

    # Generate binary multilabel indicator for y_true
    _, y_true = make_multilabel_classification(
        n_features=1,
        n_classes=n_classes,
        random_state=0,
        n_samples=50,
        allow_unlabeled=True,
    )
    # Generate continuous scores for y_score
    y_score = random_state.uniform(size=y_true.shape)
    # Some metrics (e.g. log_loss) require y_score to be probabilities (sum to 1)
    y_score /= y_score.sum(axis=1, keepdims=True)

    # To make sure at least one empty label row is present
    y_true[-1] = [0] * n_classes

    y_true_list_array_indicator = list(y_true)
    y_score_list_array = list(y_score)

    y_true_list_list_indicator = [list(a) for a in y_true_list_array_indicator]
    y_score_list_list = [list(a) for a in y_score_list_array]

    metric = ALL_METRICS[name]
    measure = metric(y_true, y_score)

    assert_almost_equal(
        metric(y_true_list_array_indicator, y_score_list_array),
        measure,
        err_msg=(
            f"{name} failed representation invariance  "
            "between dense array and list of array "
            "indicator formats."
        ),
    )

    assert_almost_equal(
        metric(y_true_list_list_indicator, y_score_list_list),
        measure,
        err_msg=(
            f"{name} failed representation invariance  "
            "between dense array and list of list "
            "indicator formats."
        ),
    )
    # Only these metrics support sparse input
    if name in {"label_ranking_loss", "label_ranking_average_precision_score"}:
        for coo_container in COO_CONTAINERS:
            y_true_sparse = coo_container(y_true)
            assert_almost_equal(
                metric(y_true_sparse, y_score),
                measure,
                err_msg=(
                    f"{name} failed representation invariance "
                    "between dense and sparse indicator formats."
                ),
            )


@pytest.mark.parametrize(
    "name", sorted(set(CONTINUOUS_CLASSIFICATION_METRICS) - METRIC_UNDEFINED_MULTICLASS)
)
def test_continuous_multiclass_representation_invariance(name):
    # Check representation invariance for continuous multiclass metrics.
    n_samples = 50
    random_state = check_random_state(0)
    y_true = random_state.randint(0, 5, size=(n_samples,))
    y_score = random_state.random_sample(size=(n_samples, 5))
    # Some metrics (e.g. log_loss) require y_score to be probabilities (sum to 1)
    y_score /= y_score.sum(axis=1, keepdims=True)

    y_true_list = list(y_true)
    y_score_list = [list(a) for a in y_score]

    metric = ALL_METRICS[name]
    measure = metric(y_true, y_score)

    assert_almost_equal(
        metric(y_true_list, y_score_list),
        measure,
        err_msg=(
            f"{name} failed representation invariance  "
            "between dense array and list format."
        ),
    )


@pytest.mark.parametrize("metric", CLASSIFICATION_METRICS_REPORT.values())
def test_classification_metrics_raise_on_empty_input(metric):
    msg = "Found empty input array (e.g., `y_true` or `y_pred`) while a minimum of 1"
    with pytest.raises(ValueError, match=re.escape(msg)):
        metric(np.array([]), np.array([]))


@pytest.mark.parametrize("metric", CLASSIFICATION_METRICS.values())
def test_classification_with_invalid_sample_weight(metric):
    # Check invalid `sample_weight` raises correct error
    random_state = check_random_state(0)
    n_samples = 20
    y1 = random_state.randint(0, 2, size=(n_samples,))
    y2 = random_state.randint(0, 2, size=(n_samples,))

    sample_weight = random_state.random_sample(size=(n_samples - 1,))
    with pytest.raises(ValueError, match="Found input variables with inconsistent"):
        metric(y1, y2, sample_weight=sample_weight)

    sample_weight = random_state.random_sample(size=(n_samples,))
    sample_weight[0] = np.inf
    with pytest.raises(ValueError, match="Input sample_weight contains infinity"):
        metric(y1, y2, sample_weight=sample_weight)

    sample_weight[0] = np.nan
    with pytest.raises(ValueError, match="Input sample_weight contains NaN"):
        metric(y1, y2, sample_weight=sample_weight)

    sample_weight = np.array([1 + 2j, 3 + 4j, 5 + 7j])
    with pytest.raises(ValueError, match="Complex data not supported"):
        metric(y1[:3], y2[:3], sample_weight=sample_weight)

    sample_weight = random_state.random_sample(size=(n_samples * 2,)).reshape(
        (n_samples, 2)
    )
    with pytest.raises(ValueError, match="Sample weights must be 1D array or scalar"):
        metric(y1, y2, sample_weight=sample_weight)


@pytest.mark.parametrize(
    "name", sorted(set(CLASSIFICATION_METRICS) - METRIC_UNDEFINED_BINARY)
)
def test_classification_invariance_string_vs_numbers_labels(name):
    # Check string and integer labels give identical results.
    # When `pos_label` or `labels` is passed, also check a string mapping whose
    # lexicographic order does not match the integer order.
    random_state = check_random_state(0)
    y1 = random_state.randint(0, 2, size=(20,))
    y2 = random_state.randint(0, 2, size=(20,))

    mapping = np.array(["eggs", "spam"])  # 0 -> "eggs", 1 -> "spam"
    mapping_reversed = np.array(["spam", "eggs"])  # 0 -> "spam", 1 -> "eggs"

    # (mapping, int kwargs, equivalent str kwargs)
    cases = []
    # Note only one of `pos_label` or `labels` is ever used
    if name in METRICS_WITH_POS_LABEL:
        # Default and non-default positive class
        for pos_label in [1, 0]:
            kwargs_int = {"pos_label": pos_label}
            kwargs_str = {"pos_label": mapping_reversed[pos_label]}
            cases.append((mapping_reversed, kwargs_int, kwargs_str))
    else:
        # Default args, use `mapping` as confusion metrics require sorted order
        cases.append((mapping, {}, {}))

        if name in METRICS_WITH_LABELS:
            # Both class orders: each is non-default sorting for either int or str
            for labels in [[0, 1], [1, 0]]:
                kwargs_int = {"labels": labels}
                kwargs_str = {"labels": mapping_reversed[labels].tolist()}
                cases.append((mapping_reversed, kwargs_int, kwargs_str))

    metric = CLASSIFICATION_METRICS[name]
    for case_mapping, kwargs_int, kwargs_str in cases:
        y1_str = case_mapping[y1]
        y2_str = case_mapping[y2]
        measure_with_number = metric(y1, y2, **kwargs_int)
        measure_with_str = metric(y1_str, y2_str, **kwargs_str)
        measure_with_strobj = metric(
            y1_str.astype("O"), y2_str.astype("O"), **kwargs_str
        )

        err_msg = f"{name} failed with {kwargs_int}"
        assert_array_equal(
            measure_with_number,
            measure_with_str,
            err_msg=f"{err_msg}: string vs number",
        )
        assert_array_equal(
            measure_with_number,
            measure_with_strobj,
            err_msg=f"{err_msg}: string object vs number",
        )


@pytest.mark.parametrize(
    "name",
    sorted(
        set(CONTINUOUS_CLASSIFICATION_METRICS | CURVE_METRICS) - METRIC_UNDEFINED_BINARY
    ),
)
def test_continuous_classification_invariance_string_vs_numbers_labels(name):
    # Check string and integer labels give identical results.
    # When `pos_label` is passed, also check a string mapping whose
    # lexicographic order does not match the integer order.
    random_state = check_random_state(0)
    y1 = random_state.randint(0, 2, size=(20,))
    y2 = random_state.uniform(size=(20,))

    mapping = np.array(["eggs", "spam"])  # 0 -> "eggs", 1 -> "spam"
    mapping_reversed = np.array(["spam", "eggs"])  # 0 -> "spam", 1 -> "eggs"

    # (mapping, int kwargs, equivalent str kwargs)
    cases = []
    if name in METRICS_WITH_POS_LABEL:
        # Default and non-default positive class
        for pos_label in [1, 0]:
            kwargs_int = {"pos_label": pos_label}
            kwargs_str = {"pos_label": mapping_reversed[pos_label]}
            cases.append((mapping_reversed, kwargs_int, kwargs_str))
    else:
        # Default args, use `mapping` as these metrics require sorted order
        cases.append((mapping, {}, {}))

    metric = (CONTINUOUS_CLASSIFICATION_METRICS | CURVE_METRICS)[name]
    # Default k=2 gives top_k_accuracy_score a perfect score on binary data
    metric = partial(metric, k=1) if name == "top_k_accuracy_score" else metric

    for case_mapping, kwargs_int, kwargs_str in cases:
        y1_str = case_mapping[y1]
        # `labels` doesn't set class order in these metrics; test str `labels` accepted
        if name in METRICS_WITH_LABELS:
            kwargs_str = {**kwargs_str, "labels": ["eggs", "spam"]}
        measure_with_number = metric(y1, y2, **kwargs_int)
        measure_with_str = metric(y1_str, y2, **kwargs_str)
        measure_with_strobj = metric(y1_str.astype("O"), y2, **kwargs_str)

        err_msg = f"{name} failed with {kwargs_int}"
        assert_array_equal(
            measure_with_number,
            measure_with_str,
            err_msg=f"{err_msg}: string vs number",
        )
        assert_array_equal(
            measure_with_number,
            measure_with_strobj,
            err_msg=f"{err_msg}: string object vs number",
        )


invalids_nan_inf = [
    ([0, 1], [np.inf, np.inf]),
    ([0, 1], [np.nan, np.nan]),
    ([0, 1], [np.nan, np.inf]),
    ([0, 1], [np.inf, 1]),
    ([0, 1], [np.nan, 1]),
]


@pytest.mark.parametrize(
    "metric",
    chain(CONTINUOUS_CLASSIFICATION_METRICS.values(), REGRESSION_METRICS.values()),
)
@pytest.mark.parametrize("y_true, y_score", invalids_nan_inf)
def test_continuous_inf_nan_input(metric, y_true, y_score):
    # Reshape since coverage_error only accepts 2D arrays.
    if metric == coverage_error:
        y_true = [y_true]
        y_score = [y_score]
    with pytest.raises(ValueError, match=r"contains (NaN|infinity)"):
        metric(y_true, y_score)


@pytest.mark.parametrize("metric", CLASSIFICATION_METRICS.values())
@pytest.mark.parametrize(
    "y_true, y_score",
    invalids_nan_inf
    +
    # Add an additional case for classification only
    # non-regression test for:
    # https://github.com/scikit-learn/scikit-learn/issues/6809
    [
        ([np.nan, 1, 2], [1, 2, 3]),
        ([np.inf, 1, 2], [1, 2, 3]),
    ],
)
def test_classification_inf_nan_input(metric, y_true, y_score):
    """check that classification metrics raise a message mentioning the
    occurrence of non-finite values in the target vectors."""
    if not np.isfinite(y_true).all():
        input_name = "y_true"
        if np.isnan(y_true).any():
            unexpected_value = "NaN"
        else:
            unexpected_value = "infinity or a value too large"
    else:
        input_name = "y_pred"
        if np.isnan(y_score).any():
            unexpected_value = "NaN"
        else:
            unexpected_value = "infinity or a value too large"

    err_msg = f"Input {input_name} contains {unexpected_value}"

    with pytest.raises(ValueError, match=err_msg):
        metric(y_true, y_score)


@pytest.mark.parametrize("metric", CLASSIFICATION_METRICS.values())
def test_classification_binary_continuous_input(metric):
    """check that classification metrics raise a message of mixed type data
    with continuous/binary target vectors."""
    y_true, y_score = ["a", "b", "a"], [0.1, 0.2, 0.3]
    err_msg = (
        "Classification metrics can't handle a mix of binary and continuous targets"
    )
    with pytest.raises(ValueError, match=err_msg):
        metric(y_true, y_score)


def check_single_sample(name):
    # Non-regression test: scores should work with a single sample.
    # This is important for leave-one-out cross validation.
    # Score functions tested are those that formerly called np.squeeze,
    # which turns an array of size 1 into a 0-d array (!).
    metric = ALL_METRICS[name]

    # assert that no exception is thrown
    if name in METRICS_REQUIRE_POSITIVE_Y:
        values = [1, 2]
    elif name in METRICS_WITH_LOG1P_Y:
        values = [-0.7, 1]
    else:
        values = [0, 1]
    for i, j in product(values, repeat=2):
        metric([i], [j])


def check_single_sample_multioutput(name):
    metric = ALL_METRICS[name]
    for i, j, k, l in product([0, 1], repeat=4):
        metric(np.array([[i, j]]), np.array([[k, l]]))


# filter many metric specific warnings
@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize(
    "name",
    sorted(
        set(ALL_METRICS)
        # Those metrics are not always defined with one sample
        # or in multiclass classification
        - METRIC_UNDEFINED_BINARY_MULTICLASS
        - set(CONTINUOUS_CLASSIFICATION_METRICS)
    ),
)
def test_single_sample(name):
    check_single_sample(name)


# filter many metric specific warnings
@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("name", sorted(MULTIOUTPUT_METRICS | MULTILABELS_METRICS))
def test_single_sample_multioutput(name):
    check_single_sample_multioutput(name)


@pytest.mark.parametrize("name", sorted(MULTIOUTPUT_METRICS))
def test_multioutput_number_of_output_differ(name):
    y_true = np.array([[1, 0, 0, 1], [0, 1, 1, 1], [1, 1, 0, 1]])
    y_pred = np.array([[0, 0], [1, 0], [0, 0]])

    metric = ALL_METRICS[name]
    with pytest.raises(ValueError):
        metric(y_true, y_pred)


@pytest.mark.parametrize("name", sorted(MULTIOUTPUT_METRICS))
def test_multioutput_regression_invariance_to_dimension_shuffling(name):
    # test invariance to dimension shuffling
    random_state = check_random_state(0)
    y_true = random_state.uniform(0, 2, size=(20, 5))
    y_pred = random_state.uniform(0, 2, size=(20, 5))

    metric = ALL_METRICS[name]
    error = metric(y_true, y_pred)

    for _ in range(3):
        perm = random_state.permutation(y_true.shape[1])
        assert_allclose(
            metric(y_true[:, perm], y_pred[:, perm]),
            error,
            err_msg="%s is not dimension shuffling invariant" % (name),
        )


@pytest.mark.parametrize("name", sorted(MULTILABELS_METRICS))
def test_raise_value_error_multilabel_sequences(name):
    # make sure the multilabel-sequence format raises ValueError
    multilabel_sequences = [
        [[1], [2], [0, 1]],
        [(), (2), (0, 1)],
        [[]],
        [()],
        np.array([[], [1, 2]], dtype="object"),
    ]

    metric = ALL_METRICS[name]
    for seq in multilabel_sequences:
        with pytest.raises(ValueError):
            metric(seq, seq)


@pytest.mark.parametrize("name", sorted(METRICS_WITH_NORMALIZE_OPTION))
def test_normalize_option_binary_classification(name):
    # Test in the binary case
    n_classes = 2
    n_samples = 20
    random_state = check_random_state(0)

    y_true = random_state.randint(0, n_classes, size=(n_samples,))
    y_pred = random_state.randint(0, n_classes, size=(n_samples,))
    y_score = random_state.uniform(size=y_true.shape)

    metrics = ALL_METRICS[name]
    pred = y_score if name in CONTINUOUS_CLASSIFICATION_METRICS else y_pred
    measure_normalized = metrics(y_true, pred, normalize=True)
    measure_not_normalized = metrics(y_true, pred, normalize=False)

    assert_array_less(
        -1.0 * measure_normalized,
        0,
        err_msg="We failed to test correctly the normalize option",
    )

    assert_allclose(
        measure_normalized,
        measure_not_normalized / n_samples,
        err_msg=f"Failed with {name}",
    )


@pytest.mark.parametrize("name", sorted(METRICS_WITH_NORMALIZE_OPTION))
def test_normalize_option_multiclass_classification(name):
    # Test in the multiclass case
    n_classes = 4
    n_samples = 20
    random_state = check_random_state(0)

    y_true = random_state.randint(0, n_classes, size=(n_samples,))
    y_pred = random_state.randint(0, n_classes, size=(n_samples,))
    y_score = random_state.rand(n_samples, n_classes)
    temp = np.exp(-y_score)
    y_score = temp / temp.sum(axis=-1).reshape(-1, 1)

    metrics = ALL_METRICS[name]
    pred = y_score if name in CONTINUOUS_CLASSIFICATION_METRICS else y_pred
    measure_normalized = metrics(y_true, pred, normalize=True)
    measure_not_normalized = metrics(y_true, pred, normalize=False)

    assert_array_less(
        -1.0 * measure_normalized,
        0,
        err_msg="We failed to test correctly the normalize option",
    )

    assert_allclose(
        measure_normalized,
        measure_not_normalized / n_samples,
        err_msg=f"Failed with {name}",
    )


@pytest.mark.parametrize(
    "name", sorted(METRICS_WITH_NORMALIZE_OPTION.intersection(MULTILABELS_METRICS))
)
def test_normalize_option_multilabel_classification(name):
    # Test in the multilabel case
    n_classes = 4
    n_samples = 100
    random_state = check_random_state(0)

    # for both random_state 0 and 1, y_true and y_pred has at least one
    # unlabelled entry
    _, y_true = make_multilabel_classification(
        n_features=1,
        n_classes=n_classes,
        random_state=0,
        allow_unlabeled=True,
        n_samples=n_samples,
    )
    _, y_pred = make_multilabel_classification(
        n_features=1,
        n_classes=n_classes,
        random_state=1,
        allow_unlabeled=True,
        n_samples=n_samples,
    )

    y_score = random_state.uniform(size=y_true.shape)

    # To make sure at least one empty label is present
    y_true += [0] * n_classes
    y_pred += [0] * n_classes

    metrics = ALL_METRICS[name]
    pred = y_score if name in CONTINUOUS_CLASSIFICATION_METRICS else y_pred
    measure_normalized = metrics(y_true, pred, normalize=True)
    measure_not_normalized = metrics(y_true, pred, normalize=False)

    assert_array_less(
        -1.0 * measure_normalized,
        0,
        err_msg="We failed to test correctly the normalize option",
    )

    assert_allclose(
        measure_normalized,
        measure_not_normalized / n_samples,
        err_msg=f"Failed with {name}",
    )


def _check_averaging(
    metric, y_true, y_pred, y_true_binarize, y_pred_binarize, is_multilabel
):
    n_samples, n_classes = y_true_binarize.shape

    # No averaging
    label_measure = metric(y_true, y_pred, average=None)
    assert_allclose(
        label_measure,
        [
            metric(y_true_binarize[:, i], y_pred_binarize[:, i])
            for i in range(n_classes)
        ],
    )

    # Micro measure
    micro_measure = metric(y_true, y_pred, average="micro")
    assert_allclose(
        micro_measure, metric(y_true_binarize.ravel(), y_pred_binarize.ravel())
    )

    # Macro measure
    macro_measure = metric(y_true, y_pred, average="macro")
    assert_allclose(macro_measure, np.mean(label_measure))

    # Weighted measure
    weights = np.sum(y_true_binarize, axis=0, dtype=int)

    if np.sum(weights) != 0:
        weighted_measure = metric(y_true, y_pred, average="weighted")
        assert_allclose(weighted_measure, np.average(label_measure, weights=weights))
    else:
        weighted_measure = metric(y_true, y_pred, average="weighted")
        assert_allclose(weighted_measure, 0)

    # Sample measure
    if is_multilabel:
        sample_measure = metric(y_true, y_pred, average="samples")
        assert_allclose(
            sample_measure,
            np.mean(
                [
                    metric(y_true_binarize[i], y_pred_binarize[i])
                    for i in range(n_samples)
                ]
            ),
        )

    with pytest.raises(ValueError):
        metric(y_true, y_pred, average="unknown")
    with pytest.raises(ValueError):
        metric(y_true, y_pred, average="garbage")


def check_averaging(name, y_true, y_true_binarize, y_pred, y_pred_binarize, y_score):
    is_multilabel = type_of_target(y_true).startswith("multilabel")

    metric = ALL_METRICS[name]

    if name in METRICS_WITH_AVERAGING:
        _check_averaging(
            metric, y_true, y_pred, y_true_binarize, y_pred_binarize, is_multilabel
        )
    elif name in CONTINUOUS_CLASSIFICATION_METRICS_WITH_AVERAGING:
        _check_averaging(
            metric, y_true, y_score, y_true_binarize, y_score, is_multilabel
        )
    else:
        raise ValueError("Metric is not recorded as having an average option")


@pytest.mark.parametrize("name", sorted(METRICS_WITH_AVERAGING))
def test_averaging_multiclass(name):
    n_samples, n_classes = 50, 3
    random_state = check_random_state(0)
    y_true = random_state.randint(0, n_classes, size=(n_samples,))
    y_pred = random_state.randint(0, n_classes, size=(n_samples,))
    y_score = random_state.uniform(size=(n_samples, n_classes))

    lb = LabelBinarizer().fit(y_true)
    y_true_binarize = lb.transform(y_true)
    y_pred_binarize = lb.transform(y_pred)

    check_averaging(name, y_true, y_true_binarize, y_pred, y_pred_binarize, y_score)


@pytest.mark.parametrize(
    "name",
    sorted(METRICS_WITH_AVERAGING | CONTINUOUS_CLASSIFICATION_METRICS_WITH_AVERAGING),
)
def test_averaging_multilabel(name):
    n_samples, n_classes = 40, 5
    _, y = make_multilabel_classification(
        n_features=1,
        n_classes=n_classes,
        random_state=5,
        n_samples=n_samples,
        allow_unlabeled=False,
    )
    y_true = y[:20]
    y_pred = y[20:]
    y_score = check_random_state(0).normal(size=(20, n_classes))
    y_true_binarize = y_true
    y_pred_binarize = y_pred

    check_averaging(name, y_true, y_true_binarize, y_pred, y_pred_binarize, y_score)


@pytest.mark.parametrize("name", sorted(METRICS_WITH_AVERAGING))
def test_averaging_multilabel_all_zeroes(name):
    y_true = np.zeros((20, 3))
    y_pred = np.zeros((20, 3))
    y_score = np.zeros((20, 3))
    y_true_binarize = y_true
    y_pred_binarize = y_pred

    check_averaging(name, y_true, y_true_binarize, y_pred, y_pred_binarize, y_score)


def test_averaging_binary_multilabel_all_zeroes():
    y_true = np.zeros((20, 3))
    y_pred = np.zeros((20, 3))
    y_true_binarize = y_true
    y_pred_binarize = y_pred
    # Test _average_binary_score for weight.sum() == 0
    binary_metric = lambda y_true, y_score, average="macro": _average_binary_score(
        precision_score, y_true, y_score, average
    )
    _check_averaging(
        binary_metric,
        y_true,
        y_pred,
        y_true_binarize,
        y_pred_binarize,
        is_multilabel=True,
    )


@pytest.mark.parametrize("name", sorted(METRICS_WITH_AVERAGING))
def test_averaging_multilabel_all_ones(name):
    y_true = np.ones((20, 3))
    y_pred = np.ones((20, 3))
    y_score = np.ones((20, 3))
    y_true_binarize = y_true
    y_pred_binarize = y_pred

    check_averaging(name, y_true, y_true_binarize, y_pred, y_pred_binarize, y_score)


def check_sample_weight_invariance(name, metric, y1, y2, sample_weight=None):
    rng = np.random.RandomState(0)
    if sample_weight is None:
        sample_weight = rng.randint(1, 10, size=len(y1))

    # top_k_accuracy_score always lead to a perfect score for k > 1 in the
    # binary case
    metric = partial(metric, k=1) if name == "top_k_accuracy_score" else metric

    # check that unit weights gives the same score as no weight
    unweighted_score = metric(y1, y2, sample_weight=None)

    assert_allclose(
        unweighted_score,
        metric(y1, y2, sample_weight=np.ones(shape=len(y1))),
        err_msg="For %s sample_weight=None is not equivalent to sample_weight=ones"
        % name,
    )

    # check that the weighted and unweighted scores are unequal
    weighted_score = metric(y1, y2, sample_weight=sample_weight)

    # use context manager to supply custom error message
    with pytest.raises(AssertionError):
        assert_allclose(unweighted_score, weighted_score)
        raise ValueError(
            "Unweighted and weighted scores are unexpectedly "
            "almost equal (%s) and (%s) "
            "for %s" % (unweighted_score, weighted_score, name)
        )

    # check that sample_weight can be a list
    weighted_score_list = metric(y1, y2, sample_weight=sample_weight.tolist())
    assert_allclose(
        weighted_score,
        weighted_score_list,
        err_msg=(
            "Weighted scores for array and list "
            "sample_weight input are not equal (%s != %s) for %s"
        )
        % (weighted_score, weighted_score_list, name),
    )

    # `METRICS_SAMPLEWISE` computes the metric per sample, thus
    # repeating samples is not equivalent to increasing their sample weights.
    if name not in METRICS_SAMPLEWISE:
        # check that integer weights is the same as repeated samples
        repeat_weighted_score = metric(
            np.repeat(y1, sample_weight, axis=0),
            np.repeat(y2, sample_weight, axis=0),
            sample_weight=None,
        )
        assert_allclose(
            weighted_score,
            repeat_weighted_score,
            err_msg="Weighting %s is not equal to repeating samples" % name,
        )

    # `METRICS_SAMPLEWISE` computes the metric per sample, thus there is still
    # an output for 0 weighted samples.
    if name not in METRICS_SAMPLEWISE:
        # check that ignoring a fraction of the samples is equivalent to setting
        # the corresponding weights to zero
        sample_weight_subset = sample_weight[1::2]
        sample_weight_zeroed = np.copy(sample_weight)
        sample_weight_zeroed[::2] = 0
        y1_subset = y1[1::2]
        y2_subset = y2[1::2]
        weighted_score_subset = metric(
            y1_subset, y2_subset, sample_weight=sample_weight_subset
        )
        weighted_score_zeroed = metric(y1, y2, sample_weight=sample_weight_zeroed)
        assert_allclose(
            weighted_score_subset,
            weighted_score_zeroed,
            err_msg=(
                "Zeroing weights does not give the same result as "
                "removing the corresponding samples (%s != %s) for %s"
            )
            % (weighted_score_zeroed, weighted_score_subset, name),
        )

    # Check the score is invariant under scaling of weights by a constant factor
    if name not in WEIGHT_SCALE_DEPENDENT_METRICS:
        # Numerical instability of floating points in `cumulative_sum` in
        # `median_absolute_error`, and in `diff` when in calculating collinear points
        # and points in between to drop `roc_curve` means they are not always
        # equivalent when scaling by a float.
        scaling_values = (
            [2] if name in {"median_absolute_error", "roc_curve"} else [2, 0.3]
        )
        for scaling in scaling_values:
            assert_allclose(
                weighted_score,
                metric(y1, y2, sample_weight=sample_weight * scaling),
                err_msg="%s sample_weight is not invariant under scaling" % name,
            )

    # Check that if number of samples in y_true and sample_weight are not
    # equal, meaningful error is raised.
    error_message = (
        r"Found input variables with inconsistent numbers of "
        r"samples: \[{}, {}, {}\]".format(
            _num_samples(y1), _num_samples(y2), _num_samples(sample_weight) * 2
        )
    )
    with pytest.raises(ValueError, match=error_message):
        metric(y1, y2, sample_weight=np.hstack([sample_weight, sample_weight]))


@pytest.mark.parametrize(
    "name",
    sorted(
        set(ALL_METRICS).intersection(set(REGRESSION_METRICS))
        - METRICS_WITHOUT_SAMPLE_WEIGHT
    ),
)
def test_regression_sample_weight_invariance(name):
    n_samples = 50
    random_state = check_random_state(0)
    # regression
    y_true = random_state.random_sample(size=(n_samples,))
    y_pred = random_state.random_sample(size=(n_samples,))
    sample_weight = np.arange(len(y_true))
    metric = ALL_METRICS[name]

    check_sample_weight_invariance(name, metric, y_true, y_pred, sample_weight)


# XXX: ValueError("Complex data not supported") propagates via the warnings
# machinery which is not thread-safe (at the time of CPython 3.13 at least).
@pytest.mark.thread_unsafe
@pytest.mark.parametrize(
    "name",
    sorted(
        set(ALL_METRICS).intersection(set(REGRESSION_METRICS))
        - METRICS_WITHOUT_SAMPLE_WEIGHT
    ),
)
def test_regression_with_invalid_sample_weight(name):
    # Check that `sample_weight` with incorrect length raises error
    n_samples = 50
    random_state = check_random_state(0)
    y_true = random_state.random_sample(size=(n_samples,))
    y_pred = random_state.random_sample(size=(n_samples,))
    metric = ALL_METRICS[name]

    sample_weight = random_state.random_sample(size=(n_samples - 1,))
    with pytest.raises(ValueError, match="Found input variables with inconsistent"):
        metric(y_true, y_pred, sample_weight=sample_weight)

    sample_weight = random_state.random_sample(size=(n_samples,))
    sample_weight[0] = np.inf
    with pytest.raises(ValueError, match="Input sample_weight contains infinity"):
        metric(y_true, y_pred, sample_weight=sample_weight)

    sample_weight[0] = np.nan
    with pytest.raises(ValueError, match="Input sample_weight contains NaN"):
        metric(y_true, y_pred, sample_weight=sample_weight)

    sample_weight = np.array([1 + 2j, 3 + 4j, 5 + 7j])
    with pytest.raises(ValueError, match="Complex data not supported"):
        metric(y_true[:3], y_pred[:3], sample_weight=sample_weight)

    sample_weight = random_state.random_sample(size=(n_samples * 2,)).reshape(
        (n_samples, 2)
    )
    with pytest.raises(ValueError, match="Sample weights must be 1D array or scalar"):
        metric(y_true, y_pred, sample_weight=sample_weight)


@pytest.mark.parametrize(
    "name",
    sorted(
        set(ALL_METRICS)
        - set(REGRESSION_METRICS)
        - METRICS_WITHOUT_SAMPLE_WEIGHT
        - METRIC_UNDEFINED_BINARY
    ),
)
def test_binary_sample_weight_invariance(name):
    # binary
    n_samples = 50
    random_state = check_random_state(0)
    y_true = random_state.randint(0, 2, size=(n_samples,))
    y_pred = random_state.randint(0, 2, size=(n_samples,))
    y_score = random_state.random_sample(size=(n_samples,))
    metric = ALL_METRICS[name]
    if name in (CONTINUOUS_CLASSIFICATION_METRICS | CURVE_METRICS.keys()):
        check_sample_weight_invariance(name, metric, y_true, y_score)
    else:
        check_sample_weight_invariance(name, metric, y_true, y_pred)


@pytest.mark.parametrize(
    "name",
    sorted(
        set(ALL_METRICS)
        - set(REGRESSION_METRICS)
        - METRICS_WITHOUT_SAMPLE_WEIGHT
        - METRIC_UNDEFINED_BINARY_MULTICLASS
    ),
)
def test_multiclass_sample_weight_invariance(name):
    # multiclass
    n_samples = 50
    random_state = check_random_state(0)
    y_true = random_state.randint(0, 5, size=(n_samples,))
    y_pred = random_state.randint(0, 5, size=(n_samples,))
    y_score = random_state.random_sample(size=(n_samples, 5))
    metric = ALL_METRICS[name]
    if name in CONTINUOUS_CLASSIFICATION_METRICS:
        # softmax
        temp = np.exp(-y_score)
        y_score_norm = temp / temp.sum(axis=-1).reshape(-1, 1)
        check_sample_weight_invariance(name, metric, y_true, y_score_norm)
    else:
        check_sample_weight_invariance(name, metric, y_true, y_pred)


@pytest.mark.parametrize(
    "name",
    sorted(
        (MULTILABELS_METRICS | CONTINUOUS_MULTILABEL_METRICS)
        - METRICS_WITHOUT_SAMPLE_WEIGHT
    ),
)
def test_multilabel_sample_weight_invariance(name):
    # multilabel indicator
    random_state = check_random_state(0)
    _, ya = make_multilabel_classification(
        n_features=1, n_classes=10, random_state=0, n_samples=50, allow_unlabeled=False
    )
    _, yb = make_multilabel_classification(
        n_features=1, n_classes=10, random_state=1, n_samples=50, allow_unlabeled=False
    )
    y_true = np.vstack([ya, yb])
    y_pred = np.vstack([ya, ya])
    y_score = random_state.uniform(size=y_true.shape)

    # Some metrics (e.g. log_loss) require y_score to be probabilities (sum to 1)
    y_score /= y_score.sum(axis=1, keepdims=True)

    metric = ALL_METRICS[name]
    if name in CONTINUOUS_CLASSIFICATION_METRICS:
        check_sample_weight_invariance(name, metric, y_true, y_score)
    else:
        check_sample_weight_invariance(name, metric, y_true, y_pred)


@pytest.mark.parametrize(
    "name",
    sorted(MULTIOUTPUT_METRICS - METRICS_WITHOUT_SAMPLE_WEIGHT),
)
def test_multioutput_sample_weight_invariance(name):
    random_state = check_random_state(0)
    y_true = random_state.uniform(0, 2, size=(20, 5))
    y_pred = random_state.uniform(0, 2, size=(20, 5))

    metric = ALL_METRICS[name]
    check_sample_weight_invariance(name, metric, y_true, y_pred)


def test_no_averaging_labels():
    # test labels argument when not using averaging
    # in multi-class and multi-label cases
    y_true_multilabel = np.array([[1, 1, 0, 0], [1, 1, 0, 0]])
    y_pred_multilabel = np.array([[0, 0, 1, 1], [0, 1, 1, 0]])
    y_true_multiclass = np.array([0, 1, 2])
    y_pred_multiclass = np.array([0, 2, 3])
    labels = np.array([3, 0, 1, 2])
    _, inverse_labels = np.unique(labels, return_inverse=True)

    for name in METRICS_WITH_AVERAGING:
        for y_true, y_pred in [
            [y_true_multiclass, y_pred_multiclass],
            [y_true_multilabel, y_pred_multilabel],
        ]:
            if name not in MULTILABELS_METRICS and y_pred.ndim > 1:
                continue

            metric = ALL_METRICS[name]

            score_labels = metric(y_true, y_pred, labels=labels, average=None)
            score = metric(y_true, y_pred, average=None)
            assert_array_equal(score_labels, score[inverse_labels])


@pytest.mark.parametrize(
    "name", sorted(MULTILABELS_METRICS - {"multilabel_confusion_matrix"})
)
def test_multilabel_label_permutations_invariance(name):
    random_state = check_random_state(0)
    n_samples, n_classes = 20, 4

    y_true = random_state.randint(0, 2, size=(n_samples, n_classes))
    y_score = random_state.randint(0, 2, size=(n_samples, n_classes))

    metric = ALL_METRICS[name]
    score = metric(y_true, y_score)

    for perm in permutations(range(n_classes), n_classes):
        y_score_perm = y_score[:, perm]
        y_true_perm = y_true[:, perm]

        current_score = metric(y_true_perm, y_score_perm)
        assert_almost_equal(score, current_score)


@pytest.mark.parametrize(
    "name", sorted(CONTINUOUS_MULTILABEL_METRICS | MULTIOUTPUT_METRICS)
)
def test_continuous_multilabel_multioutput_permutations_invariance(name):
    random_state = check_random_state(0)
    n_samples, n_classes = 20, 4
    y_true = random_state.randint(0, 2, size=(n_samples, n_classes))
    y_score = random_state.uniform(size=y_true.shape)

    # Some metrics (e.g. log_loss) require y_score to be probabilities (sum to 1)
    y_score /= y_score.sum(axis=1, keepdims=True)

    # Makes sure all samples have at least one label. This works around errors
    # when running metrics where average="sample"
    y_true[y_true.sum(1) == 4, 0] = 0
    y_true[y_true.sum(1) == 0, 0] = 1

    metric = ALL_METRICS[name]
    score = metric(y_true, y_score)

    for perm in permutations(range(n_classes), n_classes):
        y_score_perm = y_score[:, perm]
        y_true_perm = y_true[:, perm]

        current_score = metric(y_true_perm, y_score_perm)
        if metric == mean_absolute_percentage_error:
            assert np.isfinite(current_score)
            assert current_score > 1e6
            # Here we are not comparing the values in case of MAPE because
            # whenever y_true value is exactly zero, the MAPE value doesn't
            # signify anything. Thus, in this case we are just expecting
            # very large finite value.
        else:
            assert_almost_equal(score, current_score)


@pytest.mark.parametrize(
    "name",
    sorted(set(CONTINUOUS_CLASSIFICATION_METRICS) - METRIC_UNDEFINED_BINARY_MULTICLASS),
)
def test_continuous_metric_permutation_invariance(name):
    n_samples, n_classes = 100, 3
    random_state = check_random_state(0)

    y_score = random_state.rand(n_samples, n_classes)
    temp = np.exp(-y_score)
    y_score = temp / temp.sum(axis=-1).reshape(-1, 1)
    y_true = random_state.randint(0, n_classes, size=n_samples)

    metric = ALL_METRICS[name]
    score = metric(y_true, y_score)
    for perm in permutations(range(n_classes), n_classes):
        inverse_perm = np.zeros(n_classes, dtype=int)
        inverse_perm[list(perm)] = np.arange(n_classes)
        y_score_perm = y_score[:, inverse_perm]
        y_true_perm = np.take(perm, y_true)

        current_score = metric(y_true_perm, y_score_perm)
        assert_almost_equal(score, current_score)


@pytest.mark.parametrize(
    "y1",
    [
        np.array(["spam"] * 3 + ["eggs"] * 2, dtype=object),  # str object
        np.array(["spam"] * 3 + ["eggs"] * 2),  # fixed width str
        np.array(["spam"] * 3 + ["eggs"] * 2),  # list
    ],
)
@pytest.mark.parametrize("metric_name", CLASSIFICATION_METRICS)
def test_metrics_consistent_type_error(y1, metric_name):
    # check that an understable message is raised when the type between y_true
    # and y_pred mismatch
    rng = np.random.RandomState(42)
    n_samples = 5

    y2 = rng.randint(0, 2, size=n_samples)

    err_msg = r"Mix of label input types \(string and number\)"
    with pytest.raises(ValueError, match=err_msg):
        CLASSIFICATION_METRICS[metric_name](y1, y2)


@pytest.mark.parametrize(
    "metric, y_pred_threshold",
    [
        (average_precision_score, True),
        (brier_score_loss, True),
        (f1_score, False),
        (partial(fbeta_score, beta=1), False),
        (jaccard_score, False),
        (precision_recall_curve, True),
        (precision_score, False),
        (recall_score, False),
        (roc_curve, True),
    ],
)
@pytest.mark.parametrize("dtype_y_str", [str, object])
def test_metrics_pos_label_error_str(metric, y_pred_threshold, dtype_y_str):
    # check that the error message if `pos_label` is not specified and the
    # targets is made of strings.
    rng = np.random.RandomState(42)
    y1 = np.array(["spam"] * 3 + ["eggs"] * 2, dtype=dtype_y_str)
    y2 = rng.randint(0, 2, size=y1.size)

    if not y_pred_threshold:
        y2 = np.array(["spam", "eggs"], dtype=dtype_y_str)[y2]

    err_msg_pos_label_None = (
        "y_true takes value in {'eggs', 'spam'} and pos_label is not "
        "specified: either make y_true take value in {0, 1} or {-1, 1} or "
        "pass pos_label explicit"
    )
    err_msg_pos_label_1 = re.escape(
        "pos_label=1 is not a valid label. It should be one of ['eggs' 'spam']"
    )

    pos_label_default = signature(metric).parameters["pos_label"].default

    err_msg = err_msg_pos_label_1 if pos_label_default == 1 else err_msg_pos_label_None
    with pytest.raises(ValueError, match=err_msg):
        metric(y1, y2)


@pytest.mark.parametrize("check", (_check_targets, _check_reg_targets))
def test_check_targets_array_api(check):
    """Ensure `check` returns arrays in the correct namespace and device."""
    xp, _ = _array_api_for_tests("array_api_strict")
    y_pred = np.asarray([[0, 0, 0, 1], [1, 0, 1, 1], [0, 0, 0, 1]])
    y_pred_xp = xp.asarray(y_pred)

    kwarg = (
        {"multioutput": np.asarray([0.2, 0.2, 0.25, 0.35])}
        if check is _check_reg_targets
        else {}
    )
    with config_context(array_api_dispatch=True):
        # Do not pass `xp` and `device`
        outputs = check(
            y_true=np.asarray([[1, 0, 0, 1], [0, 1, 1, 1], [1, 1, 0, 1]]),
            y_pred=y_pred_xp,
            sample_weight=np.asarray([1, 1, 2]),
            **kwarg,
        )
        for output in outputs[1:]:
            assert get_namespace(output)[0] == xp
            assert array_device(output) == array_device(y_pred_xp)

        # Pass `xp` and `device`
        outputs = check(
            y_true=np.asarray([[1, 0, 0, 1], [0, 1, 1, 1], [1, 1, 0, 1]]),
            y_pred=y_pred,
            sample_weight=np.asarray([1, 1, 2]),
            xp=xp,
            device=array_device(y_pred_xp),
            **kwarg,
        )
        for output in outputs[1:]:
            assert get_namespace(output)[0] == xp
            assert array_device(output) == array_device(y_pred_xp)


def check_array_api_metric(
    metric, array_namespace, device_name, dtype_name, a_np, b_np, **metric_kwargs
):
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)

    a_xp = xp.asarray(a_np, device=device)
    b_xp = xp.asarray(b_np, device=device)

    with config_context(array_api_dispatch=False):
        metric_np = metric(a_np, b_np, **metric_kwargs)

    if metric_kwargs.get("sample_weight") is not None:
        metric_kwargs["sample_weight"] = xp.asarray(
            metric_kwargs["sample_weight"], device=device
        )

    multioutput = metric_kwargs.get("multioutput")
    if isinstance(multioutput, np.ndarray):
        metric_kwargs["multioutput"] = xp.asarray(multioutput, device=device)

    # When array API dispatch is disabled, and np.asarray works (for example PyTorch
    # with CPU device), calling the metric function with such numpy compatible inputs
    # should work (albeit by implicitly converting to numpy arrays instead of
    # dispatching to the array library).
    try:
        np.asarray(a_xp)
        np.asarray(b_xp)
        numpy_as_array_works = True
    except (TypeError, RuntimeError, ValueError):
        # PyTorch with CUDA device and CuPy raise TypeError consistently.
        # array-api-strict chose to raise RuntimeError instead. NumPy raises
        # a ValueError if the `__array__` dunder does not return an array.
        # Exception type may need to be updated in the future for other libraries.
        numpy_as_array_works = False

    def _check_metric_matches(metric_a, metric_b, convert_a=False):
        if convert_a:
            metric_a = move_to(xp.asarray(metric_a), xp=np, device="cpu")
        assert_allclose(metric_a, metric_b, atol=_atol_for_type(dtype_name))

    def _check_each_metric_matches(metric_a, metric_b, convert_a=False):
        for metric_a_val, metric_b_val in zip(metric_a, metric_b):
            _check_metric_matches(metric_a_val, metric_b_val, convert_a=convert_a)

    if numpy_as_array_works:
        metric_xp = metric(a_xp, b_xp, **metric_kwargs)

        _check_metric_matches(metric_xp, metric_np)

        metric_xp_mixed_1 = metric(a_np, b_xp, **metric_kwargs)
        _check_metric_matches(metric_xp_mixed_1, metric_np)

        metric_xp_mixed_2 = metric(a_xp, b_np, **metric_kwargs)
        _check_metric_matches(metric_xp_mixed_2, metric_np)

    with config_context(array_api_dispatch=True):
        metric_xp = metric(a_xp, b_xp, **metric_kwargs)

        # Handle cases where there are multiple return values, e.g. roc_curve:
        if isinstance(metric_xp, tuple):
            _check_each_metric_matches(metric_xp, metric_np, convert_a=True)
        else:
            _check_metric_matches(metric_xp, metric_np, convert_a=True)


def check_array_api_binary_classification_metric(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    y_true_np = np.array([0, 0, 1, 1])
    y_pred_np = np.array([0, 1, 0, 1])

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=None,
    )

    sample_weight = np.array([0.0, 0.1, 2.0, 1.0], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=sample_weight,
    )


def check_array_api_multiclass_classification_metric(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    y_true_np = np.array([0, 1, 2, 3])
    y_pred_np = np.array([0, 1, 0, 2])

    if metric_name == "average_precision_score":
        # we need y_pred_nd to be of shape (n_samples, n_classes)
        y_pred_np = np.array(
            [
                [0.7, 0.2, 0.05, 0.05],
                [0.1, 0.8, 0.05, 0.05],
                [0.1, 0.1, 0.7, 0.1],
                [0.05, 0.05, 0.1, 0.8],
            ],
            dtype=dtype_name,
        )

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=None,
    )

    if metric_name not in METRICS_WITHOUT_SAMPLE_WEIGHT:
        sample_weight = np.array([0.0, 0.1, 2.0, 1.0], dtype=dtype_name)

        check_array_api_metric(
            metric,
            array_namespace,
            device_name,
            dtype_name,
            a_np=y_true_np,
            b_np=y_pred_np,
            sample_weight=sample_weight,
        )


def check_array_api_multilabel_classification_metric(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    y_true_np = np.array([[1, 1], [0, 1], [0, 0]], dtype=dtype_name)
    y_pred_np = np.array([[1, 1], [1, 1], [1, 1]], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=None,
    )

    sample_weight = np.array([0.0, 0.1, 2.0], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=sample_weight,
    )


def check_array_api_binary_continuous_classification_metric(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    y_true_np = np.array([1, 0, 1, 0])
    y_prob_np = np.array([0.5, 0.2, 0.7, 0.6], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_prob_np,
        sample_weight=None,
    )

    sample_weight = np.array([1, 2, 3, 1], dtype=dtype_name)
    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_prob_np,
        sample_weight=sample_weight,
    )


def check_array_api_multiclass_continuous_classification_metric(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    y_true_np = np.array([0, 1, 2, 3])
    y_prob_np = np.array(
        [
            [0.5, 0.2, 0.2, 0.1],
            [0.4, 0.4, 0.1, 0.1],
            [0.1, 0.1, 0.7, 0.1],
            [0.1, 0.2, 0.6, 0.1],
        ],
        dtype=dtype_name,
    )

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_prob_np,
        sample_weight=None,
    )

    if metric_name not in METRICS_WITHOUT_SAMPLE_WEIGHT:
        sample_weight = np.array([1, 2, 3, 1], dtype=dtype_name)

        check_array_api_metric(
            metric,
            array_namespace,
            device_name,
            dtype_name,
            a_np=y_true_np,
            b_np=y_prob_np,
            sample_weight=sample_weight,
        )


def check_array_api_multilabel_continuous_classification_metric(
    metric_name, metric, array_namespace, device, dtype_name
):
    y_true_np = np.array(
        [
            [0, 0, 1, 1],
            [1, 0, 1, 0],
            [0, 1, 0, 0],
            [1, 1, 0, 1],
        ],
        dtype=dtype_name,
    )
    y_prob_np = np.array(
        [
            [0.15, 0.27, 0.46, 0.12],
            [0.33, 0.38, 0.06, 0.23],
            [0.06, 0.28, 0.03, 0.63],
            [0.14, 0.31, 0.26, 0.29],
        ],
        dtype=dtype_name,
    )

    check_array_api_metric(
        metric,
        array_namespace,
        device,
        dtype_name,
        a_np=y_true_np,
        b_np=y_prob_np,
        sample_weight=None,
    )

    sample_weight = np.array([1, 2, 3, 1], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device,
        dtype_name,
        a_np=y_true_np,
        b_np=y_prob_np,
        sample_weight=sample_weight,
    )


def check_array_api_regression_metric(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    if metric_name == "mean_poisson_deviance" and sp_version < parse_version("1.14.0"):
        pytest.skip(
            "mean_poisson_deviance's dependency `xlogy` is available as of scipy 1.14.0"
        )

    y_true_np = np.array([2.0, 0.1, 1.0, 4.0], dtype=dtype_name)
    y_pred_np = np.array([0.5, 0.5, 2, 2], dtype=dtype_name)

    metric_kwargs = {}
    metric_params = signature(metric).parameters

    if "sample_weight" in metric_params:
        metric_kwargs["sample_weight"] = None

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        **metric_kwargs,
    )

    if "sample_weight" in metric_params:
        metric_kwargs["sample_weight"] = np.array(
            [0.1, 2.0, 1.5, 0.5], dtype=dtype_name
        )

        check_array_api_metric(
            metric,
            array_namespace,
            device_name,
            dtype_name,
            a_np=y_true_np,
            b_np=y_pred_np,
            **metric_kwargs,
        )


def check_array_api_regression_metric_multioutput(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    y_true_np = np.array([[1, 3, 2], [1, 2, 2]], dtype=dtype_name)
    y_pred_np = np.array([[1, 4, 4], [1, 1, 1]], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=None,
    )

    sample_weight = np.array([0.1, 2.0], dtype=dtype_name)

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        sample_weight=sample_weight,
    )

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        multioutput=np.array([0.1, 0.3, 0.7], dtype=dtype_name),
    )

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=y_true_np,
        b_np=y_pred_np,
        multioutput="raw_values",
    )


def check_array_api_metric_pairwise(
    metric_name, metric, array_namespace, device_name, dtype_name
):
    X_np = np.array([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]], dtype=dtype_name)
    Y_np = np.array([[0.2, 0.3, 0.4], [0.5, 0.6, 0.7]], dtype=dtype_name)

    metric_kwargs = {}
    if "dense_output" in signature(metric).parameters:
        metric_kwargs["dense_output"] = False
        check_array_api_metric(
            metric,
            array_namespace,
            device_name,
            dtype_name,
            a_np=X_np,
            b_np=Y_np,
            **metric_kwargs,
        )
        metric_kwargs["dense_output"] = True

    check_array_api_metric(
        metric,
        array_namespace,
        device_name,
        dtype_name,
        a_np=X_np,
        b_np=Y_np,
        **metric_kwargs,
    )


def yield_metric_checker_combinations():
    ALL_METRICS_INCL_PAIRWISE = {**ALL_METRICS, **PAIRWISE_METRICS}
    for name in sorted(
        ALL_METRICS_INCL_PAIRWISE.keys() - METRICS_NOT_SUPPORTING_ARRAY_API
    ):
        metric = ALL_METRICS_INCL_PAIRWISE[name]

        if name in CLASSIFICATION_METRICS:
            if name not in METRIC_UNDEFINED_BINARY:
                yield name, metric, check_array_api_binary_classification_metric
            if name not in METRIC_UNDEFINED_MULTICLASS:
                yield name, metric, check_array_api_multiclass_classification_metric
            if name in MULTILABELS_METRICS:
                yield name, metric, check_array_api_multilabel_classification_metric

        elif name in CONTINUOUS_CLASSIFICATION_METRICS:
            if name not in METRIC_UNDEFINED_BINARY:
                yield (
                    name,
                    metric,
                    check_array_api_binary_continuous_classification_metric,
                )
            if name not in METRIC_UNDEFINED_MULTICLASS:
                yield (
                    name,
                    metric,
                    check_array_api_multiclass_continuous_classification_metric,
                )
            if name in CONTINUOUS_MULTILABEL_METRICS:
                yield (
                    name,
                    metric,
                    check_array_api_multilabel_continuous_classification_metric,
                )

        elif name in CURVE_METRICS:
            yield name, metric, check_array_api_binary_classification_metric

        elif name in REGRESSION_METRICS:
            yield name, metric, check_array_api_regression_metric
            if name in MULTIOUTPUT_METRICS:
                yield name, metric, check_array_api_regression_metric_multioutput

        elif name in PAIRWISE_METRICS:
            yield name, metric, check_array_api_metric_pairwise


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
@pytest.mark.parametrize(
    "metric_name, metric, check_func", yield_metric_checker_combinations()
)
def test_array_api_compliance(
    metric_name, metric, array_namespace, device_name, dtype_name, check_func
):
    check_func(metric_name, metric, array_namespace, device_name, dtype_name)


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
def test_mean_gaussian_log_loss_array_api_y_std(
    array_namespace, device_name, dtype_name
):
    # The common checks only pass a NumPy `y_std`, so check one in the namespace of
    # `y_pred` here, including an integer one that must be cast to its dtype.
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    y_true = np.array([[2.0, 0.1], [1.0, 4.0], [0.5, 3.0]], dtype=dtype_name)
    y_pred = np.array([[0.5, 0.5], [2.0, 2.0], [1.0, 2.5]], dtype=dtype_name)
    y_std = np.array([[1.0, 2.0], [0.5, 1.0], [2.0, 1.5]], dtype=dtype_name)
    y_std_int = np.array([[1, 2], [2, 1], [3, 1]])
    expected = mean_gaussian_log_loss(y_true, y_pred, y_std)
    expected_int = mean_gaussian_log_loss(y_true, y_pred, y_std_int)
    expected_raw = mean_gaussian_log_loss(
        y_true, y_pred, y_std, multioutput="raw_values"
    )

    y_true_xp = xp.asarray(y_true, device=device)
    y_pred_xp = xp.asarray(y_pred, device=device)
    y_std_xp = xp.asarray(y_std, device=device)
    y_std_int_xp = xp.asarray(y_std_int, device=device)
    atol = _atol_for_type(dtype_name)
    with config_context(array_api_dispatch=True):
        # y_std in the namespace of y_pred, and a NumPy y_std with a non-NumPy y_pred.
        for y_std_input in [y_std_xp, y_std]:
            loss = mean_gaussian_log_loss(y_true_xp, y_pred_xp, y_std_input)
            assert_allclose(loss, expected, atol=atol)

        for y_std_input in [y_std_int_xp, y_std_int]:
            loss = mean_gaussian_log_loss(y_true_xp, y_pred_xp, y_std_input)
            assert_allclose(loss, expected_int, atol=atol)

        raw = mean_gaussian_log_loss(
            y_true_xp, y_pred_xp, y_std_xp, multioutput="raw_values"
        )
        assert get_namespace(raw)[0] == get_namespace(y_pred_xp)[0]
        assert array_device(raw) == array_device(y_pred_xp)
        assert_allclose(_convert_to_numpy(raw, xp), expected_raw, atol=atol)


def _check_output(out_np, out_xp, xp_to, y2_xp, msg=""):
    if isinstance(out_np, float):
        assert isinstance(out_xp, float), (
            f"{msg} Type mismatch; got {type(out_xp)}, expected float."
        )
    elif hasattr(out_np, "shape"):
        assert hasattr(out_xp, "shape"), (
            f"{msg} Type mismatch; got {type(out_xp)}, expected array-like."
        )
        assert (out_xp_ns := get_namespace(out_xp)[0]) == xp_to, (
            f"{msg} Namespace mismatch; got {out_xp_ns}, expected {xp_to}"
        )
        assert (out_xp_device := array_device(out_xp)) == (
            y2_xp_device := array_device(y2_xp)
        ), f"{msg} Device mismatch; got {out_xp_device}, expected {y2_xp_device}"
    # `classification_report` returns str (with default `output_dict=False`)
    elif isinstance(out_np, str):
        assert isinstance(out_xp, str), (
            f"{msg} Type mismatch; got {type(out_xp)}, expected string."
        )


@pytest.mark.parametrize(
    "other_ns_and_device, y_pred_ns_and_device",
    [
        pytest.param(*args[:2], id=args[2])
        for args in yield_mixed_namespace_input_permutations()
    ],
)
@pytest.mark.parametrize(
    "metric_name", sorted(ALL_METRICS.keys() - METRICS_NOT_SUPPORTING_ARRAY_API)
)
def test_mixed_array_api_namespace_input_compliance(
    metric_name, other_ns_and_device, y_pred_ns_and_device
):
    """Check `y_true` and `sample_weight` follows `y_pred` for mixed namespace inputs.

    Compares the output for all-numpy vs mixed-type inputs.
    If the output is a float, checks that both all-numpy and mixed-type inputs return
    a float.
    If output is an array, checks it is of the same namespace and device as `y_pred`
    (`y_pred_ns_and_device`).
    If the output is a tuple, checks that each element, whether float or array,
    is correct, as detailed above.
    """
    xp_y_pred, device_y_pred = _array_api_for_tests(
        y_pred_ns_and_device.xp, device_name=y_pred_ns_and_device.device
    )
    xp_other, device_other = _array_api_for_tests(
        other_ns_and_device.xp, device_name=other_ns_and_device.device
    )

    metric = ALL_METRICS[metric_name]

    data_all = {
        "binary": ([0, 0, 1, 1], [0, 1, 0, 1]),
        "label_indicator_thresholded": (
            [[1, 0], [1, 0], [1, 1], [0, 0]],
            [[1, 1], [1, 0], [0, 1], [0, 0]],
        ),
        "binary_continuous": ([1, 0, 1, 0], [0.5, 0.2, 0.7, 0.6]),
        "label_indicator_continuous": (
            [[1, 0], [1, 0], [1, 0], [1, 1]],
            [[0.5, 0.2], [0.7, 0.6], [0.6, 0.4], [0.2, 0.7]],
        ),
        "regression_integer": ([2, 1, 3, 4], [2, 1, 2, 2]),
        "regression_continuous": ([2.1, 1.0, 3.0, 4.0], [2.2, 1.1, 2.0, 2.0]),
        "regression_multioutput": (
            [[1, 0, 0, 1], [0, 1, 1, 1], [1, 1, 0, 1], [1, 0, 0, 1]],
            [[0, 0, 0, 1], [1, 0, 1, 1], [0, 0, 0, 1], [1, 1, 0, 0]],
        ),
    }
    sample_weight = [1, 1, 2, 2]
    multioutput = [0.2, 0.5, 0.1, 0.2]

    # Deal with max mps float precision being float32
    def _get_dtype(data, xp, device):
        # Assume list is all float if first element is float
        if isinstance(data[0], float):
            dtype = _max_precision_float_dtype(xp, device)
        else:
            dtype = xp.int64
        return dtype

    if metric_name in CLASSIFICATION_METRICS.keys():
        # Note we currently do not handle metrics that are undefined for binary
        # and are not multilabel
        if metric_name in (METRIC_UNDEFINED_BINARY & MULTILABELS_METRICS):
            data_cases = ["label_indicator_thresholded"]
        else:
            data_cases = ["binary"]
    elif metric_name in {**CONTINUOUS_CLASSIFICATION_METRICS, **CURVE_METRICS}:
        if metric_name not in METRIC_UNDEFINED_BINARY:
            data_cases = ["binary_continuous"]
        else:
            data_cases = ["label_indicator_continuous"]
    elif metric_name in REGRESSION_METRICS:
        data_cases = ["regression_integer", "regression_continuous"]
        if metric_name in MULTIOUTPUT_METRICS:
            data_cases.append("regression_multioutput")

    with config_context(array_api_dispatch=True):
        for data_case in data_cases:
            y1, y2 = data_all[data_case]

            dtype = _get_dtype(y1, xp_other, device_other)
            y1_xp = xp_other.asarray(y1, device=device_other, dtype=dtype)

            metric_kwargs_xp = {}
            metric_kwargs_np = {}
            if metric_name not in METRICS_WITHOUT_SAMPLE_WEIGHT:
                sample_weight_np = np.array(sample_weight)
                metric_kwargs_np.update({"sample_weight": sample_weight_np})
                # Use `other_ns_and_device` for `sample_weight` as well
                sample_weight_xp = xp_other.asarray(
                    sample_weight_np, device=device_other
                )
                metric_kwargs_xp.update({"sample_weight": sample_weight_xp})
            if data_case == "regression_multioutput":
                # Use float32 to avoid MPS max float
                multioutput_np = np.array(multioutput, dtype=np.float32)
                metric_kwargs_np.update({"multioutput": multioutput_np})
                # Use `other_ns_and_device` for `multioutput` as well
                multioutput_xp = xp_other.asarray(multioutput_np, device=device_other)
                metric_kwargs_xp.update({"multioutput": multioutput_xp})

            dtype = _get_dtype(y2, xp_y_pred, device_y_pred)
            y2_xp = xp_y_pred.asarray(y2, device=device_y_pred, dtype=dtype)

            metric_xp = metric(y1_xp, y2_xp, **metric_kwargs_xp)
            metric_np = metric(y1, y2, **metric_kwargs_np)

            msg = (
                f"Output incorrect for mixed namespace and device array input to "
                f"{metric_name}, for {data_case} case."
            )
            if isinstance(metric_np, Tuple):
                for out_np, out_xp in zip(metric_np, metric_xp):
                    _check_output(out_np, out_xp, xp_y_pred, y2_xp, msg=msg)
            else:
                _check_output(metric_np, metric_xp, xp_y_pred, y2_xp, msg=msg)


# Check thresholded classification metrics, minus multilabel ranking metrics
# (`METRIC_UNDEFINED_BINARY`), which take label indicator input (and thus never
# string input).
@pytest.mark.parametrize(
    "metric_name",
    sorted(
        (
            CLASSIFICATION_METRICS.keys()
            - (METRIC_UNDEFINED_BINARY | METRICS_NOT_SUPPORTING_ARRAY_API)
        )
    ),
)
@skip_if_array_api_compat_not_configured
def test_array_api_classification_string_input(metric_name):
    """Check string inputs accepted with array API dispatch enabled.

    All thresholded classification metrics that do not require label indicator format
    input should work when both inputs (e.g.,`y_true` and `y_pred`) are string (numpy
    namespace only) and dispatch is enabled.
    Note thresholded classification metrics do not support mixed string and numeric
    inputs.
    """
    metric = ALL_METRICS[metric_name]
    y_true = np.array(["a", "b", "a", "a"])
    y_pred = np.array(["a", "b", "b", "a"])

    kwargs = {}
    if metric_name in METRICS_WITH_POS_LABEL:
        kwargs["pos_label"] = "a"

    with config_context(array_api_dispatch=False):
        metric_disabled = metric(y_true, y_pred, **kwargs)

    with config_context(array_api_dispatch=True):
        metric_enabled = metric(y_true, y_pred, **kwargs)
        _check_output(metric_disabled, metric_enabled, get_namespace(y_pred)[0], y_pred)


@pytest.mark.parametrize(
    "metric_name",
    sorted(
        (
            CLASSIFICATION_METRICS.keys()
            - (METRIC_UNDEFINED_BINARY | METRICS_NOT_SUPPORTING_ARRAY_API)
        )
    ),
)
def test_array_api_mixed_pandas_integer_input(metric_name):
    """Check that mixed pandas and array API integer inputs are accepted."""
    pd = pytest.importorskip("pandas")
    xp, device = _array_api_for_tests("array_api_strict", "device1", "float64")
    metric = ALL_METRICS[metric_name]
    y_true = pd.Series([1, 2, 1, 1], dtype="int64")
    y_pred = xp.asarray([1, 2, 2, 1], dtype=xp.int64, device=device)

    kwargs = {}
    if metric_name in METRICS_WITH_POS_LABEL:
        kwargs["pos_label"] = 1

    with config_context(array_api_dispatch=False):
        metric_disabled = metric(y_true, move_to(y_pred, xp=np, device="cpu"), **kwargs)

    with config_context(array_api_dispatch=True):
        metric_enabled = metric(y_true, y_pred, **kwargs)
        _check_output(metric_disabled, metric_enabled, get_namespace(y_pred)[0], y_pred)


@pytest.mark.parametrize(
    "array_namespace, device_name, dtype_name",
    yield_namespace_device_dtype_combinations(),
)
# All continuous classification metrics, minus multilabel ranking metrics
# (`METRIC_UNDEFINED_BINARY`), which take label indicator input (and thus never
# string input)
@pytest.mark.parametrize(
    "metric_name",
    sorted(
        ((CONTINUOUS_CLASSIFICATION_METRICS.keys()) | set(CURVE_METRICS.keys()))
        - (METRIC_UNDEFINED_BINARY | METRICS_NOT_SUPPORTING_ARRAY_API)
    ),
)
@pytest.mark.parametrize("label_type", ["string", "categorical"])
def test_array_api_classification_mixed_string_numeric_input(
    metric_name, array_namespace, device_name, dtype_name, label_type
):
    """Check string inputs and numeric inputs from mixed namespace and devices accepted.

    Non-thresholded (aka continuous/ranking) classification metrics should accept
    a mix of string and numeric inputs (numeric input should be able to be of
    any supported namespace/device), with array API dispatch enabled.
    """
    xp, device = _array_api_for_tests(array_namespace, device_name, dtype_name)
    metric = ALL_METRICS[metric_name]

    # Binary
    if label_type == "categorical":
        pd = pytest.importorskip("pandas")
        y_true = pd.Series(["a", "b", "a", "a"], dtype="category")
    else:
        y_true = np.array(["a", "b", "a", "a"])
    y_prob_np = np.array([0.5, 0.2, 0.7, 0.6], dtype=dtype_name)
    y_prob_xp = xp.asarray(y_prob_np, device=device)

    kwargs = {}
    if metric_name in METRICS_WITH_POS_LABEL:
        kwargs["pos_label"] = "a"

    with config_context(array_api_dispatch=True):
        metric_np = metric(y_true, y_prob_np, **kwargs)
        metric_xp = metric(y_true, y_prob_xp, **kwargs)

        msg = (
            "Output incorrect for string y_true and numeric y_prob input to "
            "classification metric, for binary case."
        )
        if isinstance(metric_np, Tuple):
            for out_np, out_xp in zip(metric_np, metric_xp):
                _check_output(out_np, out_xp, xp, y_prob_xp, msg=msg)
        else:
            _check_output(metric_np, metric_xp, xp, y_prob_xp, msg=msg)

    # Multiclass
    if metric_name not in METRIC_UNDEFINED_MULTICLASS:
        if label_type == "categorical":
            y_true = pd.Series(["a", "b", "c", "d"], dtype="category")
        else:
            y_true = np.array(["a", "b", "c", "d"])
        y_prob_np = np.array(
            [
                [0.5, 0.2, 0.2, 0.1],
                [0.4, 0.4, 0.1, 0.1],
                [0.1, 0.1, 0.7, 0.1],
                [0.1, 0.2, 0.6, 0.1],
            ],
            dtype=dtype_name,
        )
        y_prob_xp = xp.asarray(y_prob_np, device=device)

        with config_context(array_api_dispatch=True):
            metric_np = metric(y_true, y_prob_np)
            metric_xp = metric(y_true, y_prob_xp)

            msg = (
                "Output incorrect for string y_true and numeric y_prob input to "
                "classification metric, for multiclass case."
            )
            if isinstance(metric_np, Tuple):
                for out_np, out_xp in zip(metric_np, metric_xp):
                    _check_output(out_np, out_xp, xp, y_prob_xp, msg=msg)
            else:
                _check_output(metric_np, metric_xp, xp, y_prob_xp, msg=msg)


@pytest.mark.parametrize("df_lib_name", ["pandas", "polars"])
@pytest.mark.parametrize("metric_name", sorted(ALL_METRICS))
def test_metrics_dataframe_series(metric_name, df_lib_name):
    df_lib = pytest.importorskip(df_lib_name)

    y_pred = df_lib.Series([0.0, 1.0, 0, 1.0])
    y_true = df_lib.Series([1.0, 0.0, 0.0, 0.0])

    metric = ALL_METRICS[metric_name]
    try:
        expected_metric = metric(y_pred.to_numpy(), y_true.to_numpy())
    except ValueError:
        pytest.skip(f"{metric_name} can not deal with 1d inputs")

    assert_allclose(metric(y_pred, y_true), expected_metric)


@pytest.mark.parametrize("name", sorted(ALL_METRICS))
def test_returned_value_consistency(name):
    """Ensure that the returned values of all metrics are consistent.

    It can either be a float, a numpy array, or a tuple of floats or numpy arrays.
    It should not be a numpy float64 or float32.
    """

    rng = np.random.RandomState(0)
    y_true = rng.randint(0, 2, size=(20,))
    y_pred = rng.randint(0, 2, size=(20,))

    if name in METRICS_REQUIRE_POSITIVE_Y:
        y_true, y_pred = _require_positive_targets(y_true, y_pred)

    if name in METRIC_UNDEFINED_BINARY:
        y_true = rng.randint(0, 2, size=(20, 3))
        y_pred = rng.randint(0, 2, size=(20, 3))

    metric = ALL_METRICS[name]
    score = metric(y_true, y_pred)

    assert isinstance(score, (float, np.ndarray, tuple))
    assert not isinstance(score, (np.float64, np.float32))

    if isinstance(score, tuple):
        assert all(isinstance(v, float) for v in score) or all(
            isinstance(v, np.ndarray) for v in score
        )
