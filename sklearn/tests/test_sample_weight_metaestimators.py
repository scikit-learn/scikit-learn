"""Tests that composed meta-estimators honor integer ``sample_weight``.

The equivalence test compares top-level predictions of real meta-estimators
fitted with integer weights against the same estimators fitted on repeated
rows. When the estimator has a ``cv`` parameter, repeated group ids keep each
row and its copies in the same ``LeaveOneGroupOut`` fold. Grid searches also
compare ``cv_results_`` scores, which depend on the scorer receiving
``sample_weight``.
"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np
import pytest

from sklearn import config_context
from sklearn.base import clone
from sklearn.calibration import CalibratedClassifierCV
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import make_scorer, mean_squared_error
from sklearn.model_selection import GridSearchCV, LeaveOneGroupOut
from sklearn.pipeline import FeatureUnion, Pipeline
from sklearn.preprocessing import SplineTransformer, StandardScaler
from sklearn.utils._testing import (
    assert_allclose,
    assert_allclose_dense_sparse,
    set_random_state,
)
from sklearn.utils.estimator_checks import _enforce_estimator_tags_y


def _pipeline_logistic():
    return Pipeline(
        [
            ("scale", StandardScaler()),
            ("model", LogisticRegression(solver="lbfgs")),
        ]
    )


def _grid_search_ridge():
    return GridSearchCV(
        Pipeline(
            [
                ("scale", StandardScaler()),
                ("model", Ridge()),
            ]
        ),
        param_grid={"model__alpha": [0.1, 1.0, 10.0]},
        scoring=make_scorer(mean_squared_error, greater_is_better=False),
    )


def _calibrated_logistic():
    return CalibratedClassifierCV(
        LogisticRegression(solver="lbfgs"),
        method="sigmoid",
    )


def _grid_search_spline_union_logistic():
    # Same composition as the meta-estimator in
    # https://github.com/scikit-learn/scikit-learn/pull/30887
    # `knots="uniform"` spaces knots between the min and max of the
    # positive-weight rows, which matches fitting on repeated rows.
    return GridSearchCV(
        Pipeline(
            [
                (
                    "union",
                    FeatureUnion(
                        [
                            ("scaler", StandardScaler()),
                            ("spline", SplineTransformer(knots="uniform")),
                        ]
                    ),
                ),
                ("logistic", LogisticRegression(solver="lbfgs")),
            ]
        ),
        param_grid={
            "union__spline__n_knots": [5, 6],
            "logistic__alpha": [10.0, 1.0],
        },
    )


def _grid_search_calibrated_pipeline():
    return GridSearchCV(
        CalibratedClassifierCV(
            Pipeline(
                [
                    ("scale", StandardScaler()),
                    ("model", LogisticRegression(solver="lbfgs")),
                ]
            ),
            method="sigmoid",
        ),
        param_grid={"estimator__model__alpha": [10.0, 1.0]},
    )


def _cv_param_names(estimator):
    return [
        name for name in estimator.get_params() if name == "cv" or name.endswith("__cv")
    ]


def _check_integer_sample_weight_equivalence(estimator_orig):
    """Integer weights and repeated rows agree on outputs and CV scores.

    Estimators with a ``cv`` parameter use ``LeaveOneGroupOut``. Each row is
    given a group id, and those ids are repeated with the rows, so a row and
    its copies stay in the same fold. ``groups`` is passed to ``fit`` so each
    splitter, including a nested one, receives the rows of its own training
    subset.
    """
    estimator_weighted = clone(estimator_orig)
    estimator_repeated = clone(estimator_orig)
    set_random_state(estimator_weighted, random_state=0)
    set_random_state(estimator_repeated, random_state=0)

    rng = np.random.RandomState(42)
    n_classes = 3
    n_samples_per_group = 30
    n_groups = 4
    n_samples = n_groups * n_samples_per_group
    X = rng.rand(n_samples, n_samples * 2)
    y = rng.randint(0, n_classes, size=n_samples)
    # Random integers, including zero, as in the search equivalence check.
    sw = rng.randint(0, 5, size=n_samples)
    groups = np.tile(np.arange(n_groups), n_samples_per_group)

    X_weighted = X
    y_weighted = y
    groups_weighted = groups
    X_repeated = X_weighted.repeat(repeats=sw, axis=0)
    y_repeated = y_weighted.repeat(repeats=sw)
    groups_repeated = groups_weighted.repeat(repeats=sw)

    fit_params_weighted = {}
    fit_params_repeated = {}
    cv_params = _cv_param_names(estimator_orig)
    if cv_params:
        for estimator in (estimator_weighted, estimator_repeated):
            estimator.set_params(**{name: LeaveOneGroupOut() for name in cv_params})
        fit_params_weighted["groups"] = groups_weighted
        fit_params_repeated["groups"] = groups_repeated

    y_weighted = _enforce_estimator_tags_y(estimator_weighted, y_weighted)
    y_repeated = _enforce_estimator_tags_y(estimator_repeated, y_repeated)

    estimator_repeated.fit(
        X_repeated, y_repeated, sample_weight=None, **fit_params_repeated
    )
    estimator_weighted.fit(
        X_weighted, y_weighted, sample_weight=sw, **fit_params_weighted
    )

    name = estimator_orig.__class__.__name__
    for method in ["predict_proba", "decision_function", "predict", "transform"]:
        if hasattr(estimator_orig, method):
            pred_repeated = getattr(estimator_repeated, method)(X)
            pred_weighted = getattr(estimator_weighted, method)(X)
            assert_allclose_dense_sparse(
                pred_repeated,
                pred_weighted,
                rtol=1e-6,
                err_msg=(
                    f"Comparing the output of {name}.{method} revealed that fitting "
                    "with `sample_weight` is not equivalent to fitting with removed "
                    "or repeated data points."
                ),
            )

    if hasattr(estimator_weighted, "cv_results_"):
        score_keys = [
            key for key in estimator_repeated.cv_results_ if key.endswith("score")
        ]
        for key in score_keys:
            assert_allclose(
                estimator_repeated.cv_results_[key],
                estimator_weighted.cv_results_[key],
                err_msg=f"{key} differs between the weighted and repeated fits",
            )


@pytest.mark.parametrize(
    "estimator",
    [
        _pipeline_logistic(),
        _grid_search_ridge(),
        _calibrated_logistic(),
        _grid_search_spline_union_logistic(),
        _grid_search_calibrated_pipeline(),
    ],
    ids=[
        "pipeline-logistic",
        "gridsearch-pipeline-ridge",
        "calibrated-logistic",
        "gridsearch-spline-union-logistic",
        "gridsearch-calibrated-pipeline",
    ],
)
@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=True)
def test_integer_sample_weight_equivalence(estimator):
    """Integer weights and repeated rows agree on the meta-estimator's outputs.

    Auto-requests are enabled, so the test does not call ``set_*_request``. The
    outputs should match only when routing delivers ``sample_weight`` to every
    consuming sub-estimator and scorer, and each of those pieces itself treats
    integer weights as repeated rows.
    """
    _check_integer_sample_weight_equivalence(estimator)
