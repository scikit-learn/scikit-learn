"""Check the ``sample_weight`` arrays meta-estimators pass to consumers."""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np
from joblib import parallel_config

from sklearn import config_context
from sklearn.base import BaseEstimator, clone
from sklearn.calibration import CalibratedClassifierCV
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.utils._testing import assert_allclose
from sklearn.utils.metadata_routing import (
    MetadataRouter,
    MethodMapping,
    process_routing,
)


class RecordSampleWeight(BaseEstimator):
    """Route metadata to a leaf estimator and record forwarded ``sample_weight``.

    This wrapper requests no metadata. It is a pure router: it forwards each
    method's metadata to the same method of the wrapped estimator. When
    metadata routing is enabled and that estimator requests ``sample_weight``,
    parents pass the array through the wrapper. The method records the array
    it is about to forward, or ``None`` when the call had no ``sample_weight``.

    Parameters
    ----------
    estimator : estimator
        Estimator whose metadata requests are forwarded.

    records : dict
        ``records[method][id(clone)]`` lists each forwarded ``sample_weight``
        for that clone and method, in call order. Entries are copies, or
        ``None`` when the call had no ``sample_weight``. Clones share this
        dict.
    """

    def __init__(self, estimator, records):
        self.estimator = estimator
        self.records = records

    def __sklearn_clone__(self):
        """Clone the wrapper but share ``records`` across clones."""
        cloned = super().__sklearn_clone__()
        cloned.records = self.records
        return cloned

    def get_metadata_routing(self):
        """Route each method's metadata to the same method of the estimator."""
        return MetadataRouter(owner=self).add(
            estimator=self.estimator,
            method_mapping=MethodMapping()
            .add(caller="fit", callee="fit")
            .add(caller="transform", callee="transform")
            .add(caller="predict", callee="predict")
            .add(caller="predict_proba", callee="predict_proba")
            .add(caller="decision_function", callee="decision_function"),
        )

    def _record(self, method, routed):
        """Store the ``sample_weight`` this method is about to forward."""
        sample_weight = routed.get("sample_weight")
        if sample_weight is None:
            recorded = None
        else:
            recorded = np.asarray(sample_weight).copy()
        by_clone = self.records.setdefault(method, {})
        by_clone.setdefault(id(self), []).append(recorded)

    def fit(self, X, y=None, **params):
        routed_params = process_routing(self, "fit", **params)
        fit_params = routed_params["estimator"]["fit"]
        self._record("fit", fit_params)

        self.estimator_ = clone(self.estimator)
        self.estimator_.fit(X, y, **fit_params)
        if hasattr(self.estimator_, "classes_"):
            self.classes_ = self.estimator_.classes_
        return self

    def __sklearn_tags__(self):
        return self.estimator.__sklearn_tags__()

    def transform(self, X, **params):
        routed_params = process_routing(self, "transform", **params)
        transform_params = routed_params["estimator"]["transform"]
        self._record("transform", transform_params)
        return self.estimator_.transform(X, **transform_params)

    def predict(self, X, **params):
        routed_params = process_routing(self, "predict", **params)
        predict_params = routed_params["estimator"]["predict"]
        self._record("predict", predict_params)
        return self.estimator_.predict(X, **predict_params)

    def predict_proba(self, X, **params):
        routed_params = process_routing(self, "predict_proba", **params)
        proba_params = routed_params["estimator"]["predict_proba"]
        self._record("predict_proba", proba_params)
        return self.estimator_.predict_proba(X, **proba_params)

    def decision_function(self, X, **params):
        routed_params = process_routing(self, "decision_function", **params)
        decision_params = routed_params["estimator"]["decision_function"]
        self._record("decision_function", decision_params)
        return self.estimator_.decision_function(X, **decision_params)


def _assert_fit_weights(records, expected):
    """Each clone is fitted once; insertion order matches ``expected``."""
    fit_records = records["fit"]
    assert len(fit_records) == len(expected)
    for calls, target in zip(fit_records.values(), expected):
        assert len(calls) == 1
        assert_allclose(calls[0], target)


def _assert_unweighted_calls(records, method, clone_ids):
    """``method`` ran on these fitted clones and got no ``sample_weight``."""
    by_clone = records[method]
    assert list(by_clone) == list(clone_ids)
    for clone_id, calls in by_clone.items():
        # check ``method`` ran on a clone that was also fitted.
        assert clone_id in records["fit"]
        # check ``method`` ran at least one call
        assert calls
        # check every call was forwarded with no sample_weight
        assert all(call is None for call in calls)


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=True)
def test_pipeline_gridsearch_passes_split_sample_weight():
    """Search passes each split's train weights to both pipeline steps.

    ``StandardScaler`` and ``Ridge`` are wrapped so the test can see the
    ``sample_weight`` arrays routed to them. One parameter is searched, so
    each split is fitted once, and ``refit`` fits both steps again on the
    full ``sample_weight``.
    """
    sample_weight = np.array([1, 0, 2, 1, 3, 0, 4, 2])
    rng = np.random.RandomState(0)
    X = rng.randn(sample_weight.shape[0], 3)
    y = rng.randn(sample_weight.shape[0])
    cv = KFold(n_splits=2)
    splits = list(cv.split(X, y))

    scaler_records = {}
    model_records = {}
    search = GridSearchCV(
        Pipeline(
            [
                ("scale", RecordSampleWeight(StandardScaler(), scaler_records)),
                ("model", RecordSampleWeight(Ridge(), model_records)),
            ]
        ),
        param_grid={"model__estimator__alpha": [1.0]},
        scoring="neg_mean_squared_error",
        cv=cv,
        n_jobs=1,
    )

    # Threading keeps the shared record dict in this process. The loky
    # backend would record inside a worker and the test would not see it.
    with parallel_config(backend="threading", n_jobs=1):
        search.fit(X, y, sample_weight=sample_weight)

    # One candidate, so each split is fitted once. Both steps receive that
    # split's train weights, in split order, and ``refit`` then fits them on
    # the full ``sample_weight``.
    fit_weights = [sample_weight[train] for train, _ in splits]
    fit_weights.append(sample_weight)
    _assert_fit_weights(scaler_records, fit_weights)
    _assert_fit_weights(model_records, fit_weights)

    # ``Pipeline.fit`` does call ``transform`` on each fitted scaler, and
    # scoring calls it again, but ``StandardScaler.transform`` does not request
    # ``sample_weight``, so the recorded value is ``None``. The clone id still
    # matches that scaler's ``fit`` entry. Scoring calls ``predict`` on the
    # cross-validation ridge clones only; the refit clone is not scored, and
    # ``predict`` does not receive ``sample_weight`` either.
    assert set(scaler_records) == {"fit", "transform"}
    assert set(model_records) == {"fit", "predict"}
    _assert_unweighted_calls(
        scaler_records, "transform", clone_ids=scaler_records["fit"]
    )
    _assert_unweighted_calls(
        model_records,
        "predict",
        clone_ids=list(model_records["fit"])[:-1],
    )


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=True)
def test_calibrated_classifier_passes_train_sample_weight():
    """``CalibratedClassifierCV`` fits its base estimator on each train fold's weights.

    The ``LogisticRegression`` base estimator is wrapped so the test can see
    the ``sample_weight`` array routed into ``fit``. With ``ensemble=True``
    there is one such fit per split and no refit on the full sample.
    """
    sample_weight = np.array([1, 0, 2, 1, 3, 0, 4, 2])
    rng = np.random.RandomState(0)
    X = rng.randn(sample_weight.shape[0], 3)
    y = np.array([0, 1, 0, 1, 0, 1, 0, 1])
    cv = KFold(n_splits=2)
    splits = list(cv.split(X, y))

    records = {}
    calibrated = CalibratedClassifierCV(
        RecordSampleWeight(LogisticRegression(), records),
        method="sigmoid",
        cv=cv,
        ensemble=True,
        n_jobs=1,
    )

    with parallel_config(backend="threading", n_jobs=1):
        calibrated.fit(X, y, sample_weight=sample_weight)

    # ``ensemble=True`` fits the base estimator once per split, on that split's
    # train weights, and does not refit it on the full sample.
    fit_weights = [sample_weight[train] for train, _ in splits]
    _assert_fit_weights(records, fit_weights)

    # Calibration reads ``predict_proba`` on each fitted clone. That method
    # does not request ``sample_weight``; the test-fold weights stay on the
    # calibrator. ``decision_function`` is not called.
    assert set(records) == {"fit", "predict_proba"}
    _assert_unweighted_calls(records, "predict_proba", clone_ids=records["fit"])
