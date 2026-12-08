"""Check the ``sample_weight`` arrays meta-estimators pass to consumers."""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import itertools

import numpy as np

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
        ``records[method][clone_key]`` lists each forwarded ``sample_weight``
        for that clone and method, in call order. Entries are copies, or
        ``None`` when the call had no ``sample_weight``. ``clone_key``
        identifies the clone and comes from a counter shared by all clones.
        Those clones also share the ``records`` dict.
    """

    def __init__(self, estimator, records):
        self.estimator = estimator
        self.records = records

    def __sklearn_clone__(self):
        """Clone the wrapper but share ``records`` and the clone counter."""
        cloned = super().__sklearn_clone__()
        cloned.records = self.records
        self._assign_clone_key()
        cloned._clone_keys = self._clone_keys
        cloned._clone_key = next(self._clone_keys)
        return cloned

    def _assign_clone_key(self):
        """Give this instance a key from the counter shared by its clones.

        ``id(self)`` is the memory address. A cross-validation clone can be
        freed before refit, and the new object can be allocated there.
        """
        if not hasattr(self, "_clone_keys"):
            self._clone_keys = itertools.count()
        if not hasattr(self, "_clone_key"):
            self._clone_key = next(self._clone_keys)

    def get_metadata_routing(self):
        """Route each method's metadata to the same method of the estimator."""
        return MetadataRouter(owner=self).add(
            estimator=self.estimator,
            method_mapping=MethodMapping()
            .add(caller="fit", callee="fit")
            .add(caller="transform", callee="transform")
            .add(caller="predict", callee="predict")
            .add(caller="predict_proba", callee="predict_proba")
            .add(caller="decision_function", callee="decision_function")
            .add(caller="score", callee="score"),
        )

    def _record(self, method, routed):
        """Store the ``sample_weight`` this method is about to forward."""
        sample_weight = routed.get("sample_weight")
        if sample_weight is None:
            recorded = None
        else:
            recorded = np.asarray(sample_weight).copy()
        self._assign_clone_key()
        by_clone = self.records.setdefault(method, {})
        by_clone.setdefault(self._clone_key, []).append(recorded)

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

    def score(self, X, y=None, **params):
        routed_params = process_routing(self, "score", **params)
        score_params = routed_params["estimator"]["score"]
        self._record("score", score_params)
        return self.estimator_.score(X, y, **score_params)


def _assert_equal_calls(actual, expected):
    """Check the calls recorded for one method.

    ``actual`` is ``records[method]``, mapping each clone key to the forwarded
    ``sample_weight`` values in call order. ``expected`` is those lists in
    clone insertion order. A value is ``None`` or an array.
    """
    assert len(actual) == len(expected)
    for calls, targets in zip(actual.values(), expected):
        assert len(calls) == len(targets)
        for recorded, target in zip(calls, targets):
            if target is None:
                assert recorded is None
            else:
                assert_allclose(recorded, target)


def _assert_equal_clone_ids(actual, expected):
    """Clone keys match, in insertion order.

    ``actual`` is a ``records[method]`` mapping. ``expected`` is another such
    mapping, or a sequence of clone keys.
    """
    assert list(actual) == list(expected)


def _assert_called_methods(records, expected):
    """These methods were recorded, and no others."""
    assert set(records) == set(expected)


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
        # ``n_jobs=1`` keeps the shared record dict in this process, in split
        # order. A loky worker would not share it, and threading would reorder it.
        n_jobs=1,
    )
    search.fit(X, y, sample_weight=sample_weight)

    # One candidate, so each split is fitted once. Both steps receive that
    # split's train weights, in split order, and ``refit`` then fits them on
    # the full ``sample_weight``.
    fit_weights = [[sample_weight[train]] for train, _ in splits]
    fit_weights.append([sample_weight])
    _assert_equal_calls(scaler_records["fit"], fit_weights)
    _assert_equal_calls(model_records["fit"], fit_weights)

    # ``Pipeline.fit`` transforms every fitted scaler. Cross-validation scoring
    # then calls ``predict``, which transforms the two cross-validation scalers
    # again. The refit scaler is not scored, so it is transformed only once.
    # ``transform`` does not request ``sample_weight``.
    _assert_called_methods(scaler_records, {"fit", "transform"})
    _assert_equal_calls(
        scaler_records["transform"],
        [[None, None], [None, None], [None]],
    )
    _assert_equal_clone_ids(scaler_records["transform"], scaler_records["fit"])

    # That same ``predict`` runs on the cross-validation ridge clones only.
    # ``predict`` does not request ``sample_weight``.
    _assert_called_methods(model_records, {"fit", "predict"})
    _assert_equal_calls(model_records["predict"], [[None], [None]])
    _assert_equal_clone_ids(model_records["predict"], list(model_records["fit"])[:-1])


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
        # ``n_jobs=1`` keeps the shared record dict in this process, in split
        # order. A loky worker would not share it, and threading would reorder it.
        n_jobs=1,
    )
    calibrated.fit(X, y, sample_weight=sample_weight)

    # ``ensemble=True`` fits the base estimator once per split, on that split's
    # train weights, and does not refit it on the full sample.
    fit_weights = [[sample_weight[train]] for train, _ in splits]
    _assert_equal_calls(records["fit"], fit_weights)

    # Calibration reads ``predict_proba`` once on each fitted clone. That method
    # does not request ``sample_weight``; the test-fold weights stay on the
    # calibrator.
    _assert_called_methods(records, {"fit", "predict_proba"})
    _assert_equal_calls(records["predict_proba"], [[None], [None]])
    _assert_equal_clone_ids(records["predict_proba"], records["fit"])


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=True)
def test_gridsearch_predict_and_score_sample_weight():
    """Top-level ``predict`` drops weights; ``score`` forwards them to ``Ridge``.

    ``scoring=None`` makes ``GridSearchCV.score`` call the refit pipeline's
    ``score``, which forwards ``sample_weight`` to the final estimator.
    Cross-validation does the same with each split's test weights.
    ``GridSearchCV.predict`` takes no metadata, and ``Ridge.predict`` does not
    request ``sample_weight``. ``StandardScaler.transform`` does not either.
    """
    sample_weight = np.array([1, 0, 2, 1, 3, 0, 4, 2])
    score_weight = np.arange(1, 9)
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
        scoring=None,
        cv=cv,
        # ``n_jobs=1`` keeps the shared record dict in this process, in split
        # order. A loky worker would not share it, and threading would reorder it.
        n_jobs=1,
    )
    search.fit(X, y, sample_weight=sample_weight)
    search.predict(X)
    search.score(X, y, sample_weight=score_weight)

    fit_weights = [[sample_weight[train]] for train, _ in splits]
    fit_weights.append([sample_weight])
    _assert_equal_calls(scaler_records["fit"], fit_weights)
    _assert_equal_calls(model_records["fit"], fit_weights)

    # Each CV scaler is transformed while fitting and again while that split is
    # scored. The refit scaler is transformed while fitting, then by ``predict``,
    # then by ``score``.
    _assert_called_methods(scaler_records, {"fit", "transform"})
    _assert_equal_calls(
        scaler_records["transform"],
        [[None, None], [None, None], [None, None, None]],
    )
    _assert_equal_clone_ids(scaler_records["transform"], scaler_records["fit"])

    # Cross-validation calls ``score`` with each split's test weights. The
    # top-level ``score`` then calls the refit ridge with ``score_weight``.
    _assert_called_methods(model_records, {"fit", "score", "predict"})
    cv_score_weights = [sample_weight[test] for _, test in splits]
    _assert_equal_calls(
        model_records["score"],
        [[weights] for weights in cv_score_weights] + [[score_weight]],
    )
    _assert_equal_clone_ids(model_records["score"], model_records["fit"])

    # ``predict`` runs only on the refit ridge and does not request
    # ``sample_weight``.
    _assert_equal_calls(model_records["predict"], [[None]])
    _assert_equal_clone_ids(model_records["predict"], list(model_records["fit"])[-1:])


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=True)
def test_calibrated_classifier_predict_and_score_sample_weight():
    """Top-level ``predict`` and ``score`` do not forward ``sample_weight``.

    Both call ``predict_proba`` on every fitted clone. That method does not
    request ``sample_weight``. ``CalibratedClassifierCV.score`` consumes its
    own ``sample_weight`` in ``accuracy_score`` and does not call the base
    estimator's ``score`` or ``predict``.
    """
    sample_weight = np.array([1, 0, 2, 1, 3, 0, 4, 2])
    score_weight = np.arange(1, 9)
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
        # ``n_jobs=1`` keeps the shared record dict in this process, in split
        # order. A loky worker would not share it, and threading would reorder it.
        n_jobs=1,
    )
    calibrated.fit(X, y, sample_weight=sample_weight)
    calibrated.predict(X)
    calibrated.score(X, y, sample_weight=score_weight)

    fit_weights = [[sample_weight[train]] for train, _ in splits]
    _assert_equal_calls(records["fit"], fit_weights)

    # ``predict_proba`` is called three times on each fitted clone: once while
    # calibrating, once from ``predict``, and once from ``score``. It does not
    # request ``sample_weight``.
    _assert_called_methods(records, {"fit", "predict_proba"})
    _assert_equal_calls(
        records["predict_proba"], [[None, None, None], [None, None, None]]
    )
    _assert_equal_clone_ids(records["predict_proba"], records["fit"])
