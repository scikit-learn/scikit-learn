"""
Metadata Routing Utility Tests
"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import re

import numpy as np
import pytest

from sklearn import config_context
from sklearn.base import (
    BaseEstimator,
    clone,
)
from sklearn.exceptions import UnsetMetadataPassedError
from sklearn.linear_model import LinearRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.tests.metadata_routing_common import (
    ConsumingClassifier,
    ConsumingRegressor,
    ConsumingTransformer,
    MetaRegressor,
    MetaTransformer,
    NonConsumingClassifier,
    WeightedMetaClassifier,
    WeightedMetaRegressor,
    _Registry,
    assert_request_equal,
    assert_request_is_empty,
    check_recorded_metadata,
)
from sklearn.utils import metadata_routing
from sklearn.utils._metadata_requests import (
    COMPOSITE_METHODS,
    METHODS,
    SIMPLE_METHODS,
    MetadataRequester,
    MethodMetadataRequest,
    MethodPair,
    _auto_requests_enabled,
    get_declared_metadata_request_values,
    request_is_alias,
    request_is_valid,
)
from sklearn.utils.metadata_routing import (
    MetadataRequest,
    MetadataRouter,
    MethodMapping,
    _RoutingNotSupportedMixin,
    get_routing_for_object,
    process_routing,
)
from sklearn.utils.validation import check_is_fitted

rng = np.random.RandomState(42)
N, M = 100, 4
X = rng.rand(N, M)
y = rng.randint(0, 2, size=N)
my_groups = rng.randint(0, 10, size=N)
my_weights = rng.rand(N)
my_other_weights = rng.rand(N)


class SimplePipeline(BaseEstimator):
    """A very simple pipeline, assuming the last step is always a predictor.

    Parameters
    ----------
    steps : iterable of objects
        An iterable of transformers with the last step being a predictor.
    """

    def __init__(self, steps):
        self.steps = steps

    def fit(self, X, y, **fit_params):
        self.steps_ = []
        params = process_routing(self, "fit", **fit_params)
        X_transformed = X
        for i, step in enumerate(self.steps[:-1]):
            transformer = clone(step).fit(
                X_transformed, y, **params.get(f"step_{i}").fit
            )
            self.steps_.append(transformer)
            X_transformed = transformer.transform(
                X_transformed, **params.get(f"step_{i}").transform
            )

        self.steps_.append(
            clone(self.steps[-1]).fit(X_transformed, y, **params.predictor.fit)
        )
        return self

    def predict(self, X, **predict_params):
        check_is_fitted(self)
        X_transformed = X
        params = process_routing(self, "predict", **predict_params)
        for i, step in enumerate(self.steps_[:-1]):
            X_transformed = step.transform(X, **params.get(f"step_{i}").transform)

        return self.steps_[-1].predict(X_transformed, **params.predictor.predict)

    def get_metadata_routing(self):
        router = MetadataRouter(owner=self)
        for i, step in enumerate(self.steps[:-1]):
            router.add(
                **{f"step_{i}": step},
                method_mapping=MethodMapping()
                .add(caller="fit", callee="fit")
                .add(caller="fit", callee="transform")
                .add(caller="predict", callee="transform"),
            )
        router.add(
            predictor=self.steps[-1],
            method_mapping=MethodMapping()
            .add(caller="fit", callee="fit")
            .add(caller="predict", callee="predict"),
        )
        return router


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_assert_request_is_empty():
    requests = MetadataRequest(owner="test")
    assert_request_is_empty(requests)

    requests.fit.add_request(param="foo", alias=None)
    # this should still work, since None is the default value
    assert_request_is_empty(requests)

    requests.fit.add_request(param="bar", alias="value")
    with pytest.raises(AssertionError):
        # now requests is no more empty
        assert_request_is_empty(requests)

    # but one can exclude a method
    assert_request_is_empty(requests, exclude="fit")

    requests.score.add_request(param="carrot", alias=True)
    with pytest.raises(AssertionError):
        # excluding `fit` is not enough
        assert_request_is_empty(requests, exclude="fit")

    # and excluding both fit and score would avoid an exception
    assert_request_is_empty(requests, exclude=["fit", "score"])

    # test if a router is empty
    assert_request_is_empty(
        MetadataRouter(owner="test")
        .add_self_request(WeightedMetaRegressor(estimator=None))
        .add(
            estimator=ConsumingRegressor(),
            method_mapping=MethodMapping().add(caller="fit", callee="fit"),
        )
    )


@pytest.mark.parametrize(
    "estimator",
    [
        ConsumingClassifier(registry=_Registry()),
        ConsumingRegressor(registry=_Registry()),
        ConsumingTransformer(registry=_Registry()),
        WeightedMetaClassifier(estimator=ConsumingClassifier(), registry=_Registry()),
        WeightedMetaRegressor(estimator=ConsumingRegressor(), registry=_Registry()),
    ],
)
@config_context(enable_metadata_routing=True)
def test_estimator_puts_self_in_registry(estimator):
    """Check that an estimator puts itself in the registry upon fit."""
    estimator = clone(estimator).fit(X, y)
    assert estimator in estimator.registry


@pytest.mark.parametrize(
    "val, res",
    [
        (False, False),
        (True, False),
        (None, False),
        ("$UNUSED$", False),
        ("$WARN$", False),
        ("invalid-input", False),
        ("valid_arg", True),
    ],
)
@config_context(enable_metadata_routing=True)
def test_request_type_is_alias(val, res):
    # Test request_is_alias
    assert request_is_alias(val) == res


@pytest.mark.parametrize(
    "val, res",
    [
        (False, True),
        (True, True),
        (None, True),
        ("$UNUSED$", True),
        ("$WARN$", True),
        ("invalid-input", False),
        ("alias_arg", False),
    ],
)
@config_context(enable_metadata_routing=True)
def test_request_type_is_valid(val, res):
    # Test request_is_valid
    assert request_is_valid(val) == res


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_default_requests():
    class OddEstimator(BaseEstimator):
        __metadata_request__fit = {
            # set a different class-level request
            "sample_weight": True
        }

        def fit(self, X, y=None):
            return self  # pragma: no cover

    odd_request = get_routing_for_object(OddEstimator())
    assert odd_request.fit.requests == {"sample_weight": True}

    # check other test estimators
    assert not len(get_routing_for_object(NonConsumingClassifier()).fit.requests)
    assert_request_is_empty(NonConsumingClassifier().get_metadata_routing())

    trs_request = get_routing_for_object(ConsumingTransformer())
    assert trs_request.fit.requests == {
        "sample_weight": None,
        "metadata": None,
    }
    assert trs_request.transform.requests == {"metadata": None, "sample_weight": None}
    assert_request_is_empty(trs_request)

    est_request = get_routing_for_object(ConsumingClassifier())
    assert est_request.fit.requests == {
        "sample_weight": None,
        "metadata": None,
    }
    assert_request_is_empty(est_request)


@config_context(enable_metadata_routing=True)
def test_custom_consumers_return_declared_metadata_requests():
    """Check developer API for getting the metadata request values of custom
    consumers declared on class-level"""

    class DefaultConsumer(MetadataRequester):
        def fit(self, X, y, sample_weight):
            return self  # pragma: no cover

        def score(self, X, y, metadata):
            return 1  # pragma: no cover

    # sample_weight and metadata should be discovered but no requests should be set
    consumer = DefaultConsumer()
    assert consumer.__sklearn_build_declared_metadata_request__()._serialize() == {
        "fit": {"sample_weight": None},
        "score": {"metadata": None},
    }

    class CustomRequestConsumer(MetadataRequester):
        # consumer with custom class-level requests that in- and exclude certain params
        __metadata_request__fit = {"metadata1": True}

        def fit(self, X, y, metadata1, metadata2):
            return self  # pragma: no cover

        def score(self, X, y, param1, param2, metadata1):
            return 1  # pragma: no cover

        def __sklearn_build_declared_metadata_request__(self):
            requests = MetadataRequest(owner=self)
            for method_name in SIMPLE_METHODS:
                setattr(
                    requests,
                    method_name,
                    MethodMetadataRequest(
                        owner=self,
                        method=method_name,
                        requests=get_declared_metadata_request_values(
                            self,
                            method_name,
                            ignore_params={
                                "param1",
                                "param2",
                            },
                        ),
                    ),
                )
            return requests

    consumer = CustomRequestConsumer()
    assert consumer.__sklearn_build_declared_metadata_request__()._serialize() == {
        "fit": {"metadata1": True, "metadata2": None},
        "score": {"metadata1": None},
    }

    class CustomMethodConsumer(MetadataRequester):
        # consumer that can route metadata to another method

        def fit(self, X, y, metadata1, metadata2):
            self.consuming_method(metadata1)  # pragma: no cover
            return self  # pragma: no cover

        def consuming_method(self, X, y, metadata1):
            return self  # pragma: no cover

        def __sklearn_build_declared_metadata_request__(self):
            requests = MetadataRequest(owner=self)
            setattr(
                requests,
                "fit",
                MethodMetadataRequest(
                    owner=self,
                    method="fit",
                    requests=get_declared_metadata_request_values(
                        self, "fit", method=self.consuming_method
                    ),
                ),
            )
            return requests

    # since we pass `method=self.consuming_method`, we expect metadata discovered that
    # is present in `consuming_method`:
    consumer = CustomMethodConsumer()
    assert consumer.__sklearn_build_declared_metadata_request__()._serialize() == {
        "fit": {"metadata1": None},
    }

    def consuming_function(y, metadata1):
        return 1  # pragma: no cover

    class CustomFunctionConsumer(MetadataRequester):
        # consumer that can route metadata to a function (similar as _BaseScorer)

        def __init__(self, func):
            self.func = func

        def fit(self, X, y, metadata1, metadata2):
            self.func(metadata1)  # pragma: no cover
            return self  # pragma: no cover

        def __sklearn_build_declared_metadata_request__(self):
            requests = MetadataRequest(owner=self)
            setattr(
                requests,
                "fit",
                MethodMetadataRequest(
                    owner=self,
                    method="fit",
                    requests=get_declared_metadata_request_values(
                        self, "fit", method=self.func
                    ),
                ),
            )
            return requests

    # since we pass `method=self.self.func`, we expect metadata discovered that is
    # present in `consuming_function`:
    consumer = CustomFunctionConsumer(func=consuming_function)
    assert consumer.__sklearn_build_declared_metadata_request__()._serialize() == {
        "fit": {"metadata1": None},
    }


@config_context(enable_metadata_routing=True)
def test_default_request_override():
    """Test that default requests are correctly overridden regardless of the ASCII order
    of the class names, hence testing small and capital letter class name starts.
    Non-regression test for https://github.com/scikit-learn/scikit-learn/issues/28430
    """

    class Base(BaseEstimator):
        __metadata_request__split = {"groups": True}

        def split(self, X, y=None):
            pass  # pragma: no cover

    class class_1(Base):
        __metadata_request__split = {"groups": "sample_domain"}

        def split(self, X, y=None):
            pass  # pragma: no cover

    class Class_1(Base):
        __metadata_request__split = {"groups": "sample_domain"}

        def split(self, X, y=None):
            pass  # pragma: no cover

    assert_request_equal(
        class_1()._get_metadata_request(), {"split": {"groups": "sample_domain"}}
    )
    assert_request_equal(
        Class_1()._get_metadata_request(), {"split": {"groups": "sample_domain"}}
    )


@config_context(enable_metadata_routing=True)
def test_process_routing_invalid_method():
    with pytest.raises(TypeError, match="Can only route and process input"):
        process_routing(ConsumingClassifier(), "invalid_method", groups=my_groups)


@config_context(enable_metadata_routing=True)
def test_process_routing_invalid_object():
    class InvalidObject:
        pass

    with pytest.raises(AttributeError, match="either implement the routing method"):
        process_routing(InvalidObject(), "fit", groups=my_groups)


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("default", [None, "default", []])
@config_context(enable_metadata_routing=True)
def test_process_routing_empty_params_get_with_default(method, default):
    empty_params = {}
    routed_params = process_routing(ConsumingClassifier(), "fit", **empty_params)

    # Behaviour should be an empty dictionary returned for each method when retrieved.
    params_for_method = routed_params[method]
    assert isinstance(params_for_method, dict)
    assert set(params_for_method.keys()) == set(METHODS)

    # No default to `get` should be equivalent to the default
    default_params_for_method = routed_params.get(method, default=default)
    assert default_params_for_method == params_for_method


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_simple_metadata_routing():
    # Tests that metadata is properly routed

    # The underlying estimator doesn't accept or request metadata
    clf = WeightedMetaClassifier(estimator=NonConsumingClassifier())
    clf.fit(X, y)

    # Meta-estimator consumes sample_weight, but doesn't forward it to the underlying
    # estimator
    clf = WeightedMetaClassifier(estimator=NonConsumingClassifier())
    clf.fit(X, y, sample_weight=my_weights)

    # If the estimator accepts the metadata but doesn't explicitly say it doesn't
    # need it, there's an error
    clf = WeightedMetaClassifier(estimator=ConsumingClassifier())
    err_message = (
        "[sample_weight] are passed but are not explicitly set as requested or"
        " not requested for ConsumingClassifier.fit"
    )
    with pytest.raises(ValueError, match=re.escape(err_message)):
        clf.fit(X, y, sample_weight=my_weights)

    # Explicitly saying the estimator doesn't need it, makes the error go away,
    # because in this case `WeightedMetaClassifier` consumes `sample_weight`. If
    # there was no consumer of sample_weight, passing it would result in an
    # error.
    clf = WeightedMetaClassifier(
        estimator=ConsumingClassifier().set_fit_request(sample_weight=False)
    )
    # this doesn't raise since WeightedMetaClassifier itself is a consumer,
    # and passing metadata to the consumer directly is fine regardless of its
    # metadata_request values.
    clf.fit(X, y, sample_weight=my_weights)
    check_recorded_metadata(clf.estimator_, method="fit", parent="fit")

    # Requesting a metadata will make the meta-estimator forward it correctly
    clf = WeightedMetaClassifier(
        estimator=ConsumingClassifier().set_fit_request(sample_weight=True)
    )
    clf.fit(X, y, sample_weight=my_weights)
    check_recorded_metadata(
        clf.estimator_, method="fit", parent="fit", sample_weight=my_weights
    )

    # And requesting it with an alias
    clf = WeightedMetaClassifier(
        estimator=ConsumingClassifier().set_fit_request(
            sample_weight="alternative_weight"
        )
    )
    clf.fit(X, y, alternative_weight=my_weights)
    check_recorded_metadata(
        clf.estimator_, method="fit", parent="fit", sample_weight=my_weights
    )


@config_context(enable_metadata_routing=True)
def test_nested_routing():
    # check if metadata is routed in a nested routing situation.
    pipeline = SimplePipeline(
        [
            MetaTransformer(
                transformer=ConsumingTransformer()
                .set_fit_request(metadata=True, sample_weight=False)
                .set_transform_request(sample_weight=True, metadata=False)
            ),
            WeightedMetaRegressor(
                estimator=ConsumingRegressor()
                .set_fit_request(sample_weight="inner_weights", metadata=False)
                .set_predict_request(sample_weight=False)
            ).set_fit_request(sample_weight="outer_weights"),
        ]
    )
    w1, w2, w3 = [1], [2], [3]
    pipeline.fit(
        X, y, metadata=my_groups, sample_weight=w1, outer_weights=w2, inner_weights=w3
    )
    check_recorded_metadata(
        pipeline.steps_[0].transformer_,
        method="fit",
        parent="fit",
        metadata=my_groups,
    )
    check_recorded_metadata(
        pipeline.steps_[0].transformer_,
        method="transform",
        parent="fit",
        sample_weight=w1,
    )
    check_recorded_metadata(
        pipeline.steps_[1], method="fit", parent="fit", sample_weight=w2
    )
    check_recorded_metadata(
        pipeline.steps_[1].estimator_, method="fit", parent="fit", sample_weight=w3
    )

    pipeline.predict(X, sample_weight=w3)
    check_recorded_metadata(
        pipeline.steps_[1].estimator_,
        method="predict",
        parent="predict",
    )


@config_context(enable_metadata_routing=True)
def test_nested_routing_conflict():
    # check if an error is raised if there's a conflict between keys
    pipeline = SimplePipeline(
        [
            MetaTransformer(
                transformer=ConsumingTransformer()
                .set_fit_request(metadata=True, sample_weight=False)
                .set_transform_request(sample_weight=True)
            ),
            WeightedMetaRegressor(
                estimator=ConsumingRegressor().set_fit_request(sample_weight=True)
            ).set_fit_request(sample_weight="outer_weights"),
        ]
    )
    w1, w2 = [1], [2]
    with pytest.raises(
        ValueError,
        match=(
            re.escape(
                "In WeightedMetaRegressor, there is a conflict on sample_weight between"
                " what is requested for this estimator and what is requested by its"
                " children. You can resolve this conflict by using an alias for the"
                " child estimators' requested metadata."
            )
        ),
    ):
        pipeline.fit(X, y, metadata=my_groups, sample_weight=w1, outer_weights=w2)


@config_context(enable_metadata_routing=True)
def test_invalid_metadata():
    # check that passing wrong metadata raises an error
    trs = MetaTransformer(
        transformer=ConsumingTransformer().set_transform_request(sample_weight=True)
    )
    with pytest.raises(
        TypeError,
        match=(re.escape("transform got unexpected argument(s) {'other_param'}")),
    ):
        trs.fit(X, y).transform(X, other_param=my_weights)

    # passing a metadata which is not requested by any estimator should also raise
    trs = MetaTransformer(
        transformer=ConsumingTransformer().set_transform_request(sample_weight=False)
    )
    with pytest.raises(
        TypeError,
        match=(re.escape("transform got unexpected argument(s) {'sample_weight'}")),
    ):
        trs.fit(X, y).transform(X, sample_weight=my_weights)


@config_context(enable_metadata_routing=True)
def test_get_metadata_routing():
    class TestDefaults(MetadataRequester):
        __metadata_request__fit = {
            "sample_weight": None,
            "my_other_param": None,
        }
        __metadata_request__score = {
            "sample_weight": None,
            "my_param": True,
            "my_other_param": None,
        }
        __metadata_request__predict = {"my_param": True}

        def fit(self, X, y=None):
            return self  # pragma: no cover

        def score(self, X, y=None):
            pass  # pragma: no cover

        def predict(self, X):
            pass  # pragma: no cover

    expected = {
        "score": {
            "my_param": True,
            "my_other_param": None,
            "sample_weight": None,
        },
        "fit": {
            "my_other_param": None,
            "sample_weight": None,
        },
        "predict": {"my_param": True},
    }
    assert_request_equal(TestDefaults().get_metadata_routing(), expected)

    est = TestDefaults().set_score_request(my_param="other_param")
    expected = {
        "score": {
            "my_param": "other_param",
            "my_other_param": None,
            "sample_weight": None,
        },
        "fit": {
            "my_other_param": None,
            "sample_weight": None,
        },
        "predict": {"my_param": True},
    }
    assert_request_equal(est.get_metadata_routing(), expected)

    est = TestDefaults().set_fit_request(sample_weight=True)
    expected = {
        "score": {
            "my_param": True,
            "my_other_param": None,
            "sample_weight": None,
        },
        "fit": {
            "my_other_param": None,
            "sample_weight": True,
        },
        "predict": {"my_param": True},
    }
    assert_request_equal(est.get_metadata_routing(), expected)


@config_context(enable_metadata_routing=True)
def test_setting_default_requests():
    # Test setting class-level requests works.
    test_cases = dict()

    class ExplicitRequest(BaseEstimator):
        # `fit` doesn't accept `props` explicitly, but we want to request it
        __metadata_request__fit = {"prop": None}

        def fit(self, X, y, **kwargs):
            return self

    test_cases[ExplicitRequest] = {"prop": None}

    class ExplicitRequestOverwrite(BaseEstimator):
        # `fit` explicitly accepts `props`, but we want to change the default
        # request value from None to True
        __metadata_request__fit = {"prop": True}

        def fit(self, X, y, prop=None, **kwargs):
            return self

    test_cases[ExplicitRequestOverwrite] = {"prop": True}

    class ImplicitRequest(BaseEstimator):
        # `fit` requests `prop` and the default None should be used
        def fit(self, X, y, prop=None, **kwargs):
            return self

    test_cases[ImplicitRequest] = {"prop": None}

    class ImplicitRequestRemoval(BaseEstimator):
        # `fit` (in this class or a parent) requests `prop`, but we don't want
        # it requested at all.
        __metadata_request__fit = {"prop": metadata_routing.UNUSED}

        def fit(self, X, y, prop=None, **kwargs):
            return self

    test_cases[ImplicitRequestRemoval] = {}

    for Klass, requests in test_cases.items():
        assert get_routing_for_object(Klass()).fit.requests == requests
        assert_request_is_empty(Klass().get_metadata_routing(), exclude="fit")
        Klass().fit(None, None)  # for coverage


@config_context(enable_metadata_routing=True)
def test_removing_non_existing_param_raises():
    """Test that removing a metadata using UNUSED which doesn't exist raises."""

    class InvalidRequestRemoval(BaseEstimator):
        # `fit` (in this class or a parent) requests `prop`, but we don't want
        # it requested at all.
        __metadata_request__fit = {"prop": metadata_routing.UNUSED}

        def fit(self, X, y, **kwargs):
            return self

    with pytest.raises(ValueError, match="Trying to remove parameter"):
        InvalidRequestRemoval().get_metadata_routing()


def test_get_declared_metadata_request_values():
    """Test `_get_declared_metadata_request_values`, which infers metadata
    requests from callables; used for class methods in consumers and by scorers
    for custom `score_func`s.
    """

    class Dummy(BaseEstimator):
        def fit(self, X, y, sample_weight=None, extra=None):
            return self

    # Baseline: sniff the class method's signature.
    assert Dummy._get_declared_metadata_request_values("fit") == {
        "sample_weight": None,
        "extra": None,
    }

    # `ignore_params` filters names out of the result.
    assert Dummy._get_declared_metadata_request_values(
        "fit", ignore_params={"sample_weight"}
    ) == {"extra": None}

    # `method` lets us inspect a different callable; first arg is auto-skipped.
    def score_func(y_true, y_pred, sample_weight=None):
        return 0  # pragma: no cover

    assert Dummy._get_declared_metadata_request_values(
        "score", method=score_func, ignore_params={"y_pred"}
    ) == {"sample_weight": None}

    # No matching class method and no `method` callable -> empty dict.
    assert Dummy._get_declared_metadata_request_values("predict") == {}


@config_context(enable_metadata_routing=True)
def test_method_metadata_request():
    mmr = MethodMetadataRequest(owner="test", method="fit")

    with pytest.raises(ValueError, match="The alias you're setting for"):
        mmr.add_request(param="foo", alias=1.4)

    mmr.add_request(param="foo", alias=None)
    assert mmr.requests == {"foo": None}
    mmr.add_request(param="foo", alias=False)
    assert mmr.requests == {"foo": False}
    mmr.add_request(param="foo", alias=True)
    assert mmr.requests == {"foo": True}
    mmr.add_request(param="foo", alias="foo")
    assert mmr.requests == {"foo": True}
    mmr.add_request(param="foo", alias="bar")
    assert mmr.requests == {"foo": "bar"}
    assert mmr._get_param_names(return_alias=False) == {"foo"}
    assert mmr._get_param_names(return_alias=True) == {"bar"}


@config_context(enable_metadata_routing=True)
def test_get_routing_for_object():
    class Consumer(BaseEstimator):
        __metadata_request__fit = {"prop": None}

        def fit(self, X, y=None):
            return self  # pragma: no cover

    assert_request_is_empty(get_routing_for_object(None))
    assert_request_is_empty(get_routing_for_object(object()))

    mr = MetadataRequest(owner="test")
    mr.fit.add_request(param="foo", alias="bar")
    mr_factory = get_routing_for_object(mr)
    assert_request_is_empty(mr_factory, exclude="fit")
    assert mr_factory.fit.requests == {"foo": "bar"}

    mr = get_routing_for_object(Consumer())
    assert_request_is_empty(mr, exclude="fit")
    assert mr.fit.requests == {"prop": None}


@config_context(enable_metadata_routing=True)
def test_metadata_request_consumes_method():
    """Test that MetadataRequest().consumes() method works as expected."""
    request = MetadataRequest(owner="test")
    assert request.consumes(method="fit", params={"foo"}) == set()

    request = MetadataRequest(owner="test")
    request.fit.add_request(param="foo", alias=True)
    assert request.consumes(method="fit", params={"foo"}) == {"foo"}

    request = MetadataRequest(owner="test")
    request.fit.add_request(param="foo", alias="bar")
    assert request.consumes(method="fit", params={"bar", "foo"}) == {"bar"}


@config_context(enable_metadata_routing=True)
def test_metadata_router_consumes_method():
    """Test that MetadataRouter().consumes method works as expected."""
    # having it here instead of parametrizing the test since `set_fit_request`
    # is not available while collecting the tests.
    cases = [
        (
            WeightedMetaRegressor(
                estimator=ConsumingRegressor().set_fit_request(sample_weight=True)
            ),
            {"sample_weight"},
            {"sample_weight"},
        ),
        (
            WeightedMetaRegressor(
                estimator=ConsumingRegressor().set_fit_request(
                    sample_weight="my_weights"
                )
            ),
            {"my_weights", "sample_weight"},
            {"my_weights"},
        ),
    ]

    for obj, input, output in cases:
        assert obj.get_metadata_routing().consumes(method="fit", params=input) == output


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_metaestimator_warnings():
    class WeightedMetaRegressorWarn(WeightedMetaRegressor):
        __metadata_request__fit = {"sample_weight": metadata_routing.WARN}

    with pytest.warns(
        UserWarning, match="Support for .* has recently been added to .* class"
    ):
        WeightedMetaRegressorWarn(
            estimator=LinearRegression().set_fit_request(sample_weight=False)
        ).fit(X, y, sample_weight=my_weights)


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_estimator_warnings():
    class ConsumingRegressorWarn(ConsumingRegressor):
        __metadata_request__fit = {"sample_weight": metadata_routing.WARN}

    with pytest.warns(
        UserWarning, match="Support for .* has recently been added to .* class"
    ):
        MetaRegressor(estimator=ConsumingRegressorWarn()).fit(
            X, y, sample_weight=my_weights
        )


@pytest.mark.parametrize(
    "obj, string",
    [
        (
            MethodMetadataRequest(owner="test", method="fit").add_request(
                param="foo", alias="bar"
            ),
            "{'foo': 'bar'}",
        ),
        (
            MetadataRequest(owner="test"),
            "{}",
        ),
        (
            MetadataRouter(owner="test").add(
                estimator=ConsumingRegressor(),
                method_mapping=MethodMapping().add(caller="predict", callee="predict"),
            ),
            (
                "{'estimator': {'mapping': [{'caller': 'predict', 'callee':"
                " 'predict'}], 'router': {'fit': {'sample_weight': True, 'metadata':"
                " None}, 'partial_fit': {'sample_weight': True, 'metadata': None},"
                " 'predict': {'sample_weight': True, 'metadata': None}, 'score':"
                " {'sample_weight': True, 'metadata': None}}}}"
            ),
        ),
    ],
)
def test_string_representations(obj, string):
    assert str(obj) == string


@pytest.mark.parametrize(
    "obj, method, inputs, err_cls, err_msg",
    [
        (
            MethodMapping(),
            "add",
            {"caller": "fit", "callee": "invalid"},
            ValueError,
            "Given callee",
        ),
        (
            MethodMapping(),
            "add",
            {"caller": "invalid", "callee": "fit"},
            ValueError,
            "Given caller",
        ),
        (
            ConsumingClassifier(),
            "set_fit_request",
            {"invalid": True},
            TypeError,
            "Unexpected args",
        ),
    ],
)
@config_context(enable_metadata_routing=True)
def test_validations(obj, method, inputs, err_cls, err_msg):
    with pytest.raises(err_cls, match=err_msg):
        getattr(obj, method)(**inputs)


@config_context(enable_metadata_routing=True)
def test_methodmapping():
    mm = (
        MethodMapping()
        .add(caller="fit", callee="transform")
        .add(caller="fit", callee="fit")
    )

    mm_list = list(mm)
    assert mm_list[0] == ("fit", "transform")
    assert mm_list[1] == ("fit", "fit")

    mm = MethodMapping()
    for method in METHODS:
        mm.add(caller=method, callee=method)
        assert MethodPair(method, method) in mm._routes
    assert len(mm._routes) == len(METHODS)

    mm = MethodMapping().add(caller="score", callee="score")
    assert repr(mm) == "[{'caller': 'score', 'callee': 'score'}]"


@config_context(enable_metadata_routing=True)
def test_metadatarouter_add_self_request():
    # adding a MetadataRequest as `self` adds a copy
    request = MetadataRequest(owner="nested")
    request.fit.add_request(param="param", alias=True)
    router = MetadataRouter(owner="test").add_self_request(request)
    assert str(router._self_request) == str(request)
    # should be a copy, not the same object
    assert router._self_request is not request

    # one can add an estimator as self
    est = ConsumingRegressor().set_fit_request(sample_weight="my_weights")
    router = MetadataRouter(owner="test").add_self_request(obj=est)
    assert str(router._self_request) == str(est.get_metadata_routing())
    assert router._self_request is not est.get_metadata_routing()

    # adding a consumer+router as self should only add the consumer part
    est = WeightedMetaRegressor(
        estimator=ConsumingRegressor().set_fit_request(sample_weight="nested_weights")
    )
    router = MetadataRouter(owner="test").add_self_request(obj=est)
    # _get_metadata_request() returns the consumer part of the requests
    assert str(router._self_request) == str(est._get_metadata_request())
    # get_metadata_routing() returns the complete request set, consumer and
    # router included.
    assert str(router._self_request) != str(est.get_metadata_routing())
    # it should be a copy, not the same object
    assert router._self_request is not est._get_metadata_request()


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_metadata_routing_add():
    # adding one with a string `method_mapping`
    router = MetadataRouter(owner="test").add(
        est=ConsumingRegressor().set_fit_request(sample_weight="weights"),
        method_mapping=MethodMapping().add(caller="fit", callee="fit"),
    )
    assert (
        str(router)
        == "{'est': {'mapping': [{'caller': 'fit', 'callee': 'fit'}], 'router': {'fit':"
        " {'sample_weight': 'weights', 'metadata': None}, 'partial_fit':"
        " {'sample_weight': None, 'metadata': None}, 'predict': {'sample_weight':"
        " None, 'metadata': None}, 'score': {'sample_weight': None, 'metadata':"
        " None}}}}"
    )

    # adding one with an instance of MethodMapping
    router = MetadataRouter(owner="test").add(
        method_mapping=MethodMapping().add(caller="fit", callee="score"),
        est=ConsumingRegressor().set_score_request(sample_weight=True),
    )
    assert (
        str(router)
        == "{'est': {'mapping': [{'caller': 'fit', 'callee': 'score'}], 'router':"
        " {'fit': {'sample_weight': None, 'metadata': None}, 'partial_fit':"
        " {'sample_weight': None, 'metadata': None}, 'predict': {'sample_weight':"
        " None, 'metadata': None}, 'score': {'sample_weight': True, 'metadata':"
        " None}}}}"
    )


@config_context(enable_metadata_routing=True, enable_metadata_auto_requests=False)
def test_metadata_routing_get_param_names():
    router = (
        MetadataRouter(owner="test")
        .add_self_request(
            WeightedMetaRegressor(estimator=ConsumingRegressor()).set_fit_request(
                sample_weight="self_weights"
            )
        )
        .add(
            trs=ConsumingTransformer().set_fit_request(
                sample_weight="transform_weights"
            ),
            method_mapping=MethodMapping().add(caller="fit", callee="fit"),
        )
    )

    assert (
        str(router)
        == "{'$self_request': {'fit': {'sample_weight': 'self_weights'}, 'score':"
        " {'sample_weight': None}}, 'trs': {'mapping': [{'caller': 'fit', 'callee':"
        " 'fit'}], 'router': {'fit': {'sample_weight': 'transform_weights',"
        " 'metadata': None}, 'transform': {'sample_weight': None, 'metadata': None},"
        " 'inverse_transform': {'sample_weight': None, 'metadata': None}}}}"
    )

    assert router._get_param_names(
        method="fit", return_alias=True, ignore_self_request=False
    ) == {"transform_weights", "metadata", "self_weights"}
    # return_alias=False will return original names for "self"
    assert router._get_param_names(
        method="fit", return_alias=False, ignore_self_request=False
    ) == {"sample_weight", "metadata", "transform_weights"}
    # ignoring self would remove "sample_weight"
    assert router._get_param_names(
        method="fit", return_alias=False, ignore_self_request=True
    ) == {"metadata", "transform_weights"}
    # return_alias is ignored when ignore_self_request=True
    assert router._get_param_names(
        method="fit", return_alias=True, ignore_self_request=True
    ) == router._get_param_names(
        method="fit", return_alias=False, ignore_self_request=True
    )


@config_context(enable_metadata_routing=True)
def test_method_generation():
    # Test if all required request methods are generated.

    # TODO: these test classes can be moved to sklearn.utils._testing once we
    # have a better idea of what the commonly used classes are.
    class SimpleEstimator(BaseEstimator):
        # This class should have no set_{method}_request
        def fit(self, X, y):
            pass  # pragma: no cover

        def fit_transform(self, X, y):
            pass  # pragma: no cover

        def fit_predict(self, X, y):
            pass  # pragma: no cover

        def partial_fit(self, X, y):
            pass  # pragma: no cover

        def predict(self, X):
            pass  # pragma: no cover

        def predict_proba(self, X):
            pass  # pragma: no cover

        def predict_log_proba(self, X):
            pass  # pragma: no cover

        def decision_function(self, X):
            pass  # pragma: no cover

        def score(self, X, y):
            pass  # pragma: no cover

        def split(self, X, y=None):
            pass  # pragma: no cover

        def transform(self, X):
            pass  # pragma: no cover

        def inverse_transform(self, X):
            pass  # pragma: no cover

    for method in METHODS:
        assert not hasattr(SimpleEstimator(), f"set_{method}_request")

    class SimpleEstimator(BaseEstimator):
        # This class should have every set_{method}_request
        def fit(self, X, y, sample_weight=None):
            pass  # pragma: no cover

        def fit_transform(self, X, y, sample_weight=None):
            pass  # pragma: no cover

        def fit_predict(self, X, y, sample_weight=None):
            pass  # pragma: no cover

        def partial_fit(self, X, y, sample_weight=None):
            pass  # pragma: no cover

        def predict(self, X, sample_weight=None):
            pass  # pragma: no cover

        def predict_proba(self, X, sample_weight=None):
            pass  # pragma: no cover

        def predict_log_proba(self, X, sample_weight=None):
            pass  # pragma: no cover

        def decision_function(self, X, sample_weight=None):
            pass  # pragma: no cover

        def score(self, X, y, sample_weight=None):
            pass  # pragma: no cover

        def split(self, X, y=None, sample_weight=None):
            pass  # pragma: no cover

        def transform(self, X, sample_weight=None):
            pass  # pragma: no cover

        def inverse_transform(self, X, sample_weight=None):
            pass  # pragma: no cover

        def on_fit_task_begin(
            self,
            estimator,
            context,
            *,
            X=None,
            y=None,
            sample_weight=None,
            fitted_estimator=None,
        ):
            pass  # pragma: no cover

        def on_fit_task_end(
            self,
            estimator,
            context,
            *,
            X=None,
            y=None,
            sample_weight=None,
            fitted_estimator=None,
        ):
            pass  # pragma: no cover

    # composite methods shouldn't have a corresponding set method.
    for method in COMPOSITE_METHODS:
        assert not hasattr(SimpleEstimator(), f"set_{method}_request")

    # simple methods should have a corresponding set method.
    for method in SIMPLE_METHODS:
        assert hasattr(SimpleEstimator(), f"set_{method}_request")


@config_context(enable_metadata_routing=True)
def test_composite_methods():
    # Test the behavior and the values of methods (composite methods) whose
    # request values are a union of requests by other methods (simple methods).
    # fit_transform and fit_predict are the only composite methods we have in
    # scikit-learn.
    class SimpleEstimator(BaseEstimator):
        # This class should have every set_{method}_request
        def fit(self, X, y, foo=None, bar=None):
            pass  # pragma: no cover

        def predict(self, X, foo=None, bar=None):
            pass  # pragma: no cover

        def transform(self, X, other_param=None):
            pass  # pragma: no cover

    est = SimpleEstimator()
    # Since no request is set for fit or predict or transform, the request for
    # fit_transform and fit_predict should also be empty.
    assert est.get_metadata_routing().fit_transform.requests == {
        "bar": None,
        "foo": None,
        "other_param": None,
    }
    assert est.get_metadata_routing().fit_predict.requests == {"bar": None, "foo": None}

    # setting the request on only one of them should raise an error
    est.set_fit_request(foo=True, bar="test")
    with pytest.raises(ValueError, match="Conflicting metadata requests for"):
        est.get_metadata_routing().fit_predict

    # setting the request on the other one should fail if not the same as the
    # first method
    est.set_predict_request(bar=True)
    with pytest.raises(ValueError, match="Conflicting metadata requests for"):
        est.get_metadata_routing().fit_predict

    # now the requests are consistent and getting the requests for fit_predict
    # shouldn't raise.
    est.set_predict_request(foo=True, bar="test")
    est.get_metadata_routing().fit_predict

    # setting the request for a none-overlapping parameter would merge them
    # together.
    est.set_transform_request(other_param=True)
    assert est.get_metadata_routing().fit_transform.requests == {
        "bar": "test",
        "foo": True,
        "other_param": True,
    }


@config_context(enable_metadata_routing=True)
def test_no_feature_flag_raises_error():
    """Test that when feature flag disabled, set_{method}_requests raises."""
    with config_context(enable_metadata_routing=False):
        with pytest.raises(RuntimeError, match="This method is only available"):
            ConsumingClassifier().set_fit_request(sample_weight=True)


@config_context(enable_metadata_routing=True)
def test_none_metadata_passed():
    """Test that passing None as metadata when not requested doesn't raise"""
    MetaRegressor(estimator=ConsumingRegressor()).fit(X, y, sample_weight=None)


@config_context(enable_metadata_routing=True)
def test_no_metadata_always_works():
    """Test that when no metadata is passed, having a meta-estimator which does
    not yet support metadata routing works.

    Non-regression test for https://github.com/scikit-learn/scikit-learn/issues/28246
    """

    class Estimator(_RoutingNotSupportedMixin, BaseEstimator):
        def fit(self, X, y, metadata=None):
            return self

    # This passes since no metadata is passed.
    MetaRegressor(estimator=Estimator()).fit(X, y)
    # This fails since metadata is passed but Estimator() does not support it.
    with pytest.raises(
        NotImplementedError, match="Estimator has not implemented metadata routing yet."
    ):
        MetaRegressor(estimator=Estimator()).fit(X, y, metadata=my_groups)


@config_context(enable_metadata_routing=True)
def test_unsetmetadatapassederror_correct():
    """Test that UnsetMetadataPassedError raises the correct error message when
    set_{method}_request is not set in nested cases."""
    weighted_meta = WeightedMetaClassifier(estimator=ConsumingClassifier())
    pipe = SimplePipeline([weighted_meta])
    msg = re.escape(
        "[metadata] are passed but are not explicitly set as requested or not requested"
        " for ConsumingClassifier.fit, which is used within WeightedMetaClassifier.fit."
        " Call `ConsumingClassifier.set_fit_request({metadata}=True/False)` for each"
        " metadata you want to request/ignore."
    )

    with pytest.raises(UnsetMetadataPassedError, match=msg):
        pipe.fit(X, y, metadata="blah")


@config_context(enable_metadata_routing=True)
def test_unsetmetadatapassederror_correct_for_composite_methods():
    """Test that UnsetMetadataPassedError raises the correct error message when
    composite metadata request methods are not set in nested cases."""
    consuming_transformer = ConsumingTransformer()
    pipe = Pipeline([("consuming_transformer", consuming_transformer)])

    msg = re.escape(
        "[metadata] are passed but are not explicitly set as requested or not requested"
        " for ConsumingTransformer.fit_transform, which is used within"
        " Pipeline.fit_transform. Call"
        " `ConsumingTransformer.set_fit_request({metadata}=True/False)"
        ".set_transform_request({metadata}=True/False)`"
        " for each metadata you want to request/ignore."
    )
    with pytest.raises(UnsetMetadataPassedError, match=msg):
        pipe.fit_transform(X, y, metadata="blah")


@config_context(enable_metadata_routing=True)
def test_unbound_set_methods_work():
    """Tests that if the set_{method}_request is unbound, it still works.

    Also test that passing positional arguments to the set_{method}_request fails
    with the right TypeError message.

    Non-regression test for https://github.com/scikit-learn/scikit-learn/issues/28632
    """

    class A(BaseEstimator):
        def fit(self, X, y, sample_weight=None):
            return self

    error_message = re.escape(
        "set_fit_request() takes 0 positional argument but 1 were given"
    )

    # Test positional arguments error before making the descriptor method unbound.
    with pytest.raises(TypeError, match=error_message):
        A().set_fit_request(True)

    # This somehow makes the descriptor method unbound, which results in the `instance`
    # argument being None, and instead `self` being passed as a positional argument
    # to the descriptor method.
    A.set_fit_request = A.set_fit_request

    # This should pass as usual
    A().set_fit_request(sample_weight=True)

    # Test positional arguments error after making the descriptor method unbound.
    with pytest.raises(TypeError, match=error_message):
        A().set_fit_request(True)


@pytest.mark.parametrize(
    "enable_metadata_auto_requests, auto_requests_enabled",
    [
        (True, True),
        (False, False),
    ],
)
def test_auto_requests_enabled(enable_metadata_auto_requests, auto_requests_enabled):
    """Check correctness of _auto_requests_enabled."""
    with config_context(enable_metadata_auto_requests=enable_metadata_auto_requests):
        assert _auto_requests_enabled() == enable_metadata_auto_requests


def test_auto_requests_override_class_level_requests():
    """Test that auto-requests override class-level default requests."""

    class SimpleConsumingEstimator(BaseEstimator):
        __metadata_request__fit = {"prop": False}

        def fit(self, X, y, prop):
            # fit method to prove the override of the class-level request
            pass  # pragma: no cover

        def predict(self, X, prop):
            pass  # pragma: no cover

        def get_metadata_routing(self):
            requests = super().get_metadata_routing()
            # Override class-level False with True:
            requests.fit.add_auto_request("prop")
            # Add new method request:
            requests.predict.add_auto_request("prop")
            return requests

    est = SimpleConsumingEstimator()

    with config_context(enable_metadata_auto_requests=True):
        routing = get_routing_for_object(est)
        # Instance-level True should override class-level False:
        assert routing.fit.requests["prop"] is True
        assert routing.predict.requests["prop"] is True
        # Composite methods inherit the requests of their component methods:
        assert routing.fit_transform.requests["prop"] is True
        assert routing.fit_predict.requests["prop"] is True


@config_context(enable_metadata_routing=True)
def test_auto_requests_on_composite_methods():
    """Auto-requests set directly on a composite method apply to metadata which
    none of its component methods request, and the requests of the component
    methods are still composed into the composite method."""

    class SimpleConsumingEstimator(BaseEstimator):
        def fit(self, X, y, prop=None):
            pass  # pragma: no cover

        def predict(self, X):
            pass  # pragma: no cover

        def fit_predict(self, X, y, prop=None, composite_only=None):
            pass  # pragma: no cover

        def get_metadata_routing(self):
            requests = super().get_metadata_routing()
            requests.fit_predict.add_auto_request("composite_only")
            return requests

    def make_router(est):
        # fake router that calls our consuming estimator
        return MetadataRouter(owner="test").add(
            estimator=est,
            method_mapping=MethodMapping().add(
                caller="fit_predict", callee="fit_predict"
            ),
        )

    # With auto-requests disabled, the composite method only has the requests
    # composed from its component methods, and the metadata is not routed.
    est = SimpleConsumingEstimator()
    with config_context(enable_metadata_auto_requests=False):
        assert get_routing_for_object(est).fit_predict.requests == {"prop": None}
        with pytest.raises(TypeError, match="got unexpected argument"):
            process_routing(make_router(est), "fit_predict", composite_only="value")

    with config_context(enable_metadata_auto_requests=True):
        routing = get_routing_for_object(est)
        # `composite_only` is requested on `fit_predict`, not on `fit` or `predict`:
        assert routing.fit_predict.requests == {"prop": None, "composite_only": True}
        assert "composite_only" not in routing.fit.requests
        assert "composite_only" not in routing.predict.requests
        # And the metadata is routed to the composite method:
        routed = process_routing(
            make_router(est), "fit_predict", composite_only="value"
        )
        assert routed.estimator.fit_predict == {"composite_only": "value"}

        # A request set on `fit` still appears on `fit_predict`, next to `fit_predict`'s
        # own auto-request:
        est.set_fit_request(prop="alias")
        routing = get_routing_for_object(est)
        assert routing.fit_predict.requests == {
            "prop": "alias",
            "composite_only": True,
        }


def test_auto_requests_on_composite_methods_overlap_error():
    """Auto-requesting metadata on a composite method which is already present in
    the requests of one of its component methods raises an informative error."""

    class SimpleConsumingEstimator(BaseEstimator):
        def fit(self, X, y, prop=None):
            pass  # pragma: no cover

        def get_metadata_routing(self):
            requests = super().get_metadata_routing()
            requests.fit_transform.add_auto_request("prop")
            return requests

    msg = re.escape(
        "Auto-requests can only be set on the composite method fit_transform for"
        " metadata which is not already present in the requests of its component"
        " methods (fit, transform). Set the auto-request for prop on the component"
        " method instead."
    )
    # The error is raised independently of whether auto-requests are enabled.
    for enabled in (False, True):
        with config_context(enable_metadata_auto_requests=enabled):
            with pytest.raises(ValueError, match=msg):
                get_routing_for_object(SimpleConsumingEstimator()).fit_transform


@config_context(enable_metadata_routing=True)
def test_set_request_on_router_without_self_request():
    """Check that `set_{method}_request` on a pure router stores a `MetadataRequest`,
    not the whole `MetadataRouter`."""
    pipe = Pipeline([("clf", ConsumingClassifier())])
    pipe.set_score_request(sample_weight=True)
    assert isinstance(pipe._metadata_request, MetadataRequest)
    assert pipe._metadata_request.score.requests == {"sample_weight": True}


@config_context(enable_metadata_routing=True)
def test_routing_not_frozen_by_set_request():
    """Check that calling `set_{method}_request` on a consuming router does not freeze
    routing to sub-estimators: later changes to them are still reflected.
    `get_metadata_routing` must still be built from the current sub-estimators, not from
    a frozen MetadataRouter stored on `_metadata_request`.
    """
    meta = WeightedMetaRegressor(estimator=ConsumingRegressor())
    meta.set_fit_request(sample_weight=True)
    meta.set_params(estimator=ConsumingRegressor().set_fit_request(sample_weight=True))
    routed = process_routing(meta, "fit", sample_weight=[1, 2])
    assert routed.estimator.fit == {"sample_weight": [1, 2]}


@config_context(enable_metadata_routing=True)
@pytest.mark.parametrize("auto_requests_enabled_at_set_time", [True, False])
def test_explicit_requests_win_over_auto_requests(auto_requests_enabled_at_set_time):
    """Requests set via `set_{method}_request` are never overridden by
    auto-requests, whether or not auto-requests were enabled when they were set."""

    class SimpleConsumingEstimator(BaseEstimator):
        def fit(self, X, y, prop=None, other=None):
            pass  # pragma: no cover

        def get_metadata_routing(self):
            requests = super().get_metadata_routing()
            requests.fit.add_auto_request("prop", "other")
            return requests

    with config_context(
        enable_metadata_auto_requests=auto_requests_enabled_at_set_time,
    ):
        est = SimpleConsumingEstimator().set_fit_request(prop=False)

    with config_context(enable_metadata_auto_requests=True):
        routing = get_routing_for_object(est)
        assert routing.fit.requests == {"prop": False, "other": True}
    with config_context(enable_metadata_auto_requests=False):
        routing = get_routing_for_object(est)
        assert routing.fit.requests == {"prop": False, "other": None}


class _UncopyableOwner:
    """An owner-like object that fails on deepcopy.

    Used to verify that cloning routing objects does not walk into the
    estimator state. This mirrors the real-world skorch case where the
    estimator holds attributes (e.g. locally-defined torch modules) that are
    not picklable / deep-copyable.
    """

    def __deepcopy__(self, memo):
        raise AssertionError("owner must not be deep-copied")  # pragma: no cover


def test_method_metadata_request_clone_does_not_copy_owner():
    owner = _UncopyableOwner()
    req = MethodMetadataRequest(owner=owner, method="fit")
    req.add_request(param="sample_weight", alias=True)

    new = clone(req)

    # owner is shared by reference, not copied
    assert new.owner is owner
    # routing state is deep-copied (independent dict)
    assert new.requests == {"sample_weight": True}
    assert new._requests is not req._requests
    # mutating the copy doesn't affect the original
    new.add_request(param="groups", alias=True)
    assert "groups" not in req.requests


def test_metadata_request_clone_does_not_copy_owner():
    owner = _UncopyableOwner()
    req = MetadataRequest(owner=owner)
    req.fit.add_request(param="sample_weight", alias=True)

    new = clone(req)

    assert new.owner is owner
    for method in SIMPLE_METHODS:
        assert getattr(new, method).owner is owner
    assert new.fit.requests == {"sample_weight": True}
    assert new.fit is not req.fit
    new.fit.add_request(param="groups", alias=True)
    assert "groups" not in req.fit.requests


def test_metadata_router_clone_does_not_copy_owner():
    owner = _UncopyableOwner()
    sub_owner = _UncopyableOwner()
    sub_req = MetadataRequest(owner=sub_owner)
    sub_req.fit.add_request(param="sample_weight", alias=True)

    router = MetadataRouter(owner=owner).add(
        est=sub_req,
        method_mapping=MethodMapping().add(caller="fit", callee="fit"),
    )

    new = clone(router)

    assert new.owner is owner
    assert new._route_mappings["est"].router.owner is sub_owner
    # routing state is independent from the original
    assert new._route_mappings is not router._route_mappings
    assert new._route_mappings["est"].router.fit.requests == {"sample_weight": True}


@config_context(enable_metadata_routing=True)
def test_get_routing_for_object_does_not_deepcopy_estimator():
    # Regression test for the skorch deepcopy issue (#33827): asking for routing info
    # of an estimator should not deep-copy the estimator itself.
    class Est(BaseEstimator):
        def fit(self, X, y, sample_weight=None):
            return self  # pragma: no cover

        def __deepcopy__(self, memo):
            raise AssertionError(
                "estimator must not be deep-copied"
            )  # pragma: no cover

    est = Est().set_fit_request(sample_weight=True)
    routing = get_routing_for_object(est)
    assert routing.owner is est


@config_context(enable_metadata_routing=True)
def test_add_self_request_does_not_deepcopy_estimator():
    class Est(BaseEstimator):
        def fit(self, X, y, sample_weight=None):
            return self  # pragma: no cover

        def __deepcopy__(self, memo):
            raise AssertionError(
                "estimator must not be deep-copied"
            )  # pragma: no cover

    est = Est().set_fit_request(sample_weight=True)
    # add_self_request clones the request internally; it must not reach into
    # the estimator.
    router = MetadataRouter(owner=est).add_self_request(est)
    assert router._self_request.owner is est


@config_context(enable_metadata_routing=True)
def test_removing_metadata_in_subclass_correctly_works():
    """Test that removing a metadata with UNUSED marker affects child's method."""

    class A(ConsumingClassifier):
        __metadata_request__score = {
            "sample_weight": metadata_routing.UNUSED,
            "metadata": metadata_routing.UNUSED,
        }

    # Here we make sure that the parent class has the method as usual
    assert hasattr(ConsumingClassifier(), "set_score_request")
    # And that the child class doesn't have it since all metadata for the score method
    # are removed.
    with pytest.raises(
        TypeError,
        match=re.escape(
            "Unexpected args: {'sample_weight'} in score. Accepted arguments are: set()"
        ),
    ):
        A().set_score_request(sample_weight=True)


@config_context(enable_metadata_routing=True)
def test_explicitly_defined_set_method_request_is_not_overriden():
    """Test that explicitly defined set_{method}_request is not overridden."""

    class A(BaseEstimator):
        def set_score_request(self, sample_weight=None, metadata=None):
            return self  # pragma: no cover

    class B(A):
        def score(self, X, y=None):
            pass  # pragma: no cover

    # This should work as usual since the method is explicitly defined.
    B().set_score_request(sample_weight=True)


@config_context(enable_metadata_routing=True)
def test_request_sample_weight_False():
    """Regression test for requesting sample weight as False and fitting without it.

    Fitting without sample_weight should run fine, while internally StandardScaler will
    call `process_routing` with `sample_weight=None`.

    This corresponds to the case request_value=False in the following test.
    """
    StandardScaler().set_fit_request(sample_weight=False).fit(X)


@config_context(enable_metadata_routing=True)
@pytest.mark.parametrize("request_value", [True, False, None, "alias"])
def test_process_routing_ignores_sample_weight_none(request_value):
    """`sample_weight=None` is not metadata: it is neither validated nor routed."""
    estimator = ConsumingRegressor().set_fit_request(sample_weight=request_value)
    router = MetaRegressor(estimator=estimator)

    routed_params = process_routing(router, "fit", sample_weight=None)
    assert routed_params.estimator.fit == {}

    # When the sample weights are explicitly not requested, passing non-None weights
    # should raise.
    if request_value is False:
        with pytest.raises(TypeError, match="not routed to any object"):
            process_routing(router, "fit", sample_weight=my_weights)
