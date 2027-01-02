# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

from collections import defaultdict
from functools import partial
from random import Random

import numpy as np
import pytest
import scipy.sparse as sp
from numpy.testing import assert_allclose, assert_array_equal

from sklearn.base import clone
from sklearn.exceptions import NotFittedError
from sklearn.feature_extraction import DictVectorizer
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.utils._param_validation import InvalidParameterError
from sklearn.utils.validation import check_is_fitted


@pytest.mark.parametrize("sparse", (True, False))
@pytest.mark.parametrize("dtype", (int, np.float32, np.int16))
@pytest.mark.parametrize("sort", (True, False))
@pytest.mark.parametrize("iterable", (True, False))
def test_dictvectorizer(sparse, dtype, sort, iterable):
    D = [{"foo": 1, "bar": 3}, {"bar": 4, "baz": 2}, {"bar": 1, "quux": 1, "quuux": 2}]

    v = DictVectorizer(sparse=sparse, dtype=dtype, sort=sort)
    X = v.fit_transform(iter(D) if iterable else D)

    assert sp.issparse(X) == sparse
    assert X.shape == (3, 5)
    assert X.sum() == 14
    assert v.inverse_transform(X) == D

    if sparse:
        # CSR matrices can't be compared for equality
        assert_array_equal(
            X.toarray(), v.transform(iter(D) if iterable else D).toarray()
        )
    else:
        assert_array_equal(X, v.transform(iter(D) if iterable else D))

    if sort:
        assert v.feature_names_ == sorted(v.feature_names_)


def test_feature_selection():
    # make two feature dicts with two useful features and a bunch of useless
    # ones, in terms of chi2
    d1 = dict([("useless%d" % i, 10) for i in range(20)], useful1=1, useful2=20)
    d2 = dict([("useless%d" % i, 10) for i in range(20)], useful1=20, useful2=1)

    for indices in (True, False):
        v = DictVectorizer().fit([d1, d2])
        X = v.transform([d1, d2])
        sel = SelectKBest(chi2, k=2).fit(X, [0, 1])

        v.restrict(sel.get_support(indices=indices), indices=indices)
        assert_array_equal(v.get_feature_names_out(), ["useful1", "useful2"])


def test_one_of_k():
    D_in = [
        {"version": "1", "ham": 2},
        {"version": "2", "spam": 0.3},
        {"version=3": True, "spam": -1},
    ]
    v = DictVectorizer()
    X = v.fit_transform(D_in)
    assert X.shape == (3, 5)

    D_out = v.inverse_transform(X)
    assert D_out[0] == {"version=1": 1, "ham": 2}

    names = v.get_feature_names_out()
    assert "version=2" in names
    assert "version" not in names


def test_iterable_value():
    D_names = ["ham", "spam", "version=1", "version=2", "version=3"]
    X_expected = [
        [2.0, 0.0, 2.0, 1.0, 0.0],
        [0.0, 0.3, 0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0, 0.0, 1.0],
    ]
    D_in = [
        {"version": ["1", "2", "1"], "ham": 2},
        {"version": "2", "spam": 0.3},
        {"version=3": True, "spam": -1},
    ]
    v = DictVectorizer()
    X = v.fit_transform(D_in)
    X = X.toarray()
    assert_array_equal(X, X_expected)

    D_out = v.inverse_transform(X)
    assert D_out[0] == {"version=1": 2, "version=2": 1, "ham": 2}

    names = v.get_feature_names_out()

    assert_array_equal(names, D_names)


def test_iterable_not_string_error():
    error_value = (
        "Unsupported type <class 'int'> in iterable value. "
        "Only iterables of string are supported."
    )
    D2 = [{"foo": "1", "bar": "2"}, {"foo": "3", "baz": "1"}, {"foo": [1, "three"]}]
    v = DictVectorizer(sparse=False)
    with pytest.raises(TypeError) as error:
        v.fit(D2)
    assert str(error.value) == error_value


def test_mapping_error():
    error_value = (
        "Unsupported value type <class 'dict'> "
        "for foo: {'one': 1, 'three': 3}.\n"
        "Mapping objects are not supported."
    )
    D2 = [
        {"foo": "1", "bar": "2"},
        {"foo": "3", "baz": "1"},
        {"foo": {"one": 1, "three": 3}},
    ]
    v = DictVectorizer(sparse=False)
    with pytest.raises(TypeError) as error:
        v.fit(D2)
    assert str(error.value) == error_value


def test_unseen_or_no_features():
    D = [{"camelot": 0, "spamalot": 1}]
    for sparse in [True, False]:
        v = DictVectorizer(sparse=sparse).fit(D)

        X = v.transform({"push the pram a lot": 2})
        if sparse:
            X = X.toarray()
        assert_array_equal(X, np.zeros((1, 2)))

        X = v.transform({})
        if sparse:
            X = X.toarray()
        assert_array_equal(X, np.zeros((1, 2)))

        with pytest.raises(ValueError, match="empty"):
            v.transform([])


def test_deterministic_vocabulary(global_random_seed):
    # Generate equal dictionaries with different memory layouts
    items = [("%03d" % i, i) for i in range(1000)]
    rng = Random(global_random_seed)
    d_sorted = dict(items)
    rng.shuffle(items)
    d_shuffled = dict(items)

    # check that the memory layout does not impact the resulting vocabulary
    v_1 = DictVectorizer().fit([d_sorted])
    v_2 = DictVectorizer().fit([d_shuffled])

    assert v_1.vocabulary_ == v_2.vocabulary_


def test_n_features_in():
    # For vectorizers, n_features_in_ does not make sense and does not exist.
    dv = DictVectorizer()
    assert not hasattr(dv, "n_features_in_")
    d = [{"foo": 1, "bar": 2}, {"foo": 3, "baz": 1}]
    dv.fit(d)
    assert not hasattr(dv, "n_features_in_")


def test_dictvectorizer_dense_sparse_equivalence():
    """Check the equivalence between between sparse and dense DictVectorizer.
    Non-regression test for:
    https://github.com/scikit-learn/scikit-learn/issues/19978
    """
    movie_entry_fit = [
        {"category": ["thriller", "drama"], "year": 2003},
        {"category": ["animation", "family"], "year": 2011},
        {"year": 1974},
    ]
    movie_entry_transform = [{"category": ["thriller"], "unseen_feature": "3"}]
    dense_vectorizer = DictVectorizer(sparse=False)
    sparse_vectorizer = DictVectorizer(sparse=True)

    dense_vector_fit = dense_vectorizer.fit_transform(movie_entry_fit)
    sparse_vector_fit = sparse_vectorizer.fit_transform(movie_entry_fit)

    assert not sp.issparse(dense_vector_fit)
    assert sp.issparse(sparse_vector_fit)

    assert_allclose(dense_vector_fit, sparse_vector_fit.toarray())

    dense_vector_transform = dense_vectorizer.transform(movie_entry_transform)
    sparse_vector_transform = sparse_vectorizer.transform(movie_entry_transform)

    assert not sp.issparse(dense_vector_transform)
    assert sp.issparse(sparse_vector_transform)

    assert_allclose(dense_vector_transform, sparse_vector_transform.toarray())

    dense_inverse_transform = dense_vectorizer.inverse_transform(dense_vector_transform)
    sparse_inverse_transform = sparse_vectorizer.inverse_transform(
        sparse_vector_transform
    )

    expected_inverse = [{"category=thriller": 1.0}]
    assert dense_inverse_transform == expected_inverse
    assert sparse_inverse_transform == expected_inverse


def test_dict_vectorizer_unsupported_value_type():
    """Check that we raise an error when the value associated to a feature
    is not supported.

    Non-regression test for:
    https://github.com/scikit-learn/scikit-learn/issues/19489
    """

    class A:
        pass

    vectorizer = DictVectorizer(sparse=True)
    X = [{"foo": A()}]
    err_msg = "Unsupported value Type"
    with pytest.raises(TypeError, match=err_msg):
        vectorizer.fit_transform(X)


def test_dict_vectorizer_get_feature_names_out():
    """Check that integer feature names are converted to strings in
    feature_names_out."""

    X = [{1: 2, 3: 4}, {2: 4}]
    dv = DictVectorizer(sparse=False).fit(X)

    feature_names = dv.get_feature_names_out()
    assert isinstance(feature_names, np.ndarray)
    assert feature_names.dtype == object
    assert_array_equal(feature_names, ["1", "2", "3"])


@pytest.mark.parametrize(
    "method, input",
    [
        ("transform", [{1: 2, 3: 4}, {2: 4}]),
        ("inverse_transform", [{1: 2, 3: 4}, {2: 4}]),
        ("restrict", [True, False, True]),
        ("get_feature_names_out", None),
    ],
)
def test_dict_vectorizer_not_fitted_error(method, input):
    """Check that unfitted DictVectorizer instance raises NotFittedError.

    This should be part of the common test but currently they test estimator accepting
    text input.
    """
    dv = DictVectorizer(sparse=False)

    with pytest.raises(NotFittedError):
        getattr(dv, method)(input)


@pytest.mark.parametrize("sparse", [True, False])
@pytest.mark.parametrize("sort", [True, False])
def test_dict_vectorizer_fixed_vocabulary(sparse, sort):
    vocabulary = {"a": 1, "b": 0, "c": 2}
    X = [
        {"a": 2, "b": 3, "unknown": 10},
        {"b": 4},
    ]
    expected = [[3, 2, 0], [4, 0, 0]]

    dv = DictVectorizer(vocabulary=vocabulary, sparse=sparse, sort=sort)
    result = dv.fit_transform(X)
    assert sp.issparse(result) == sparse
    if sparse:
        result = result.toarray()
    assert_array_equal(result, expected)
    assert dv.vocabulary_ == vocabulary
    assert dv.vocabulary_ is not vocabulary
    assert dv.feature_names_ == ["b", "a", "c"]
    assert dv.fixed_vocabulary_

    dv_fit = DictVectorizer(vocabulary=vocabulary, sparse=sparse, sort=sort).fit(X)
    result_fit = dv_fit.transform(X)
    assert sp.issparse(result_fit) == sparse
    if sparse:
        result_fit = result_fit.toarray()
    assert_array_equal(result_fit, expected)


@pytest.mark.parametrize(
    "vocab_factory",
    [dict, list, tuple, set, frozenset, partial(defaultdict, int)],
)
def test_dict_vectorizer_fixed_vocabulary_types(vocab_factory):
    base_vocab = {"b": 0, "a": 1}
    vocab = vocab_factory(base_vocab)
    X = [{"a": 2, "b": 3, "c": 4}]

    dv = DictVectorizer(vocabulary=vocab, sparse=False).fit(X)
    assert dv.fixed_vocabulary_
    assert set(dv.vocabulary_) == {"a", "b"}
    assert len(dv.feature_names_) == 2
    assert dv.transform(X).shape == (1, 2)

    if isinstance(vocab, dict):
        assert dv.vocabulary_ == base_vocab
        assert dv.feature_names_ == ["b", "a"]
        assert_array_equal(dv.transform(X), [[3.0, 2.0]])
    elif isinstance(vocab, (list, tuple)):
        assert dv.feature_names_ == ["b", "a"]
        assert_array_equal(dv.transform(X), [[3.0, 2.0]])
    elif isinstance(vocab, (set, frozenset)):
        assert dv.feature_names_ == ["a", "b"]
        assert_array_equal(dv.transform(X), [[2.0, 3.0]])


def test_dict_vectorizer_iterator_vocabulary():
    X = [{"a": 2, "b": 3, "c": 4}]

    dv = DictVectorizer(vocabulary=iter(["b", "a"]), sparse=False)
    assert_array_equal(dv.transform(X), [[3.0, 2.0]])
    assert_array_equal(dv.transform([{"a": 5}]), [[0.0, 5.0]])
    assert dv.fixed_vocabulary_

    dv_fit = DictVectorizer(vocabulary=iter(["b", "a"]), sparse=False).fit(X)
    assert_array_equal(dv_fit.transform(X), [[3.0, 2.0]])


def test_dict_vectorizer_fixed_vocabulary_categorical_and_separator():
    vocab = {"city:London": 0, "city:Delhi": 1, "temp": 2}
    X = [
        {"city": "Delhi", "temp": 30, "extra": "ignored"},
        {"city": ["London", "London", "Paris"]},
    ]
    dv = DictVectorizer(separator=":", vocabulary=vocab, sparse=False)
    result = dv.fit_transform(X)
    assert_array_equal(result, [[0.0, 1.0, 30.0], [2.0, 0.0, 0.0]])


def test_dict_vectorizer_fixed_vocabulary_non_string_names():
    vocab = {10: 0, ("x", "y"): 1}
    X = [{10: 5, ("x", "y"): 3, "other": 1}]
    dv = DictVectorizer(vocabulary=vocab, sparse=False)

    assert_array_equal(dv.transform(X), [[5.0, 3.0]])
    assert dv.vocabulary_ == vocab
    assert dv.feature_names_ == [10, ("x", "y")]
    assert_array_equal(dv.get_feature_names_out(), ["10", "('x', 'y')"])


def test_dict_vectorizer_fixed_vocabulary_without_fit():
    vocab = {"b": 0, "a": 1}
    X = [{"a": 2.0, "b": 3.0}]

    dv_t = DictVectorizer(vocabulary=vocab, sparse=False)
    assert_array_equal(dv_t.transform(X), [[3.0, 2.0]])

    dv_inv = DictVectorizer(vocabulary=vocab, sparse=False)
    assert dv_inv.inverse_transform([[3.0, 2.0]]) == [{"b": 3.0, "a": 2.0}]

    dv_names = DictVectorizer(vocabulary=vocab, sparse=False)
    assert_array_equal(dv_names.get_feature_names_out(), ["b", "a"])

    dv_restrict = DictVectorizer(vocabulary=vocab, sparse=False)
    dv_restrict.restrict([False, True])
    assert dv_restrict.vocabulary_ == {"a": 0}
    assert dv_restrict.feature_names_ == ["a"]


def test_dict_vectorizer_unfitted_without_vocabulary():
    dv = DictVectorizer()
    with pytest.raises(NotFittedError):
        dv.transform([{"a": 1}])
    with pytest.raises(NotFittedError):
        check_is_fitted(dv)
    assert not hasattr(dv, "fixed_vocabulary_")
    assert not hasattr(dv, "vocabulary_")
    assert not hasattr(dv, "feature_names_")


def test_dict_vectorizer_empty_vocabulary():
    for empty_vocab in [[], {}]:
        dv = DictVectorizer(vocabulary=empty_vocab)
        with pytest.raises(ValueError, match="empty vocabulary"):
            dv.fit([{"a": 1}])
        with pytest.raises(ValueError, match="empty vocabulary"):
            dv.transform([{"a": 1}])

    # Learned empty vocabulary remains supported
    dv_learned = DictVectorizer(sparse=False).fit([{}])
    assert not dv_learned.fixed_vocabulary_
    assert dv_learned.vocabulary_ == {}
    assert dv_learned.feature_names_ == []
    assert dv_learned.transform([{}]).shape == (1, 0)


@pytest.mark.parametrize("method", ["fit", "fit_transform", "transform"])
@pytest.mark.parametrize(
    "bad_vocab, exc_type, match",
    [
        (["a", "a"], ValueError, "Duplicate feature in vocabulary"),
        ({"a": 0, "b": 0}, ValueError, "Vocabulary contains repeated indices"),
        ({"a": 0, "b": 2}, ValueError, "doesn't contain index 1"),
        ({"a": -1}, ValueError, "doesn't contain index 0"),
        ({"a": 0.0}, ValueError, "Vocabulary indices must be integers"),
        ({"a": 0, "b": 0.0}, ValueError, "Vocabulary indices must be integers"),
        ({"a": False}, ValueError, "Vocabulary indices must be integers"),
        ({"a": 0, "b": False}, ValueError, "Vocabulary indices must be integers"),
        ({"a": 0, "b": True}, ValueError, "Vocabulary indices must be integers"),
        ({"a": []}, ValueError, "Vocabulary indices must be integers"),
        (b"ab", ValueError, "vocabulary cannot be a str or bytes"),
        ("ab", ValueError, "vocabulary cannot be a str or bytes"),
        (123, InvalidParameterError, "The 'vocabulary' parameter"),
    ],
)
def test_dict_vectorizer_invalid_vocabulary(bad_vocab, exc_type, match, method):
    dv = DictVectorizer(vocabulary=bad_vocab)
    with pytest.raises(exc_type, match=match):
        getattr(dv, method)([{"a": 1}])
    assert not hasattr(dv, "fixed_vocabulary_")
    assert not hasattr(dv, "vocabulary_")
    assert not hasattr(dv, "feature_names_")
    with pytest.raises(NotFittedError):
        check_is_fitted(dv)


def test_dict_vectorizer_failed_learned_fit_no_partial_state():
    dv = DictVectorizer()
    with pytest.raises(TypeError, match="Mapping objects are not supported"):
        dv.fit([{"a": {"nested": 1}}])
    assert not hasattr(dv, "fixed_vocabulary_")
    assert not hasattr(dv, "vocabulary_")
    assert not hasattr(dv, "feature_names_")


def test_dict_vectorizer_fixed_vocabulary_restrict_and_refit():
    vocab = ["a", "b", "c"]
    dv = DictVectorizer(vocabulary=vocab, sparse=False).fit([{"a": 1}])
    dv.restrict([True, False, True])
    assert dv.vocabulary_ == {"a": 0, "c": 1}
    assert dv.feature_names_ == ["a", "c"]
    assert dv.vocabulary == ["a", "b", "c"]
    assert_array_equal(dv.transform([{"a": 2, "b": 3, "c": 4}]), [[2.0, 4.0]])

    # Re-fitting restores the constructor-supplied vocabulary
    dv.fit([{"x": 1}])
    assert dv.vocabulary_ == {"a": 0, "b": 1, "c": 2}
    assert dv.feature_names_ == ["a", "b", "c"]


def test_dict_vectorizer_vocabulary_set_params_and_clone():
    X = [{"a": 1, "b": 2}]
    dv = DictVectorizer(sparse=False).fit(X)
    assert not dv.fixed_vocabulary_

    # Transition learned -> fixed
    dv.set_params(vocabulary=["b", "a"]).fit(X)
    assert dv.fixed_vocabulary_
    assert dv.vocabulary_ == {"b": 0, "a": 1}
    assert_array_equal(dv.transform(X), [[2.0, 1.0]])

    # Transition fixed -> different fixed
    dv.set_params(vocabulary={"x": 0}).fit(X)
    assert dv.fixed_vocabulary_
    assert dv.vocabulary_ == {"x": 0}

    # Transition fixed -> learned
    dv.set_params(vocabulary=None).fit(X)
    assert not dv.fixed_vocabulary_
    assert dv.vocabulary_ == {"a": 0, "b": 1}

    # Cloning preserves vocabulary parameter without copying fitted state
    dv_fixed = DictVectorizer(vocabulary={"b": 0, "a": 1}).fit(X)
    cloned = clone(dv_fixed)
    assert cloned.vocabulary == {"b": 0, "a": 1}
    assert not hasattr(cloned, "vocabulary_")
    assert not hasattr(cloned, "feature_names_")
    assert not hasattr(cloned, "fixed_vocabulary_")


def test_dict_vectorizer_fixed_vocabulary_numpy_indices():
    vocab = {"a": np.int64(1), "b": np.int32(0)}
    dv = DictVectorizer(vocabulary=vocab, sparse=False)
    assert_array_equal(dv.fit_transform([{"a": 2, "b": 3}]), [[3.0, 2.0]])
    assert dv.feature_names_ == ["b", "a"]


def test_dict_vectorizer_fixed_vocabulary_pipeline():
    X = [{"a": 1.0, "b": 2.0}, {"a": 3.0, "c": 4.0}]
    pipe = make_pipeline(
        DictVectorizer(vocabulary=["b", "a"]),
        StandardScaler(with_mean=False),
    )
    Xt = pipe.fit_transform(X)
    assert Xt.shape == (2, 2)
    assert pipe[0].fixed_vocabulary_
    assert pipe[0].vocabulary_ == {"b": 0, "a": 1}
    assert_allclose(Xt.toarray(), [[2.0, 1.0], [0.0, 3.0]])
    assert_allclose(pipe.transform([{"a": 2.0}]).toarray(), [[0.0, 2.0]])


def test_dict_vectorizer_fixed_vocabulary_noop_fit():
    # Fixed-vocabulary fit() validates vocabulary without scanning X
    dv = DictVectorizer(vocabulary=["a"])
    dv.fit([{"a": {"unsupported": 1}}])
    assert dv.vocabulary_ == {"a": 0}
    with pytest.raises(TypeError, match="objects are not supported"):
        dv.transform([{"a": {"unsupported": 1}}])
