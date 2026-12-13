# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np
import pytest
import scipy.sparse as sp

from sklearn import config_context
from sklearn.callback import ScoringMonitor
from sklearn.compose import make_column_transformer
from sklearn.feature_selection import RFE, SelectFromModel
from sklearn.linear_model import (
    GammaRegressor,
    LogisticRegression,
    LogisticRegressionCV,
    PoissonRegressor,
    TweedieRegressor,
)
from sklearn.linear_model._design_matrix import _CategoricalBlock, _DesignMatrix
from sklearn.metrics import log_loss
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder
from sklearn.utils._testing import (
    assert_allclose,
    skip_callback_test_if_wasm,
    skip_if_array_api_compat_not_configured,
)
from sklearn.utils.fixes import parse_version, sp_version

SOLVERS = ["lbfgs", "newton-cd", "newton-cd-gram", "newton-cg", "newton-cholesky"]
ESTIMATORS = [
    PoissonRegressor,
    GammaRegressor,
    lambda **kw: TweedieRegressor(power=1.5, link="log", **kw),
]


@pytest.fixture(scope="module")
def categorical_data():
    """Mixed data with categoricals at column 0 and 2.

    Returns
    -------
    X : ndarray
    y : ndarray, strictly positive to work for all GLM regressors
    """
    rng = np.random.default_rng(42)
    n_samples = 300
    X = np.column_stack(
        [
            rng.integers(0, 4, n_samples),  # categorical
            rng.standard_normal(n_samples),
            rng.integers(0, 3, n_samples),  # categorical
            rng.standard_normal(n_samples),
        ]
    ).astype(float)
    X[X[:, 0] == 3, 0] = 7  # non-contiguous levels
    mu = np.exp(0.2 * X[:, 1] - 0.3 * (X[:, 0] == 7) + 0.4 * (X[:, 2] == 1) - 0.5)
    return X, rng.poisson(mu) + 0.5


@pytest.mark.parametrize("Estimator", ESTIMATORS)
@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("alpha", [1.0, 0.0])
@pytest.mark.parametrize("categorical_features", [[0, 2], [True, False, True, False]])
def test_categorical_features_equals_one_hot(
    categorical_data, Estimator, solver, alpha, categorical_features
):
    """Internal one-hot encoding is the same as one-hot encoding up front.

    For alpha=0, the first level of each categorical feature is the reference level
    with coefficient zero, which corresponds to dropping it in the one-hot encoder.
    """
    X, y = categorical_data
    sw = np.linspace(0.5, 2, X.shape[0])
    l1_ratio = 0.5 if solver in ("newton-cd", "newton-cd-gram") else 0.0
    params = dict(
        alpha=alpha, l1_ratio=l1_ratio, solver=solver, tol=1e-10, max_iter=1000
    )
    drop = "first" if alpha == 0 else None
    ref = make_pipeline(
        make_column_transformer(
            (OneHotEncoder(drop=drop, sparse_output=False), [0, 2]),
            remainder="passthrough",
        ),
        Estimator(**params),
    )
    ref.fit(X, y, **{f"{ref.steps[-1][0]}__sample_weight": sw})
    glm = Estimator(**params, categorical_features=categorical_features)
    glm.fit(X, y, sample_weight=sw)

    # The shape of coef_ does not depend on alpha.
    assert glm.coef_.shape == (4 + 3 + 2,)
    assert glm.coef_names_.shape == glm.coef_.shape
    assert glm.n_features_in_ == 4
    # coef_ is in the order of the features of X, i.e. 4 levels of feature 0,
    # feature 1, 3 levels of feature 2, feature 3. The pipeline has the categorical
    # features first.
    if alpha == 0:
        # First levels of feature 0 and 2.
        assert_allclose(glm.coef_[[0, 5]], 0, atol=0)
        coef = glm.coef_[[1, 2, 3, 6, 7, 4, 8]]
    else:
        coef = glm.coef_[[0, 1, 2, 3, 5, 6, 7, 4, 8]]
    assert_allclose(coef, ref[-1].coef_, rtol=1e-6, atol=1e-8)
    assert_allclose(glm.intercept_, ref[-1].intercept_, rtol=1e-6, atol=1e-8)
    assert_allclose(glm.predict(X), ref.predict(X), rtol=1e-6)
    assert_allclose(glm.score(X, y), ref.score(X, y))


def _forbid_materialization(monkeypatch, solver):
    """Make the materialization of one-hot encoded features raise.

    No solver but newton-cd needs the sparse matrix of all features. On top, the
    solvers that compute the Hessian must not even hold the categorical features as
    sparse matrix. This is reserved for the solvers that only use products with X.
    """

    def raise_if_called(self, *args, **kwargs):
        raise AssertionError("One-hot encoded features were materialized.")

    monkeypatch.setattr(_DesignMatrix, "tosparse", raise_if_called)
    if solver not in ("lbfgs", "newton-cg"):
        monkeypatch.setattr(_CategoricalBlock, "tosparse", raise_if_called)
        monkeypatch.setattr(_DesignMatrix, "use_sparse_products", raise_if_called)


@pytest.mark.parametrize(
    "solver", ["lbfgs", "newton-cd-gram", "newton-cg", "newton-cholesky"]
)
def test_categorical_features_do_not_materialize_one_hot(
    categorical_data, solver, monkeypatch
):
    """Test which solvers materialize which part of the one-hot encoded matrix."""
    _forbid_materialization(monkeypatch, solver)
    X, y = categorical_data
    glm = PoissonRegressor(solver=solver, categorical_features=[0, 2]).fit(X, y)
    assert np.isfinite(glm.coef_).all()
    glm.predict(X)


@pytest.mark.parametrize("solver", ["lbfgs", "newton-cholesky"])
def test_categorical_features_no_intercept(categorical_data, solver):
    """Without intercept, the first categorical feature has no reference level."""
    X, y = categorical_data
    params = dict(alpha=0, fit_intercept=False, solver=solver, tol=1e-10)
    glm = PoissonRegressor(categorical_features=[0, 2], **params).fit(X, y)
    assert glm.coef_.shape == (4 + 3 + 2,)
    assert glm.intercept_ == 0
    ct = make_column_transformer(
        (OneHotEncoder(sparse_output=False), [0]),
        (OneHotEncoder(drop="first", sparse_output=False), [2]),
        remainder="passthrough",
    )
    ref = make_pipeline(ct, PoissonRegressor(**params)).fit(X, y)
    assert glm.coef_[5] == 0  # first level of feature 2
    coef = glm.coef_[[0, 1, 2, 3, 6, 7, 4, 8]]  # order of the pipeline
    assert_allclose(coef, ref[-1].coef_, rtol=1e-6, atol=1e-8)
    assert_allclose(glm.predict(X), ref.predict(X), rtol=1e-6)


@pytest.mark.parametrize("solver", ["lbfgs", "newton-cholesky"])
@pytest.mark.parametrize("fit_intercept", [True, False])
@pytest.mark.parametrize("alphas", [(0.0, 1.0), (1.0, 0.0), (0.0, 0.0)])
def test_categorical_features_warm_start(
    categorical_data, solver, fit_intercept, alphas
):
    """Test warm start, in particular when switching reference levels on and off."""
    X, y = categorical_data
    params = dict(
        solver=solver, fit_intercept=fit_intercept, categorical_features=[0, 2]
    )
    params |= dict(tol=1e-10, max_iter=1000)
    glm = PoissonRegressor(alpha=alphas[0], warm_start=True, **params).fit(X, y)
    glm.set_params(alpha=alphas[1]).fit(X, y)
    ref = PoissonRegressor(alpha=alphas[1], **params).fit(X, y)
    assert glm.coef_.shape == ref.coef_.shape
    assert_allclose(glm.coef_, ref.coef_, rtol=1e-5, atol=1e-6)
    assert_allclose(glm.intercept_, ref.intercept_, rtol=1e-5, atol=1e-6)


def test_categorical_features_warm_start_error(categorical_data):
    """Test the error of warm start with a different number of coefficients."""
    X, y = categorical_data
    glm = PoissonRegressor(warm_start=True).fit(X, y)
    glm.set_params(categorical_features=[0, 2])
    msg = "With warm_start=True, .* got 9 instead of 4 coefficients"
    with pytest.raises(ValueError, match=msg):
        glm.fit(X, y)


@pytest.mark.parametrize(
    "n_levels, solver", [(3, "newton-cd-gram"), (200, "newton-cd")]
)
def test_categorical_features_auto_solver(n_levels, solver):
    """Test that solver="auto" uses the number of one-hot encoded columns."""
    rng = np.random.default_rng(0)
    n_samples = 100
    X = np.column_stack(
        [rng.integers(0, n_levels, n_samples), rng.integers(0, n_levels, n_samples)]
    )
    y = rng.poisson(1.0, n_samples)
    glm = PoissonRegressor(alpha=0.1, l1_ratio=0.5, categorical_features=[0, 1])
    glm.fit(X, y)
    assert (glm.coef_.shape[0] > n_samples) == (solver == "newton-cd")
    assert glm.solver_ == solver


def test_categorical_features_input_validation(categorical_data):
    """Test that X and y are validated as without categorical features."""
    X, y = categorical_data
    glm = PoissonRegressor(categorical_features=[0])
    with pytest.raises(ValueError, match="Expected 2D array, got 1D array"):
        glm.fit(X[:, 0], y)
    y_inf = y.copy()
    y_inf[0] = np.inf
    with pytest.raises(ValueError, match="Input y contains infinity"):
        glm.fit(X, y_inf)
    X_nan = X.copy()
    X_nan[0, 1] = np.nan  # numeric feature
    with pytest.raises(ValueError, match="Input X contains NaN"):
        glm.fit(X_nan, y)
    with pytest.raises(ValueError, match="inconsistent numbers of samples"):
        glm.fit(X, y[:-1])
    glm.fit(X, y)
    with pytest.raises(ValueError, match="Expected 2D array, got 1D array"):
        glm.predict(X[:, 0])
    with pytest.raises(ValueError, match="Input X contains NaN"):
        glm.predict(X_nan)


@skip_if_array_api_compat_not_configured
@pytest.mark.parametrize("Estimator", [PoissonRegressor, LogisticRegression])
def test_categorical_features_array_api_dispatch(categorical_data, Estimator):
    """Test the error if array API dispatch is enabled, even for numpy arrays."""
    X, y = categorical_data
    y = y > 1
    est = Estimator(categorical_features=[0, 2])
    msg = "categorical_features is not supported with array API dispatch enabled"
    with config_context(array_api_dispatch=True):
        with pytest.raises(ValueError, match=msg):
            est.fit(X, y)
    est.fit(X, y)
    with config_context(array_api_dispatch=True):
        with pytest.raises(ValueError, match=msg):
            est.predict(X)


@pytest.mark.parametrize("solver", ["lbfgs", "newton-cg"])
@pytest.mark.parametrize("Estimator", [PoissonRegressor, LogisticRegression])
def test_categorical_features_sparse_products(
    categorical_data, Estimator, solver, monkeypatch
):
    """Test that solvers that only use products with X use sparse products."""
    calls = []
    use_sparse_products = _DesignMatrix.use_sparse_products

    def record(self):
        calls.append(self)
        use_sparse_products(self)

    monkeypatch.setattr(_DesignMatrix, "use_sparse_products", record)
    X, y = categorical_data
    est = Estimator(solver=solver, categorical_features=[0, 2]).fit(X, y > 1)
    assert len(calls) == 1
    assert calls[0].blocks[0]._X_sparse is not None
    # Prediction is a single product and does not need it.
    est.predict(X)
    assert len(calls) == 1


def test_predict_without_is_categorical_attribute(categorical_data):
    """Test predict of an estimator fitted before categorical_features existed."""
    X, y = categorical_data
    glm = PoissonRegressor().fit(X, y)
    expected = glm.predict(X)
    del glm.is_categorical_
    assert_allclose(glm.predict(X), expected)


@pytest.mark.parametrize("alpha", [0.0, 1.0])
def test_coef_names(categorical_data, alpha):
    """Test coef_names_ for categoricals (with/without reference) and numerics."""
    X, y = categorical_data
    glm = PoissonRegressor(alpha=alpha, categorical_features=[0, 2]).fit(X, y)
    levels_0 = ["0.0", "1.0", "2.0", "7.0"]
    levels_2 = ["0.0", "1.0", "2.0"]
    expected = [f"x0_{lv}" for lv in levels_0] + ["x1"]
    expected += [f"x2_{lv}" for lv in levels_2] + ["x3"]
    assert list(glm.coef_names_) == expected

    # Without categorical features and without feature names, there are no names.
    glm = PoissonRegressor().fit(X, y)
    assert not hasattr(glm, "coef_names_")
    with pytest.raises(AttributeError, match="only available if"):
        glm.coef_names_

    # Positional names are used for the features of an input without feature names.
    glm = PoissonRegressor(categorical_features=[1]).fit(X, y)
    assert glm.coef_names_[0] == "x0"
    assert glm.coef_names_[-2:].tolist() == ["x2", "x3"]


def test_coef_names_not_fitted():
    """Test that coef_names_ is not available before fit."""
    assert not hasattr(PoissonRegressor(categorical_features=[0]), "coef_names_")


def test_coef_names_without_categoricals_is_feature_names_in():
    """Test that coef_names_ is feature_names_in_ itself, i.e. no extra memory."""
    pd = pytest.importorskip("pandas")
    df = pd.DataFrame({"a": [1.0, 2.0, 3.0, 4.0], "b": [1.0, 0.0, 1.0, 3.0]})
    glm = PoissonRegressor().fit(df, [1, 2, 3, 4])
    assert glm.coef_names_ is glm.feature_names_in_


def test_categorical_features_dataframe():
    """Test categorical_features given as indices, names, mask or "from_dtype"."""
    pd = pytest.importorskip("pandas")
    rng = np.random.default_rng(0)
    n_samples = 200
    df = pd.DataFrame(
        {
            "color": rng.choice(["red", "green", "blue"], n_samples),
            "x": rng.standard_normal(n_samples),
            "size": pd.Categorical(rng.choice(["S", "M"], n_samples)),
        }
    )
    y = rng.poisson(np.exp(0.3 * df["x"] + (df["color"] == "red")))
    by_index = PoissonRegressor(categorical_features=[0, 2]).fit(df, y)
    by_name = PoissonRegressor(categorical_features=["color", "size"]).fit(df, y)
    by_mask = PoissonRegressor(categorical_features=[True, False, True]).fit(df, y)
    assert_allclose(by_name.coef_, by_index.coef_)
    assert_allclose(by_mask.coef_, by_index.coef_)
    assert_allclose(by_name.predict(df), by_index.predict(df))
    assert list(by_name.feature_names_in_) == ["color", "x", "size"]
    for glm in (by_index, by_name, by_mask):
        assert glm.is_categorical_.tolist() == [True, False, True]
    assert list(by_name.coef_names_) == [
        "color_blue",
        "color_green",
        "color_red",
        "x",
        "size_M",
        "size_S",
    ]

    # "from_dtype" only picks the columns with a categorical dtype.
    df_num = df.assign(color=1.0)
    from_dtype = PoissonRegressor(categorical_features="from_dtype").fit(df_num, y)
    assert from_dtype.is_categorical_.tolist() == [False, False, True]
    by_name = PoissonRegressor(categorical_features=["size"]).fit(df_num, y)
    assert from_dtype.coef_.shape == (2 + 2,)
    assert_allclose(from_dtype.coef_, by_name.coef_)
    assert list(from_dtype.coef_names_) == ["color", "x", "size_M", "size_S"]


def test_categorical_features_list_input(categorical_data):
    """Test that X as list of lists gives the same as X as array."""
    X, y = categorical_data
    glm_list = PoissonRegressor(categorical_features=[0, 2]).fit(X.tolist(), y)
    glm = PoissonRegressor(categorical_features=[0, 2]).fit(X, y)
    assert_allclose(glm_list.coef_, glm.coef_)
    assert_allclose(glm_list.predict(X.tolist()), glm.predict(X))
    # Fit on a list and predict on an array.
    assert_allclose(glm_list.predict(X), glm.predict(X))

    # A list with a mix of strings and numbers.
    X_mixed = [[str(row[0]), *row[1:]] for row in X.tolist()]
    glm_mixed = PoissonRegressor(categorical_features=[0, 2]).fit(X_mixed, y)
    assert_allclose(glm_mixed.coef_, glm.coef_)
    assert_allclose(glm_mixed.predict(X_mixed), glm.predict(X))


def test_categorical_features_none_is_default_and_refit(categorical_data):
    """Test that None is the default and that refitting forgets the old encoding."""
    X, y = categorical_data
    assert PoissonRegressor().categorical_features is None
    glm = PoissonRegressor()
    glm.fit(X, y)
    n_coef = glm.coef_.shape[0]
    glm.set_params(categorical_features=[0, 2]).fit(X, y)
    assert glm.coef_.shape[0] > n_coef
    # Refitting without categoricals must forget the encoder.
    glm.set_params(categorical_features=None).fit(X, y)
    assert glm.is_categorical_ is None
    assert glm.coef_.shape[0] == n_coef
    assert not hasattr(glm, "coef_names_")
    glm.predict(X)


def test_categorical_features_sparse_input(categorical_data):
    """Test that sparse and dense input give the same fit and predictions."""
    X, y = categorical_data
    dense = PoissonRegressor(categorical_features=[0, 2]).fit(X, y)
    sparse_X = sp.csr_array(X)
    sparse = PoissonRegressor(categorical_features=[0, 2]).fit(sparse_X, y)
    assert_allclose(sparse.coef_, dense.coef_)
    assert_allclose(sparse.predict(sparse_X), dense.predict(X))


def test_categorical_features_unknown_category_and_nan(categorical_data):
    """Test that unknown categories raise at predict and NaN forms its own level."""
    X, y = categorical_data
    glm = PoissonRegressor(categorical_features=[0, 2]).fit(X, y)
    X_unknown = X[:5].copy()
    X_unknown[0, 0] = 99
    with pytest.raises(ValueError, match="Found unknown categories"):
        glm.predict(X_unknown)

    # Missing values form their own level.
    X_nan = X.copy()
    X_nan[::10, 0] = np.nan
    glm_nan = PoissonRegressor(categorical_features=[0, 2]).fit(X_nan, y)
    assert glm_nan.coef_.shape[0] == glm.coef_.shape[0] + 1
    assert "x0_nan" in glm_nan.coef_names_
    assert np.isfinite(glm_nan.predict(X_nan)).all()


def test_categorical_features_float32(categorical_data):
    """Test that float32 input gives float32 coefficients close to the float64 fit."""
    X, y = categorical_data
    glm = PoissonRegressor(categorical_features=[0, 2], solver="newton-cholesky")
    glm.fit(X.astype(np.float32), y.astype(np.float32))
    assert glm.coef_.dtype == np.float32
    ref = PoissonRegressor(categorical_features=[0, 2], solver="newton-cholesky")
    ref.fit(X, y)
    assert_allclose(glm.coef_, ref.coef_, rtol=1e-3, atol=1e-4)


def test_categorical_features_errors(categorical_data):
    """Test error messages for invalid categorical_features and mismatching X."""
    X, y = categorical_data
    with pytest.raises(ValueError, match="categorical_features set as integer"):
        PoissonRegressor(categorical_features=[10]).fit(X, y)
    with pytest.raises(ValueError, match="without feature names"):
        PoissonRegressor(categorical_features=["a"]).fit(X, y)
    with pytest.raises(ValueError, match="X has 3 features, but"):
        PoissonRegressor(categorical_features=[0]).fit(X, y).predict(X[:, :3])


@pytest.mark.parametrize("Estimator", [PoissonRegressor, LogisticRegression])
def test_categorical_features_warm_start_other_levels(categorical_data, Estimator):
    """Test that a warm start with other levels raises, even if their number is equal.

    The coefficients of the previous fit would silently be used for other levels.
    """
    X, y = categorical_data
    y = y > 1
    est = Estimator(categorical_features=[0, 2], warm_start=True).fit(X, y)
    X_other = X.copy()
    X_other[:, 0] += 10
    msg = "X must have the same features and the same levels of the categorical"
    with pytest.raises(ValueError, match=msg):
        est.fit(X_other, y)
    # Without warm start, other levels are fine.
    est.set_params(warm_start=False).fit(X_other, y)
    # With warm start, the same levels in other rows are fine.
    est.set_params(warm_start=True).fit(X_other[::-1], y[::-1])


@pytest.mark.parametrize("Estimator", [PoissonRegressor, LogisticRegression])
@pytest.mark.parametrize(
    "selector",
    [lambda est: SelectFromModel(est), lambda est: RFE(est, n_features_to_select=2)],
)
def test_categorical_features_feature_selection_error(
    categorical_data, Estimator, selector
):
    """Test the error of feature selectors that need one importance per feature.

    `coef_` has one element per level of a categorical feature.
    """
    X, y = categorical_data
    y = y > 1
    msg = "has one feature importance per level of a categorical feature, 9 in total"
    with pytest.raises(ValueError, match=msg):
        selector(Estimator(categorical_features=[0, 2])).fit(X, y).transform(X)
    # Without categorical features, nothing changes.
    assert selector(Estimator()).fit(X, y).transform(X).shape[0] == X.shape[0]


@pytest.mark.parametrize("Estimator", [PoissonRegressor, LogisticRegression])
def test_categorical_features_polars(Estimator):
    """Test polars dataframes with `categorical_features="from_dtype"`."""
    pl = pytest.importorskip("polars")
    rng = np.random.default_rng(0)
    n_samples = 60
    df = pl.DataFrame(
        {
            "num": rng.standard_normal(n_samples),
            "cat": pl.Series(
                rng.choice(["b", "a", "c"], n_samples), dtype=pl.Categorical
            ),
            "enum": pl.Series(
                rng.choice(["y", "x"], n_samples), dtype=pl.Enum(["y", "x"])
            ),
        }
    )
    y = rng.integers(0, 2, n_samples)
    est = Estimator(categorical_features="from_dtype").fit(df, y)
    np.testing.assert_array_equal(est.is_categorical_, [False, True, True])
    # The levels are sorted, the order of the categories of the dtype is ignored.
    assert list(est.coef_names_) == [
        "num",
        "cat_a",
        "cat_b",
        "cat_c",
        "enum_x",
        "enum_y",
    ]

    X = np.column_stack(
        [
            df["num"].to_numpy(),
            *(df[c].cast(pl.String).to_numpy() for c in ("cat", "enum")),
        ]
    ).astype(object)
    ref = Estimator(categorical_features=[1, 2]).fit(X, y)
    assert_allclose(est.coef_, ref.coef_)
    assert_allclose(est.predict(df), ref.predict(X))


# LogisticRegression
# ------------------
# Order of the coefficients of the pipeline "one-hot encode features 0 and 2, pass
# through 1 and 3" in terms of coef_ of the estimator with categorical_features, which
# is in the order of the features: 4 levels of feature 0, feature 1, 3 levels of
# feature 2, feature 3.
PIPELINE_ORDER = [0, 1, 2, 3, 5, 6, 7, 4, 8]
PIPELINE_ORDER_DROP_FIRST = [1, 2, 3, 6, 7, 4, 8]


@pytest.fixture(scope="module", params=[2, 3])
def classification_data(request, categorical_data):
    """The features of categorical_data with a target of 2 or 3 classes."""
    X, _ = categorical_data
    n_classes = request.param
    rng = np.random.default_rng(0)
    raw = 0.8 * X[:, 1] + (X[:, 0] == 7) - (X[:, 2] == 1) + rng.logistic(size=len(X))
    y = np.digitize(raw, np.quantile(raw, np.arange(1, n_classes) / n_classes))
    return X, y


@pytest.mark.parametrize(
    "solver",
    ["lbfgs", "newton-cd", "newton-cd-gram", "newton-cg", "newton-cholesky", "saga"],
)
@pytest.mark.parametrize("alpha", [1.0, 0.0])
def test_logistic_categorical_features_equals_one_hot(
    classification_data, solver, alpha
):
    """Internal one-hot encoding is the same as one-hot encoding up front."""
    X, y = classification_data
    n_classes = len(np.unique(y))
    # TODO(scipy 1.17): remove once scipy >= 1.17 is minimal version.
    if solver == "newton-cd" and n_classes > 2 and sp_version < parse_version("1.17.0"):
        pytest.skip("newton-cd needs scipy >= 1.17 for sparse multiclass")
    sw = np.linspace(0.5, 2, X.shape[0])
    l1_ratio = 0.5 if solver in ("newton-cd", "newton-cd-gram", "saga") else 0.0
    params = dict(
        alpha=alpha,
        l1_ratio=l1_ratio,
        solver=solver,
        tol=1e-10,
        max_iter=20_000,
        random_state=0,
    )
    drop = "first" if alpha == 0 else None
    ref = make_pipeline(
        make_column_transformer(
            (OneHotEncoder(drop=drop, sparse_output=False), [0, 2]),
            remainder="passthrough",
        ),
        LogisticRegression(**params),
    )
    ref.fit(X, y, logisticregression__sample_weight=sw)
    clf = LogisticRegression(**params, categorical_features=[0, 2])
    clf.fit(X, y, sample_weight=sw)

    assert clf.coef_.shape == (1 if n_classes == 2 else n_classes, 4 + 3 + 2)
    assert clf.coef_names_.shape == (clf.coef_.shape[1],)
    assert clf.n_features_in_ == 4
    assert clf.is_categorical_.tolist() == [True, False, True, False]
    if alpha == 0:
        # First levels of feature 0 and 2.
        assert_allclose(clf.coef_[:, [0, 5]], 0, atol=0)
        coef = clf.coef_[:, PIPELINE_ORDER_DROP_FIRST]
    else:
        coef = clf.coef_[:, PIPELINE_ORDER]
    # The stochastic solver saga is less precise.
    rtol, atol = (1e-4, 1e-6) if solver == "saga" else (1e-6, 1e-8)
    assert_allclose(coef, ref[-1].coef_, rtol=rtol, atol=atol)
    assert_allclose(clf.intercept_, ref[-1].intercept_, rtol=rtol, atol=atol)
    assert_allclose(clf.predict_proba(X), ref.predict_proba(X), rtol=rtol, atol=atol)
    assert_allclose(
        clf.decision_function(X), ref.decision_function(X), rtol=rtol, atol=atol
    )
    np.testing.assert_array_equal(clf.predict(X), ref.predict(X))
    assert clf.decision_function(X).shape == (
        (X.shape[0],) if n_classes == 2 else (X.shape[0], n_classes)
    )


# TODO(scipy 1.17): remove once scipy >= 1.17 is minimal version.
def test_logistic_categorical_features_newton_cd_scipy_below_1_17(
    classification_data, monkeypatch
):
    """Test the error of multiclass newton-cd with scipy < 1.17.

    The solver gets the sparse one-hot encoded matrix, which it supports for
    n_classes >= 3 only with scipy >= 1.17. The error message must not blame a
    sparse X that the user never passed.
    """
    X, y = classification_data
    monkeypatch.setattr(
        "sklearn.linear_model._logistic.sp_version", parse_version("1.16.0")
    )
    clf = LogisticRegression(solver="newton-cd", categorical_features=[0, 2])
    if len(np.unique(y)) == 2:
        clf.fit(X, y)
    else:
        msg = "Solver 'newton-cd' supports categorical_features in a multiclass"
        with pytest.raises(ValueError, match=msg):
            clf.fit(X, y)


@pytest.mark.parametrize("solver", ["liblinear", "sag"])
@pytest.mark.filterwarnings("ignore:The solver 'liblinear' was deprecated")
def test_logistic_categorical_features_other_solvers(classification_data, solver):
    """Test the remaining solvers, which work on the sparse one-hot encoded matrix."""
    X, y = classification_data
    if solver == "liblinear" and len(np.unique(y)) > 2:
        pytest.skip("liblinear does not support multiclass")
    params = dict(solver=solver, tol=1e-10, max_iter=20_000, random_state=0)
    ref = make_pipeline(
        make_column_transformer(
            (OneHotEncoder(sparse_output=False), [0, 2]), remainder="passthrough"
        ),
        LogisticRegression(**params),
    ).fit(X, y)
    clf = LogisticRegression(**params, categorical_features=[0, 2]).fit(X, y)
    assert_allclose(clf.coef_[:, PIPELINE_ORDER], ref[-1].coef_, rtol=1e-4, atol=1e-6)
    assert_allclose(clf.predict_proba(X), ref.predict_proba(X), rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize(
    "solver", ["lbfgs", "newton-cd-gram", "newton-cg", "newton-cholesky"]
)
def test_logistic_categorical_features_do_not_materialize_one_hot(
    classification_data, solver, monkeypatch
):
    """Test which solvers materialize which part of the one-hot encoded matrix."""
    _forbid_materialization(monkeypatch, solver)
    X, y = classification_data
    clf = LogisticRegression(solver=solver, categorical_features=[0, 2]).fit(X, y)
    assert np.isfinite(clf.coef_).all()
    clf.predict_proba(X)


def test_logistic_categorical_features_no_intercept(classification_data):
    """Without intercept, the first categorical feature has no reference level."""
    X, y = classification_data
    params = dict(alpha=0, fit_intercept=False, tol=1e-10, max_iter=1000)
    clf = LogisticRegression(categorical_features=[0, 2], **params).fit(X, y)
    ct = make_column_transformer(
        (OneHotEncoder(sparse_output=False), [0]),
        (OneHotEncoder(drop="first", sparse_output=False), [2]),
        remainder="passthrough",
    )
    ref = make_pipeline(ct, LogisticRegression(**params)).fit(X, y)
    assert_allclose(clf.coef_[:, 5], 0, atol=0)  # first level of feature 2
    coef = clf.coef_[:, [0, 1, 2, 3, 6, 7, 4, 8]]  # order of the pipeline
    assert_allclose(coef, ref[-1].coef_, rtol=1e-5, atol=1e-7)
    assert_allclose(clf.intercept_, 0, atol=0)
    assert_allclose(clf.predict_proba(X), ref.predict_proba(X), rtol=1e-6)


@pytest.mark.parametrize("alphas", [(0.0, 1.0), (1.0, 0.0)])
def test_logistic_categorical_features_warm_start(classification_data, alphas):
    """Test warm start, in particular when switching reference levels on and off."""
    X, y = classification_data
    params = dict(categorical_features=[0, 2], tol=1e-10, max_iter=1000)
    params["solver"] = "newton-cholesky"  # more precise than lbfgs
    clf = LogisticRegression(alpha=alphas[0], warm_start=True, **params).fit(X, y)
    clf.set_params(alpha=alphas[1]).fit(X, y)
    ref = LogisticRegression(alpha=alphas[1], **params).fit(X, y)
    assert_allclose(clf.coef_, ref.coef_, rtol=1e-4, atol=1e-5)
    assert_allclose(clf.intercept_, ref.intercept_, rtol=1e-4, atol=1e-5)

    clf = LogisticRegression(warm_start=True).fit(X, y)
    clf.set_params(categorical_features=[0, 2])
    msg = "With warm_start=True, .* got 9 instead of 4 coefficients"
    with pytest.raises(ValueError, match=msg):
        clf.fit(X, y)


def test_logistic_categorical_features_dataframe():
    """Test a dataframe with string categories, "from_dtype" and string classes."""
    pd = pytest.importorskip("pandas")
    rng = np.random.default_rng(0)
    n_samples = 200
    df = pd.DataFrame(
        {
            "color": pd.Categorical(rng.choice(["red", "green", "blue"], n_samples)),
            "x": rng.standard_normal(n_samples),
        }
    )
    y = np.where(df["x"] + (df["color"] == "red") > 0.5, "yes", "no")
    clf = LogisticRegression(categorical_features="from_dtype").fit(df, y)
    assert clf.is_categorical_.tolist() == [True, False]
    assert list(clf.coef_names_) == ["color_blue", "color_green", "color_red", "x"]
    assert clf.coef_.shape == (1, 4)
    assert set(clf.predict(df)) <= {"yes", "no"}
    assert clf.score(df, y) > 0.7
    with pytest.raises(ValueError, match="Found unknown categories"):
        clf.predict(df.assign(color="pink"))

    # Refitting without categorical features forgets them.
    clf.set_params(categorical_features=None).fit(df[["x"]], y)
    assert clf.is_categorical_ is None
    assert clf.coef_.shape == (1, 1)
    clf.predict(df[["x"]])


def test_logistic_categorical_features_sparsify(classification_data):
    """Test that prediction works with a sparse coef_."""
    X, y = classification_data
    clf = LogisticRegression(categorical_features=[0, 2]).fit(X, y)
    expected = clf.decision_function(X)
    clf.sparsify()
    assert sp.issparse(clf.coef_)
    assert_allclose(clf.decision_function(X), expected)


def test_logistic_cv_has_no_categorical_features(classification_data):
    """LogisticRegressionCV does not support categorical features (yet)."""
    X, y = classification_data
    assert "categorical_features" not in LogisticRegressionCV().get_params()
    clf = LogisticRegressionCV(alphas=3, cv=3, scoring="neg_log_loss").fit(X, y)
    assert not hasattr(clf, "is_categorical_")
    assert clf.predict(X).shape == y.shape


@skip_callback_test_if_wasm
@pytest.mark.parametrize("alpha", [1.0, 0.0])
def test_logistic_categorical_features_callbacks(classification_data, alpha):
    """Test that callbacks get the data and coefficients of the public API.

    The solver works on an internal design matrix with its own layout of the
    coefficients. ScoringMonitor calls predict_proba of an estimator with the
    coefficients of each iteration on the data it receives.
    """
    X, y = classification_data
    monitor = ScoringMonitor(scoring_train="neg_log_loss")
    clf = LogisticRegression(alpha=alpha, solver="lbfgs", categorical_features=[0, 2])
    clf.set_callbacks(monitor).fit(X, y)
    scores = [row["neg_log_loss"] for row in monitor.get_logs().train_scores]
    assert len(scores) >= clf.n_iter_[0]
    assert np.all(np.isfinite(scores))
    # The fit task and the last iteration both score the fitted model.
    expected = -log_loss(y, clf.predict_proba(X))
    assert scores[0] == pytest.approx(expected)
    assert scores[-1] == pytest.approx(expected)
