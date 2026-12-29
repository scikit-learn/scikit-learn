import numpy as np
import pytest

from sklearn.ensemble import (
    HistGradientBoostingClassifier,
    HistGradientBoostingRegressor,
)


@pytest.mark.parametrize(
    "Estimator",
    [
        HistGradientBoostingRegressor,
        HistGradientBoostingClassifier,
    ],
)
def test_categorical_missing_distinct_from_unknown(Estimator):
    X = np.repeat(
        np.array([[0.0], [1.0], [np.nan]]),
        100,
        axis=0,
    )
    y = np.repeat([0, 0, 1], 100)

    model = Estimator(
        categorical_features=[0],
        random_state=0,
        early_stopping=False,
    ).fit(X, y)

    encoded = model._preprocess_X(
        np.array([[0.0], [1.0], [np.nan], [2.0]]), reset=False
    ).ravel()

    assert encoded[2] == 2.0
    assert np.isnan(encoded[3])
    assert encoded[2] not in encoded[:2]


def test_numerical_missing_unchanged():
    X = np.array([[0.0], [1.0], [np.nan]] * 100)
    y = np.tile([0, 0, 1], 100)

    model = HistGradientBoostingRegressor(
        categorical_features=None,
        random_state=0,
        early_stopping=False,
    ).fit(X, y)

    assert np.isfinite(model.predict([[np.nan]])).all()


@pytest.mark.parametrize(
    "Estimator",
    [
        HistGradientBoostingRegressor,
        HistGradientBoostingClassifier,
    ],
)
def test_prediction_separation(Estimator):
    X = np.repeat([[0.0], [1.0], [np.nan]], 100, axis=0)
    y = np.repeat([0, 0, 1], 100)

    model = Estimator(
        categorical_features=[0],
        random_state=0,
        early_stopping=False,
        max_iter=50,
    ).fit(X, y)

    X_test = [[0.0], [1.0], [np.nan], [2.0]]

    if hasattr(model, "predict_proba"):
        predictions = model.predict_proba(X_test)[:, 1]
    else:
        predictions = model.predict(X_test)

    assert predictions[2] > predictions[3] + 0.5


@pytest.mark.parametrize(
    "max_bins,n_categories",
    [(2, 2), (3, 2), (255, 254), (255, 255)],
)
def test_categorical_bin_capacity(max_bins, n_categories):
    categories = np.arange(n_categories, dtype=float)
    X = np.repeat(np.append(categories, np.nan), 30).reshape(-1, 1)
    y = np.repeat(np.append(np.zeros(n_categories), 1), 30)

    model = HistGradientBoostingRegressor(
        categorical_features=[0],
        max_bins=max_bins,
        max_iter=5,
        early_stopping=False,
        random_state=0,
    ).fit(X, y)

    encoded = model._preprocess_X(
        np.array([[0.0], [np.nan], [float(n_categories)]]),
        reset=False,
    ).ravel()

    expected_missing = float(n_categories) if n_categories < max_bins else np.nan

    np.testing.assert_equal(
        encoded,
        [0.0, expected_missing, np.nan],
    )

    assert np.isfinite(model.predict([[0.0], [np.nan], [float(n_categories)]])).all()


def test_no_missing_during_training():
    X = np.repeat([[0.0], [1.0]], 30, axis=0)
    y = np.repeat([0, 1], 30)

    model = HistGradientBoostingRegressor(
        categorical_features=[0],
        early_stopping=False,
    ).fit(X, y)

    encoded = model._preprocess_X(
        np.array([[np.nan], [2.0]]),
        reset=False,
    )

    assert np.isnan(encoded).all()


def test_multiple_categorical_features():
    X = np.tile(
        [
            [-1.0, 0.0, 10.0],
            [np.nan, 1.0, 20.0],
            [2.0, np.nan, 30.0],
            [3.0, 0.0, np.nan],
        ],
        (30, 1),
    )

    y = np.tile([0.0, 1.0, 2.0, 3.0], 30)

    model = HistGradientBoostingRegressor(
        categorical_features=[1, 2],
        early_stopping=False,
    ).fit(X, y)

    encoded = model._preprocess_X(
        np.array(
            [
                [np.nan, np.nan, np.nan],
                [-1.0, 9.0, 99.0],
            ]
        ),
        reset=False,
    )

    np.testing.assert_equal(
        encoded,
        [
            [2.0, 3.0, np.nan],
            [np.nan, np.nan, -1.0],
        ],
    )


def test_string_categories():
    X = np.repeat(
        np.array([["A"], ["B"], [np.nan]], dtype=object),
        30,
        axis=0,
    )
    y = np.repeat([0, 0, 1], 30)

    model = HistGradientBoostingRegressor(
        categorical_features=[0],
        early_stopping=False,
    ).fit(X, y)

    encoded = model._preprocess_X(
        np.array(
            [["A"], ["B"], [np.nan], ["C"]],
            dtype=object,
        ),
        reset=False,
    ).ravel()

    np.testing.assert_equal(
        encoded,
        [0.0, 1.0, 2.0, np.nan],
    )


def test_dataframe_categorical_missing():
    pd = pytest.importorskip("pandas")

    X = pd.DataFrame(
        {
            "material": pd.Categorical(["A", "B", None] * 30),
        }
    )

    y = np.tile([0.0, 0.0, 1.0], 30)

    model = HistGradientBoostingRegressor(
        categorical_features="from_dtype",
        early_stopping=False,
        random_state=0,
    ).fit(X, y)

    X_test = pd.DataFrame(
        {
            "material": pd.Categorical(["A", None, "C"]),
        }
    )

    encoded = model._preprocess_X(X_test, reset=False).ravel()

    np.testing.assert_equal(encoded, [0.0, 2.0, np.nan])
