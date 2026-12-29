"""
==========================================
Prediction intervals from regression trees
==========================================

This example shows how quantile regression can be used to create prediction
intervals with :class:`~sklearn.ensemble.GradientBoostingRegressor`, and how to
tune them to reach a given coverage. The last part shows how the same idea applies to
:class:`~sklearn.ensemble.RandomForestRegressor` and how, for forests, the
calibration of the resulting interval is especially sensitive to the
tree-growth parameters.

See :ref:`sphx_glr_auto_examples_ensemble_plot_hgbt_regression.py` for an
example showcasing some other features of
:class:`~ensemble.HistGradientBoostingRegressor`.

"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

# %%
# Generate some data for a synthetic regression problem by applying the
# function f to uniformly sampled random inputs.
import numpy as np

from sklearn.model_selection import train_test_split


def f(x):
    """The function to predict."""
    return x * np.sin(x)


rng = np.random.RandomState(42)
X = np.atleast_2d(rng.uniform(0, 10.0, size=1000)).T
expected_y = f(X).ravel()

# %%
# To make the problem interesting, we generate observations of the target y as
# the sum of a deterministic term computed by the function f and a random noise
# term that follows a centered `log-normal
# <https://en.wikipedia.org/wiki/Log-normal_distribution>`_. To make this even
# more interesting we consider the case where the amplitude of the noise
# depends on the input variable x (heteroscedastic noise).
#
# The lognormal distribution is non-symmetric and long tailed: observing large
# outliers is likely but it is impossible to observe small outliers.
sigma = 0.5 + X.ravel() / 10
noise = rng.lognormal(sigma=sigma) - np.exp(sigma**2 / 2)
y = expected_y + noise

# %%
# Split into train, test datasets:
X_train, X_test, y_train, y_test = train_test_split(X, y, random_state=0)

# %%
# Fitting non-linear quantile and least squares regressors
# --------------------------------------------------------
#
# With ``loss="quantile"``, a gradient boosting model minimizes the pinball loss
# to predict a single quantile, whose level is set by the ``alpha`` parameter. We
# therefore fit one model per level: `alpha=0.05`, `alpha=0.5` and `alpha=0.95`.
# In each model, the trees are fitted sequentially: each leaf holds the quantile
# of the residuals of the previous trees, for the training samples that reach it.
#
# The models obtained for `alpha=0.05` and `alpha=0.95` produce a 90% coverage
# interval (95% - 5% = 90%).
#
# The model trained with `alpha=0.5` produces a regression of the median: on
# average, there should be the same number of target observations above and
# below the predicted values.
#
# We set `min_samples_leaf=40`: about 2 of the 40 samples of a leaf are then
# expected below its 5% quantile (or above its 95% quantile), so the value of the
# leaf does not only depend on its most extreme sample.
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.metrics import mean_pinball_loss, mean_squared_error

all_models = {}
common_params = dict(
    learning_rate=0.05,
    n_estimators=200,
    max_depth=2,
    min_samples_leaf=40,
)
for alpha in [0.05, 0.5, 0.95]:
    gbr = GradientBoostingRegressor(loss="quantile", alpha=alpha, **common_params)
    all_models["q %1.2f" % alpha] = gbr.fit(X_train, y_train)

# %%
# Notice that :class:`~sklearn.ensemble.HistGradientBoostingRegressor` is much
# faster than :class:`~sklearn.ensemble.GradientBoostingRegressor` starting with
# intermediate datasets (`n_samples >= 10_000`), which is not the case of the
# present example.
#
# For the sake of comparison, we also fit a baseline model trained with the
# usual (mean) squared error (MSE).
gbr_ls = GradientBoostingRegressor(loss="squared_error", **common_params)
all_models["mse"] = gbr_ls.fit(X_train, y_train)

# %%
# Create an evenly spaced evaluation set of input values spanning the [0, 10]
# range.
x_plot = np.atleast_2d(np.linspace(0, 10, 1000)).T

# %%
# Plot the true conditional mean function f, the predictions of the conditional
# mean (loss equals squared error), the conditional median and the conditional
# 90% interval (from 5th to 95th conditional percentiles).
import matplotlib.pyplot as plt

y_pred = all_models["mse"].predict(x_plot)
y_lower = all_models["q 0.05"].predict(x_plot)
y_upper = all_models["q 0.95"].predict(x_plot)
y_med = all_models["q 0.50"].predict(x_plot)

fig = plt.figure(figsize=(10, 10))
plt.plot(x_plot, f(x_plot), "black", linewidth=3, label=r"$f(x) = x\,\sin(x)$")
plt.plot(X_train, y_train, ".", color="gray", markersize=5, label="Training samples")
plt.plot(X_test, y_test, "b.", markersize=10, label="Test observations")
plt.plot(x_plot, y_med, "tab:orange", linewidth=3, label="Predicted median")
plt.plot(x_plot, y_pred, "tab:green", linewidth=3, label="Predicted mean")
plt.fill_between(
    x_plot.ravel(), y_lower, y_upper, alpha=0.4, label="Predicted 90% interval"
)
plt.xlabel("$x$")
plt.ylabel("$f(x)$")
plt.ylim(-10, 42)
plt.legend(loc="upper left")
plt.show()

# %%
# Comparing the predicted median with the predicted mean, we note that the
# median is on average below the mean as the noise is skewed towards high
# values (large outliers). The median estimate also seems to be smoother
# because of its natural robustness to outliers.
#
# Also observe that the inductive bias of gradient boosting trees is
# unfortunately preventing our 0.05 quantile to fully capture the sinoisoidal
# shape of the signal, in particular around x=8. Tuning hyper-parameters can
# reduce this effect as shown later in this notebook.
#
# Analysis of the error metrics
# -----------------------------
#
# Measure the models with :func:`~sklearn.metrics.mean_squared_error` and
# :func:`~sklearn.metrics.mean_pinball_loss` metrics on the training dataset.
import pandas as pd


def highlight_min(x):
    x_min = x.min()
    return ["font-weight: bold" if v == x_min else "" for v in x]


results = []
for name, gbr in sorted(all_models.items()):
    metrics = {"model": name}
    y_pred = gbr.predict(X_train)
    for alpha in [0.05, 0.5, 0.95]:
        metrics["pbl=%1.2f" % alpha] = mean_pinball_loss(y_train, y_pred, alpha=alpha)
    metrics["MSE"] = mean_squared_error(y_train, y_pred)
    results.append(metrics)

pd.DataFrame(results).set_index("model").style.apply(highlight_min)

# %%
# One column shows all models evaluated by the same metric. The minimum number
# on a column should be obtained when the model is trained and measured with
# the same metric. This should be always the case on the training set if the
# training converged.
#
# Note that because the target distribution is asymmetric, the expected
# conditional mean and conditional median are significantly different and
# therefore one could not use the squared error model get a good estimation of
# the conditional median nor the converse.
#
# If the target distribution were symmetric and had no outliers (e.g. with a
# Gaussian noise), then median estimator and the least squares estimator would
# have yielded similar predictions.
#
# We then do the same on the test set.
results = []
for name, gbr in sorted(all_models.items()):
    metrics = {"model": name}
    y_pred = gbr.predict(X_test)
    for alpha in [0.05, 0.5, 0.95]:
        metrics["pbl=%1.2f" % alpha] = mean_pinball_loss(y_test, y_pred, alpha=alpha)
    metrics["MSE"] = mean_squared_error(y_test, y_pred)
    results.append(metrics)

pd.DataFrame(results).set_index("model").style.apply(highlight_min)


# %%
# Errors are higher meaning the models slightly overfitted the data. It still
# shows that the best test metric is obtained when the model is trained by
# minimizing this same metric.
#
# Note that the conditional median estimator is competitive with the squared
# error estimator in terms of MSE on the test set: this can be explained by
# the fact the squared error estimator is very sensitive to large outliers
# which can cause significant overfitting. This can be seen on the right hand
# side of the previous plot. The conditional median estimator is biased
# (underestimation for this asymmetric noise) but is also naturally robust to
# outliers and overfits less.
#
# Tuning each quantile on the pinball loss
# ----------------------------------------
#
# In the plot above, we observed that the 5th percentile regressor seems to
# underfit and could not adapt to sinusoidal shape of the signal. There is no
# reason that the same hyper-parameters are suitable for all the quantiles.
#
# To get a good estimate of a given quantile, we can tune the hyper-parameters by
# cross-validation on the pinball loss at this level. We do it separately for the
# 5th and the 95th percentiles:
from sklearn.metrics import make_scorer
from sklearn.model_selection import GridSearchCV

param_grid = {
    "learning_rate": [0.05, 0.1, 0.2],
    "n_estimators": [50, 100, 200],
    "min_samples_leaf": [10, 40],
}
tuned_models = {}
for alpha in [0.05, 0.95]:
    search = GridSearchCV(
        GradientBoostingRegressor(
            loss="quantile", alpha=alpha, max_depth=2, random_state=0
        ),
        param_grid,
        scoring=make_scorer(mean_pinball_loss, alpha=alpha, greater_is_better=False),
        n_jobs=2,
    ).fit(X_train, y_train)
    tuned_models[alpha] = search.best_estimator_
    print(f"alpha={alpha}: {search.best_params_}")


# %%
def plot_interval(y_low, y_high, title, y_median=None):
    plt.figure(figsize=(10, 10))
    plt.plot(x_plot, f(x_plot), "black", linewidth=3, label=r"$f(x) = x\,\sin(x)$")
    plt.plot(
        X_train, y_train, ".", color="gray", markersize=5, label="Training samples"
    )
    plt.plot(X_test, y_test, "b.", markersize=10, label="Test observations")
    if y_median is not None:
        plt.plot(x_plot, y_median, "tab:orange", linewidth=3, label="Predicted median")
    plt.fill_between(
        x_plot.ravel(), y_low, y_high, alpha=0.4, label="Predicted 90% interval"
    )
    plt.xlabel("$x$")
    plt.ylabel("$f(x)$")
    plt.ylim(-10, 42)
    plt.legend(loc="upper left")
    plt.title(title)
    plt.show()


plot_interval(
    tuned_models[0.05].predict(x_plot),
    tuned_models[0.95].predict(x_plot),
    title="Gradient boosting, each quantile tuned on the pinball loss",
)

# %%
# The plot looks qualitatively better than for the untuned models, especially
# for the shape of the lower quantile.
#
# .. _calibration-section:
#
# Calibration of the prediction interval
# --------------------------------------
#
# The two quantile regressors define a 90% prediction interval: if they are
# well-calibrated, on average 90% of the observations should lie within this
# interval. To check it, we compute the coverage fraction, i.e. the proportion of
# observations that fall within the prediction intervals:


def coverage_fraction(y, interval):
    return np.mean((y >= interval[:, 0]) & (y <= interval[:, 1]))


for name, X_eval, y_eval in [("train", X_train, y_train), ("test", X_test, y_test)]:
    interval = np.column_stack([tuned_models[a].predict(X_eval) for a in (0.05, 0.95)])
    print(f"{name} coverage: {coverage_fraction(y_eval, interval):.1%}")

# %%
# The coverage is close to 90% on the training set, but clearly below on the test
# set, even if a test set of 250 samples only gives a rough estimate (its standard
# error is about 2%).
#
# Tuning on the pinball loss does not guarantee that the interval is
# well-calibrated. This loss rewards both the calibration of the quantile and how
# well it follows the variations of the target with `X`: a model can improve on the
# latter and still have the lowest loss when it is not well-calibrated.
#
# Tuning the prediction interval
# ------------------------------
#
# If the goal is to get an interval with a given coverage, it is better to tune the
# interval itself. Coverage alone is not enough: a very wide interval trivially
# covers most observations. We therefore look for the narrowest interval among
# those that reach the target coverage.
#
# To do this with the usual scikit-learn tools, we define a small meta-estimator
# that fits the same regressor for the two quantile levels, and predicts both
# bounds of the interval:
from sklearn.base import BaseEstimator, RegressorMixin, clone


class PredictionIntervalRegressor(RegressorMixin, BaseEstimator):
    def __init__(self, estimator, quantile_param="quantile", level=0.9):
        self.estimator = estimator
        self.quantile_param = quantile_param
        self.level = level

    def fit(self, X, y):
        alpha = (1 - self.level) / 2
        self.lower_, self.upper_ = [
            clone(self.estimator).set_params(**{self.quantile_param: q}).fit(X, y)
            for q in (alpha, 1 - alpha)
        ]
        return self

    def predict(self, X):
        return np.column_stack([self.lower_.predict(X), self.upper_.predict(X)])


def mean_width(y, interval):
    return np.mean(interval[:, 1] - interval[:, 0])


interval_scoring = {
    "coverage": make_scorer(coverage_fraction),
    "width": make_scorer(mean_width),
}


def narrowest_valid_interval(cv_results, min_coverage=0.9):
    """Index of the narrowest interval that reaches the minimal coverage."""
    cv_results = pd.DataFrame(cv_results)
    is_valid = cv_results["mean_test_coverage"] >= min_coverage
    return cv_results.loc[is_valid, "mean_test_width"].idxmin()


# %%
# We tune the number of trees, and also the nominal `level` of the interval: as seen
# above, the coverage on new data can be lower than the nominal level, so a level
# above 90% can be needed to cover 90% of the observations.
gbr_search = GridSearchCV(
    PredictionIntervalRegressor(
        GradientBoostingRegressor(
            loss="quantile",
            learning_rate=0.1,
            max_depth=2,
            min_samples_leaf=40,
            random_state=0,
        ),
        quantile_param="alpha",
    ),
    param_grid={
        "estimator__n_estimators": [10, 25, 50, 100, 200],
        "level": [0.9, 0.92, 0.94, 0.96],
    },
    scoring=interval_scoring,
    refit=narrowest_valid_interval,
    n_jobs=2,
).fit(X_train, y_train)
print(gbr_search.best_params_)

cv_results = pd.DataFrame(gbr_search.cv_results_).rename(
    columns={
        "param_estimator__n_estimators": "n_estimators",
        "param_level": "level",
        "mean_test_coverage": "coverage",
        "mean_test_width": "width",
    }
)
cv_results.pivot(
    index="n_estimators", columns="level", values=["coverage", "width"]
).style.format("{:.1%}", subset=["coverage"]).format("{:.2f}", subset=["width"])

# %%
# For a given level, adding trees makes the interval narrower but decreases its
# coverage, because the models overfit the training set. With `level=0.9`, only the
# smallest model reaches 90% coverage, with a wide interval. A slightly higher level
# allows using more trees, and gives a narrower interval for the same coverage.
#
# We check the selected model on the test set, which was not used for the tuning:
y_pred_interval = gbr_search.predict(X_test)
print(
    f"test coverage: {coverage_fraction(y_test, y_pred_interval):.1%}, "
    f"mean width: {mean_width(y_test, y_pred_interval):.2f}"
)

# %%
plot_interval(
    *gbr_search.predict(x_plot).T,
    title="Gradient boosting, interval tuned for a 90% coverage",
)

# %%
# The coverage is now at least 90%, but the lower bound follows the signal less
# closely than when it was tuned on the pinball loss: the same hyper-parameters are
# used for both bounds, and only the average coverage is controlled. The interval
# can still be too wide for some values of `X` and too narrow for others.
#
# To summarize, tune on the pinball loss to estimate a given quantile, and on the
# coverage and the width to get a prediction interval.
#
# The calibration of a single quantile can be checked in the same way: the quantile
# at level `alpha` is the upper bound of an interval whose lower bound is `-inf`, and
# the coverage of this interval should be `alpha`. The width of such an interval is
# infinite, so it cannot be used to compare models: use the pinball loss instead,
# among the models that are close enough to the expected coverage.
#
# Quantile regression with random forests
# ----------------------------------------
#
# :class:`~sklearn.ensemble.RandomForestRegressor` and
# :class:`~sklearn.ensemble.ExtraTreesRegressor` also support quantile
# regression, with one model per quantile level as above. The parameters are
# named differently: use ``criterion="quantile"`` instead of ``loss="quantile"``,
# and ``quantile`` instead of ``alpha``.
#
# The trees are also fitted differently: they are independent, and each leaf
# holds the empirical quantile of the target itself rather than of residuals. The
# forest predicts the average of those per-tree quantile estimates.
from sklearn.ensemble import RandomForestRegressor

rf_models = {}
rf_common_params = dict(
    n_estimators=200,
    min_samples_leaf=40,  # same value as for gradient boosting
    random_state=0,
)
for alpha in [0.05, 0.5, 0.95]:
    rf = RandomForestRegressor(criterion="quantile", quantile=alpha, **rf_common_params)
    rf_models["rf q %1.2f" % alpha] = rf.fit(X_train, y_train)

# %%
plot_interval(
    rf_models["rf q 0.05"].predict(x_plot),
    rf_models["rf q 0.95"].predict(x_plot),
    y_median=rf_models["rf q 0.50"].predict(x_plot),
    title="Random forest quantile regression",
)

# %%
# The overall shape of the prediction interval is similar to the one obtained
# with :class:`~sklearn.ensemble.GradientBoostingRegressor`.
#
# Calibration depends on the tree-growth parameters
# ----------------------------------------------------
#
# A forest's quantile prediction averages many per-tree quantile estimates.
# Whether the resulting interval is *valid* (close to 90% coverage) is a
# different question from whether it is *useful* (as narrow as possible for
# that coverage), and the tree-growth parameters (`max_depth`,
# `min_samples_leaf`, `min_samples_split`, `max_leaf_nodes`, etc.) affect
# these two aspects very differently.
#
# The forest above uses `max_depth=None` and `min_samples_leaf=40`. We compare it
# with two other configurations by cross-validation, with a fixed `level=0.9`:
from sklearn.model_selection import cross_validate

for params in [
    {"max_depth": None, "min_samples_leaf": 40},
    {"max_depth": 1, "min_samples_leaf": 40},
    {"max_depth": None, "min_samples_leaf": 5},
]:
    rf = RandomForestRegressor(
        criterion="quantile", n_estimators=200, random_state=0, **params
    )
    scores = cross_validate(
        PredictionIntervalRegressor(rf),
        X_train,
        y_train,
        scoring=interval_scoring,
        n_jobs=2,
    )
    print(
        f"{params}: coverage = {scores['test_coverage'].mean():.1%}, "
        f"interval width = {scores['test_width'].mean():.2f}"
    )

# %%
# With `min_samples_leaf=40`, both `max_depth=1` and `max_depth=None` land close
# to the target 90% coverage: on this dataset, depth alone has little effect on
# the coverage. Where they do differ is efficiency: shallow trees produce leaves
# that mix together heterogeneous regions of the input space, so their
# (still valid) interval is needlessly wide.
#
# `min_samples_leaf=5` tells a different story: coverage drops to ~70%, well
# short of the 90% target. Leaves this small do not contain enough samples to
# estimate the 5th/95th percentiles, so the interval is both invalid and
# (deceptively) narrower.
#
# For forests, small leaves bias extreme quantiles towards the center of the
# distribution: with fewer than `1 / min(alpha, 1 - alpha)` samples (20 for
# `alpha=0.05`/`0.95`), the estimate is close to the most extreme sample of the
# leaf. Averaging more trees does not remove this bias. Larger leaves reduce it,
# but they also mix heterogeneous regions of the input space.
#
# `min_samples_leaf=40`, i.e. `2 / min(alpha, 1 - alpha)`, is a reasonable starting
# point: about 2 samples of each leaf lie beyond the estimated quantile. The best
# value depends on the dataset: to get a prediction interval, it can be tuned
# together with `level`, as we did above for gradient boosting.
#
# Gradient boosting is less sensitive to the size of the leaves, because each tree
# corrects the errors of the previous ones.
