"""
==========================================
Prediction intervals from regression trees
==========================================

This example shows how quantile regression can be used to create prediction
intervals with :class:`~sklearn.ensemble.GradientBoostingRegressor`. The
last part shows how the same idea applies to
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
# We set `min_samples_leaf=40`, a good value for the 5% and 95% levels both
# theoretically and empirically:
#
# - in theory, about 2 of the 40 samples of a leaf are expected below its 5%
#   quantile (or above its 95% quantile), so the value of the leaf does not only
#   depend on its most extreme sample;
# - in practice, leaf sizes around 40 to 80 are typically selected on real-world
#   datasets when tuning for the narrowest interval with a coverage close to 90%,
#   for gradient boosting as well as for random forests.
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
plt.plot(X_test, y_test, "b.", markersize=10, label="Test observations")
plt.plot(x_plot, y_med, "tab:orange", linewidth=3, label="Predicted median")
plt.plot(x_plot, y_pred, "tab:green", linewidth=3, label="Predicted mean")
plt.fill_between(
    x_plot.ravel(), y_lower, y_upper, alpha=0.4, label="Predicted 90% interval"
)
plt.xlabel("$x$")
plt.ylabel("$f(x)$")
plt.ylim(-10, 25)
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
# Tuning the hyper-parameters of the quantile regressors
# ------------------------------------------------------
#
# In the plot above, we observed that the 5th percentile regressor seems to
# underfit and could not adapt to sinusoidal shape of the signal.
#
# The hyper-parameters of the model were approximately hand-tuned for the
# median regressor and there is no reason that the same hyper-parameters are
# suitable for the 5th percentile regressor.
#
# To confirm this hypothesis, we tune the hyper-parameters of a new regressor
# of the 5th percentile by selecting the best model parameters by
# cross-validation on the pinball loss with `alpha=0.05`:

# %%
from pprint import pprint

from sklearn.experimental import enable_halving_search_cv  # noqa: F401
from sklearn.metrics import make_scorer
from sklearn.model_selection import HalvingRandomSearchCV

param_grid = dict(
    learning_rate=[0.05, 0.1, 0.2],
    max_depth=[2, 5, 10],
    min_samples_leaf=[5, 10, 20, 40],
    min_samples_split=[5, 10, 20, 30, 50],
)
neg_mean_pinball_loss_05p_scorer = make_scorer(
    mean_pinball_loss,
    alpha=0.05,
    greater_is_better=False,  # maximize the negative loss
)
gbr = GradientBoostingRegressor(loss="quantile", alpha=0.05, random_state=0)
search_05p = HalvingRandomSearchCV(
    gbr,
    param_grid,
    resource="n_estimators",
    max_resources=250,
    min_resources=50,
    scoring=neg_mean_pinball_loss_05p_scorer,
    n_jobs=2,
    random_state=0,
).fit(X_train, y_train)
pprint(search_05p.best_params_)

# %%
# We observe that the hyper-parameters that were hand-tuned for the median
# regressor are in the same range as the hyper-parameters suitable for the 5th
# percentile regressor.
#
# Let's now tune the hyper-parameters for the 95th percentile regressor. We
# need to redefine the `scoring` metric used to select the best model, along
# with adjusting the `alpha` parameter of the inner gradient boosting estimator
# itself:
from sklearn.base import clone

neg_mean_pinball_loss_95p_scorer = make_scorer(
    mean_pinball_loss,
    alpha=0.95,
    greater_is_better=False,  # maximize the negative loss
)
search_95p = clone(search_05p).set_params(
    estimator__alpha=0.95,
    scoring=neg_mean_pinball_loss_95p_scorer,
)
search_95p.fit(X_train, y_train)
pprint(search_95p.best_params_)

# %%
# The result shows that the hyper-parameters for the 95th percentile regressor
# identified by the search procedure are roughly in the same range as the hand-tuned
# hyper-parameters for the median regressor and the hyper-parameters
# identified by the search procedure for the 5th percentile regressor. However,
# the hyper-parameter searches did lead to an improved 90% coverage interval
# that is comprised by the predictions of those two tuned quantile regressors.
# Note that the prediction of the upper 95th percentile has a much coarser shape
# than the prediction of the lower 5th percentile because of the outliers:
y_lower_plot = search_05p.predict(x_plot)
y_upper_plot = search_95p.predict(x_plot)

fig = plt.figure(figsize=(10, 10))
plt.plot(x_plot, f(x_plot), "black", linewidth=3, label=r"$f(x) = x\,\sin(x)$")
plt.plot(X_test, y_test, "b.", markersize=10, label="Test observations")
plt.fill_between(
    x_plot.ravel(),
    y_lower_plot,
    y_upper_plot,
    alpha=0.4,
    label="Predicted 90% interval",
)
plt.xlabel("$x$")
plt.ylabel("$f(x)$")
plt.ylim(-10, 25)
plt.legend(loc="upper left")
plt.title("Prediction with tuned hyper-parameters")
plt.show()

# %%
# The plot looks qualitatively better than for the untuned models, especially
# for the shape of the of lower quantile.
#
# .. _calibration-section:
#
# Calibration of the confidence interval
# --------------------------------------
#
# We can also evaluate the ability of the two extreme quantile estimators at
# producing well-calibrated predictions of the 90%-coverage interval
# (conditional on `X`), meaning that on average 90% of the observations should
# lie within this interval.
#
# To do this we can compute the coverage fraction, i.e. the proportion of
# observations that fall within the prediction intervals:


def coverage_fraction(y, y_low, y_high):
    return np.mean(np.logical_and(y >= y_low, y <= y_high))


coverage_fraction(y_train, search_05p.predict(X_train), search_95p.predict(X_train))

# %%
# On the training set the calibration is very close to the expected coverage
# value of 90%.
coverage_fraction(y_test, search_05p.predict(X_test), search_95p.predict(X_test))

# %%
# On the test set, the estimated interval is too narrow to cover 90% of the test
# points, but it may still hit the right coverage within reasonable statistical
# uncertainty. We can use :func:`scipy.stats.bootstrap` to measure the
# variability of the coverage fraction at prediction time, without retraining
# the models. We use a 95% confidence level for the estimated (bootstrapped)
# interval of coverage; this is not to be confused with the 90% coverage
# stemming from our 5% and 95% quantile predictions:

from scipy.stats import bootstrap

train_coverage_bs = bootstrap(
    (
        y_train,
        search_05p.predict(X_train),
        search_95p.predict(X_train),
    ),
    coverage_fraction,
    paired=True,
    confidence_level=0.95,
    n_resamples=1000,
)
ci = train_coverage_bs.confidence_interval
print(
    f"Training-set coverage lies between {ci.low:.1%} and {ci.high:.1%}, "
    f"based on a 95% bootstrap confidence interval."
)

# %%
# Notice that the interval contains the target value of 90% coverage.

# %%
test_coverage_bs = bootstrap(
    (
        y_test,
        search_05p.predict(X_test),
        search_95p.predict(X_test),
    ),
    coverage_fraction,
    paired=True,
    confidence_level=0.95,
    n_resamples=1000,
)
ci = test_coverage_bs.confidence_interval
print(
    f"Test-set coverage lies between {ci.low:.1%} and {ci.high:.1%}, "
    f"based on a 95% bootstrap confidence interval."
)


# %%
# The quantile estimates from the tuned models are sadly not well-calibrated on
# the test set: the width of the estimated confidence interval is too narrow
# even when taking it's variations into account.
#
# Coverage alone does not tell how useful an interval is: a very wide interval
# trivially covers most observations. We therefore also measure the mean width
# of the interval on the test set, to compare it with random forests below:


def mean_width(y_low, y_high):
    return np.mean(y_high - y_low)


gbr_y_test_lower = search_05p.predict(X_test)
gbr_y_test_upper = search_95p.predict(X_test)
print(
    "Tuned gradient boosting: "
    f"coverage = {coverage_fraction(y_test, gbr_y_test_lower, gbr_y_test_upper):.1%}, "
    f"interval width = {mean_width(gbr_y_test_lower, gbr_y_test_upper):.2f}"
)

# %%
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
rf_y_lower = rf_models["rf q 0.05"].predict(x_plot)
rf_y_upper = rf_models["rf q 0.95"].predict(x_plot)
rf_y_med = rf_models["rf q 0.50"].predict(x_plot)

fig = plt.figure(figsize=(10, 10))
plt.plot(x_plot, f(x_plot), "black", linewidth=3, label=r"$f(x) = x\,\sin(x)$")
plt.plot(X_test, y_test, "b.", markersize=10, label="Test observations")
plt.plot(x_plot, rf_y_med, "tab:orange", linewidth=3, label="Predicted median")
plt.fill_between(
    x_plot.ravel(),
    rf_y_lower,
    rf_y_upper,
    alpha=0.4,
    label="Predicted 90% interval",
)
plt.xlabel("$x$")
plt.ylabel("$f(x)$")
plt.ylim(-10, 25)
plt.legend(loc="upper left")
plt.title("Random forest quantile regression")
plt.show()

# %%
# The overall shape of the prediction interval is similar to the one obtained
# with :class:`~sklearn.ensemble.GradientBoostingRegressor`. We measure its
# coverage and width on the same test set:
rf_y_test_lower = rf_models["rf q 0.05"].predict(X_test)
rf_y_test_upper = rf_models["rf q 0.95"].predict(X_test)
print(
    "Random forest: "
    f"coverage = {coverage_fraction(y_test, rf_y_test_lower, rf_y_test_upper):.1%}, "
    f"interval width = {mean_width(rf_y_test_lower, rf_y_test_upper):.2f}"
)

# %%
# The interval of the random forest is wider than the one of the tuned gradient
# boosting models, but it reaches the target coverage of 90% on the test set
# while the gradient boosting one does not.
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
# We compare three configurations, averaging coverage and interval width
# over 10 random train/test splits to smooth out the noise of evaluating on
# a single test set:
for max_depth, min_samples_leaf in [(1, 40), (None, 40), (None, 5)]:
    coverage = []
    width = []
    for split_seed in range(10):
        X_tr, X_te, y_tr, y_te = train_test_split(X, y, random_state=split_seed)
        rf_lower = RandomForestRegressor(
            criterion="quantile",
            quantile=0.05,
            n_estimators=200,
            max_depth=max_depth,
            min_samples_leaf=min_samples_leaf,
            random_state=0,
        ).fit(X_tr, y_tr)
        rf_upper = RandomForestRegressor(
            criterion="quantile",
            quantile=0.95,
            n_estimators=200,
            max_depth=max_depth,
            min_samples_leaf=min_samples_leaf,
            random_state=0,
        ).fit(X_tr, y_tr)
        lower_pred, upper_pred = rf_lower.predict(X_te), rf_upper.predict(X_te)
        coverage.append(coverage_fraction(y_te, lower_pred, upper_pred))
        width.append(mean_width(lower_pred, upper_pred))

    print(
        f"max_depth={max_depth!s:<4} min_samples_leaf={min_samples_leaf:<2} "
        f"coverage = {np.mean(coverage):>5.1%}  "
        f"interval width = {np.mean(width):>4.2f}"
    )

# %%
# With `min_samples_leaf=40`, both `max_depth=1` and `max_depth=None` land close
# to the target 90% coverage: on this dataset, depth alone has little effect on
# the coverage. Where they do differ is efficiency: shallow trees produce leaves
# that mix together heterogeneous regions of the input space, so their
# (still valid) interval is needlessly wide.
#
# `min_samples_leaf=5` tells a different story: coverage drops to ~69%, well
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
# `min_samples_leaf=40`, i.e. `2 / min(alpha, 1 - alpha)`, is a good compromise
# both theoretically (about 2 samples of each leaf lie beyond the estimated
# quantile) and empirically (it is in the range typically selected by tuning on
# real-world datasets). The best value still depends on the dataset: tune it by
# cross-validation, looking at both the coverage and the width of the interval.
#
# Gradient boosting is less sensitive to the size of the leaves, because each tree
# corrects the errors of the previous ones. The coverage of its intervals on unseen
# data mostly depends on the number of trees: it decreases as trees are added.
