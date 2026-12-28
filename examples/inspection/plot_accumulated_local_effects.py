"""
================================
Accumulated Local Effects Plots
================================

Accumulated local effects (ALE) plots [1]_ show how a feature influences the
predictions of a model on average, like partial dependence plots. Partial
dependence sets the feature of every sample to each value of a grid, which creates
unrealistic samples when the feature is correlated with other features. ALE plots
only move each sample within a small interval around its observed value, so the
model is evaluated close to the data [2]_.

Due to the limits of human perception, the number of features of interest is
small: one feature, or a pair of features to show their interaction.

This example shows how to obtain ALE plots from a
:class:`~sklearn.neural_network.MLPRegressor` and a
:class:`~sklearn.ensemble.HistGradientBoostingRegressor` trained on the
bike sharing dataset, and compares them with partial dependence plots. It mirrors
:ref:`sphx_glr_auto_examples_inspection_plot_partial_dependence.py`.

.. [1] D. W. Apley and J. Zhu, "Visualizing the effects of predictor variables
       in black box supervised learning models", Journal of the Royal
       Statistical Society Series B, 82(4), 1059-1086, 2020.
       :doi:`10.1111/rssb.12377`

.. [2] `Molnar, Christoph. "Interpretable machine learning.
       A Guide for Making Black Box Models Explainable", 3rd edition,
       2025. <https://christophm.github.io/interpretable-ml-book/ale.html>`_
"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

# %%
# Bike sharing dataset preprocessing
# ----------------------------------
#
# We will use the bike sharing dataset. The goal is to predict the number of bike
# rentals using weather and season data as well as the datetime information.
from sklearn.datasets import fetch_openml

bikes = fetch_openml("Bike_Sharing_Demand", version=2, as_frame=True)
# Make an explicit copy to avoid "SettingWithCopyWarning" from pandas
X, y = bikes.data.copy(), bikes.target

# We use only a subset of the data to speed up the example.
X = X.iloc[::5, :]
y = y[::5]

# %%
# The feature `"weather"` has a particularity: the category `"heavy_rain"` is a rare
# category.
X["weather"].value_counts()

# %%
# Because of this rare category, we collapse it into `"rain"`.
X["weather"] = (
    X["weather"]
    .astype(object)
    .replace(to_replace="heavy_rain", value="rain")
    .astype("category")
)

# %%
# We now have a closer look at the `"year"` feature:
X["year"].value_counts()

# %%
# We see that we have data from two years. We use the first year to train the
# model and the second year to test the model.
mask_training = X["year"] == 0.0
X = X.drop(columns=["year"])
X_train, y_train = X[mask_training], y[mask_training]
X_test, y_test = X[~mask_training], y[~mask_training]

# %%
# We can check the dataset information to see that we have heterogeneous data types. We
# have to preprocess the different columns accordingly.
X_train.info()

# %%
# From the previous information, we will consider the `category` columns as nominal
# categorical features. In addition, we will consider the date and time information as
# categorical features as well.
#
# We manually define the columns containing numerical and categorical
# features.
numerical_features = [
    "temp",
    "feel_temp",
    "humidity",
    "windspeed",
]
categorical_features = X_train.columns.drop(numerical_features)

# %%
# Before we go into the details regarding the preprocessing of the different machine
# learning pipelines, we will try to get some additional intuition regarding the dataset
# that will be helpful to understand the model's statistical performance and results of
# the accumulated local effects analysis.
#
# We plot the average number of bike rentals by grouping the data by season and
# by year.
from itertools import product

import matplotlib.pyplot as plt
import numpy as np

days = ("Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat")
hours = tuple(range(24))
xticklabels = [f"{day}\n{hour}:00" for day, hour in product(days, hours)]
xtick_start, xtick_period = 6, 12

fig, axs = plt.subplots(nrows=2, figsize=(8, 6), sharey=True, sharex=True)
average_bike_rentals = bikes.frame.groupby(
    ["year", "season", "weekday", "hour"], observed=True
).mean(numeric_only=True)["count"]
for ax, (idx, df) in zip(axs, average_bike_rentals.groupby("year")):
    df.groupby("season", observed=True).plot(ax=ax, legend=True)

    # decorate the plot
    ax.set_xticks(
        np.linspace(
            start=xtick_start,
            stop=len(xticklabels),
            num=len(xticklabels) // xtick_period,
        )
    )
    ax.set_xticklabels(xticklabels[xtick_start::xtick_period])
    ax.set_xlabel("")
    ax.set_ylabel("Average number of bike rentals")
    ax.set_title(
        f"Bike rental for {'2010 (train set)' if idx == 0.0 else '2011 (test set)'}"
    )
    ax.set_ylim(0, 1_000)
    ax.set_xlim(0, len(xticklabels))
    ax.legend(loc=2)

# %%
# The first striking difference between the train and test set is that the number of
# bike rentals is higher in the test set. For this reason, it will not be surprising to
# get a machine learning model that underestimates the number of bike rentals. We
# also observe that the number of bike rentals is lower during the spring season. In
# addition, we see that during working days, there is a specific pattern around 6-7
# am and 5-6 pm with some peaks of bike rentals. We can keep in mind these different
# insights and use them to understand the accumulated local effects plots.
#
# Preprocessor for machine-learning models
# ----------------------------------------
#
# Since we later use two different models, a
# :class:`~sklearn.neural_network.MLPRegressor` and a
# :class:`~sklearn.ensemble.HistGradientBoostingRegressor`, we create two different
# preprocessors, specific for each model.
#
# Preprocessor for the neural network model
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# We will use a :class:`~sklearn.preprocessing.QuantileTransformer` to scale the
# numerical features and encode the categorical features with a
# :class:`~sklearn.preprocessing.OneHotEncoder`.
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, QuantileTransformer

mlp_preprocessor = ColumnTransformer(
    transformers=[
        ("num", QuantileTransformer(n_quantiles=100), numerical_features),
        ("cat", OneHotEncoder(handle_unknown="ignore"), categorical_features),
    ]
)
mlp_preprocessor

# %%
# Preprocessor for the gradient boosting model
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# For the gradient boosting model, we leave the numerical features as-is and only
# encode the categorical features using a
# :class:`~sklearn.preprocessing.OrdinalEncoder`.
from sklearn.preprocessing import OrdinalEncoder

hgbdt_preprocessor = ColumnTransformer(
    transformers=[
        ("cat", OrdinalEncoder(), categorical_features),
        ("num", "passthrough", numerical_features),
    ],
    sparse_threshold=1,
    verbose_feature_names_out=False,
).set_output(transform="pandas")
hgbdt_preprocessor

# %%
# 1-way accumulated local effects with different models
# -----------------------------------------------------
#
# In this section, we will compute 1-way accumulated local effects with two different
# machine-learning models: (i) a multi-layer perceptron and (ii) a
# gradient-boosting model. With these two models, we illustrate how to compute and
# interpret accumulated local effects for both numerical and categorical features.
#
# Multi-layer perceptron
# ~~~~~~~~~~~~~~~~~~~~~~
#
# Let's fit a :class:`~sklearn.neural_network.MLPRegressor` and compute
# single-variable accumulated local effects plots.
from time import time

from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline

print("Training MLPRegressor...")
tic = time()
mlp_model = make_pipeline(
    mlp_preprocessor,
    MLPRegressor(
        hidden_layer_sizes=(30, 15),
        learning_rate_init=0.01,
        early_stopping=True,
        random_state=0,
    ),
)
mlp_model.fit(X_train, y_train)
print(f"done in {time() - tic:.3f}s")
print(f"Test R2 score: {mlp_model.score(X_test, y_test):.2f}")

# %%
# We configured a pipeline using the preprocessor that we created specifically for the
# neural network and tuned the neural network size and learning rate to get a reasonable
# compromise between training time and predictive performance on a test set.
#
# Importantly, this tabular dataset has very different dynamic ranges for its
# features. Neural networks tend to be very sensitive to features with varying
# scales and forgetting to preprocess the numeric feature would lead to a very
# poor model.
#
# It would be possible to get even higher predictive performance with a larger
# neural network but the training would also be significantly more expensive.
#
# Note that it is important to check that the model is accurate enough on a
# test set before plotting the accumulated local effects since there would be little
# use in explaining the impact of a given feature on the prediction function of
# a model with poor predictive performance. In this regard, our MLP model works
# reasonably well.
#
# We will plot the accumulated local effects. The features of interest include
# numerical features, shown as lines, and categorical features, shown as bars.
import matplotlib.pyplot as plt

from sklearn.inspection import AccumulatedLocalEffectsDisplay

common_params = {
    "n_jobs": 2,
    "grid_resolution": 20,
}

print("Computing accumulated local effects plots...")
features_info = {
    # features of interest
    "features": ["temp", "humidity", "windspeed", "season", "weather", "hour"],
    # information regarding categorical features
    "categorical_features": categorical_features,
}
tic = time()
_, ax = plt.subplots(ncols=3, nrows=2, figsize=(9, 8), constrained_layout=True)
display = AccumulatedLocalEffectsDisplay.from_estimator(
    mlp_model,
    X_train,
    **features_info,
    ax=ax,
    **common_params,
)
print(f"done in {time() - tic:.3f}s")
_ = display.figure_.suptitle(
    (
        "Accumulated local effects on the number of bike rentals\n"
        "for the bike rental dataset with an MLPRegressor"
    ),
    fontsize=16,
)

# %%
# Gradient boosting
# ~~~~~~~~~~~~~~~~~
#
# Let's now fit a :class:`~sklearn.ensemble.HistGradientBoostingRegressor` and
# compute the accumulated local effects on the same features. We also use the
# specific preprocessor we created for this model.
from sklearn.ensemble import HistGradientBoostingRegressor

print("Training HistGradientBoostingRegressor...")
tic = time()
hgbdt_model = make_pipeline(
    hgbdt_preprocessor,
    HistGradientBoostingRegressor(
        categorical_features=categorical_features,
        random_state=0,
        max_iter=50,
    ),
)
hgbdt_model.fit(X_train, y_train)
print(f"done in {time() - tic:.3f}s")
print(f"Test R2 score: {hgbdt_model.score(X_test, y_test):.2f}")

# %%
# Here, we used the default hyperparameters for the gradient boosting model
# without any preprocessing as tree-based models are naturally robust to
# monotonic transformations of numerical features.
#
# Note that on this tabular dataset, Gradient Boosting Machines are both
# significantly faster to train and more accurate than neural networks. It is
# also significantly cheaper to tune their hyperparameters (the defaults tend
# to work well while this is not often the case for neural networks).
#
# We will plot the accumulated local effects for some of the numerical and categorical
# features.
print("Computing accumulated local effects plots...")
tic = time()
_, ax = plt.subplots(ncols=3, nrows=2, figsize=(9, 8), constrained_layout=True)
display = AccumulatedLocalEffectsDisplay.from_estimator(
    hgbdt_model,
    X_train,
    **features_info,
    ax=ax,
    **common_params,
)
print(f"done in {time() - tic:.3f}s")
_ = display.figure_.suptitle(
    (
        "Accumulated local effects on the number of bike rentals\n"
        "for the bike rental dataset with a gradient boosting"
    ),
    fontsize=16,
)

# %%
# Analysis of the plots
# ~~~~~~~~~~~~~~~~~~~~~
#
# All the plots of a figure share the same y-axis scale, so the effects of the
# different features can be compared directly. The small ticks at the bottom of the
# numerical features mark the interval bounds, which are quantiles of the data.
#
# We will first look at the numerical features. For both models, the number of bike
# rentals increases with the temperature, and decreases when the humidity and the
# wind speed increase. We also observe that
# :class:`~sklearn.neural_network.MLPRegressor` has much smoother effects than
# :class:`~sklearn.ensemble.HistGradientBoostingRegressor`.
#
# Now, we will look at the categorical features. We observe that the spring season
# is the lowest bar for the season feature. With the weather feature, the rain
# category is the lowest bar. Regarding the hour feature, we see two peaks around
# 8 am and 5-6 pm. These findings are in line with the observations we made earlier
# on the dataset.
#
# Note that the effects of a categorical feature are accumulated in the order of its
# categories, which is arbitrary for nominal features such as the weather.
#
# Discrete features
# ~~~~~~~~~~~~~~~~~
#
# The hour, the day of the week and the month take a few integer values with a
# meaningful order. Since they are declared in `categorical_features`, the local
# effects are computed between consecutive values instead of between the bounds of
# intervals, and the accumulated local effects are shown as bars.
print("Computing accumulated local effects plots...")
tic = time()
_, ax = plt.subplots(ncols=3, figsize=(10, 4), constrained_layout=True)
display = AccumulatedLocalEffectsDisplay.from_estimator(
    hgbdt_model,
    X_train,
    ["hour", "weekday", "month"],
    categorical_features=categorical_features,
    ax=ax,
    **common_params,
)
print(f"done in {time() - tic:.3f}s")
_ = display.figure_.suptitle(
    "Accumulated local effects of discrete features using gradient boosting",
    fontsize=16,
)

# %%
# The number of bike rentals peaks at 8 am and at 5-6 pm, is higher from May to
# October than during the rest of the year, and barely changes with the day of the
# week.
#
# .. _ale-vs-pdp:
#
# ALE vs. PDP
# ~~~~~~~~~~~
#
# The temperature and the "feels like" temperature are strongly correlated: on a
# given day, they are close to each other.
print(f"Correlation: {X_train['temp'].corr(X_train['feel_temp']):.2f}")

# %%
# To compute the partial dependence of the temperature, every sample is set to every
# temperature of the grid, while keeping its "feels like" temperature. This creates
# many samples that never occur, such as a temperature of 35 degrees that feels like
# 5 degrees. The accumulated local effects only move each sample to the bounds of a
# small interval around its own temperature, so the model is evaluated close to the
# data. Let's compare both plots for the gradient boosting model.
from sklearn.inspection import PartialDependenceDisplay

print("Computing partial dependence and accumulated local effects...")
tic = time()
_, (ax_pdp, ax_ale) = plt.subplots(ncols=2, figsize=(8, 4), constrained_layout=True)
PartialDependenceDisplay.from_estimator(
    hgbdt_model, X_train, ["temp"], ax=ax_pdp, grid_resolution=20
)
AccumulatedLocalEffectsDisplay.from_estimator(
    hgbdt_model, X_train, ["temp"], ax=[ax_ale], **common_params
)
print(f"done in {time() - tic:.3f}s")
ax_pdp.set_title("Partial dependence")
ax_ale.set_title("Accumulated local effects")
_ = ax_pdp.figure.suptitle("Effect of the temperature", fontsize=16)

# %%
# The partial dependence is centered on the average prediction while the
# accumulated local effects are centered on zero, so only the shapes of the curves
# should be compared. By default, the grid of the partial dependence also stops at
# the 5th and 95th percentiles of the temperature, while the accumulated local
# effects cover its whole range.
#
# Both curves agree that the number of rentals increases sharply around 18 degrees
# Celsius. Above 30 degrees, the accumulated local effects decrease, which the
# partial dependence does not show: it averages predictions made with unrealistic
# combinations of a high temperature and a low "feels like" temperature, while the
# accumulated local effects only use hot days that also feel hot.
#
# We will now train a gradient boosting model constrained to not use any interaction
# between features using the parameter `interaction_cst`. We will use it in the
# next section.
from sklearn.base import clone

interaction_cst = [[i] for i in range(X_train.shape[1])]
hgbdt_model_without_interactions = (
    clone(hgbdt_model)
    .set_params(histgradientboostingregressor__interaction_cst=interaction_cst)
    .fit(X_train, y_train)
)
print(f"Test R2 score: {hgbdt_model_without_interactions.score(X_test, y_test):.2f}")

# %%
# 2D interaction plots
# --------------------
#
# Accumulated local effects with two features of interest enable us to visualize
# their interaction. Unlike two-way partial dependence, the two-way accumulated
# local effects only show the interaction: the effect of each feature on its own
# is removed. We show them as a heatmap with
# :meth:`~sklearn.inspection.AccumulatedLocalEffectsDisplay.from_estimator`. The
# cells of the grid without samples are left blank, since there is no data to
# estimate the effects there.
print("Computing accumulated local effects plots...")
features_info = {
    "features": ["temp", "humidity", ("temp", "humidity")],
}
_, ax = plt.subplots(ncols=3, figsize=(10, 4), constrained_layout=True)
tic = time()
display = AccumulatedLocalEffectsDisplay.from_estimator(
    hgbdt_model,
    X_train,
    **features_info,
    ax=ax,
    **common_params,
)
print(f"done in {time() - tic:.3f}s")
_ = display.figure_.suptitle(
    "1-way vs 2-way of numerical ALE using gradient boosting", fontsize=16
)
vmin, vmax = display.heatmaps_[0, 2].get_clim()

# %%
# The two-way accumulated local effects show how the effect of the humidity on the
# number of bike rentals changes with the temperature, beyond what each feature
# explains on its own.
#
# We now contrast those results with the same plots computed for the model
# constrained to learn a prediction function that does not depend on feature
# interactions. We use the same color range for the heatmap as above, so that both
# can be compared.
print("Computing accumulated local effects plots...")
_, ax = plt.subplots(ncols=3, figsize=(10, 4), constrained_layout=True)
tic = time()
display = AccumulatedLocalEffectsDisplay.from_estimator(
    hgbdt_model_without_interactions,
    X_train,
    **features_info,
    ax=ax,
    heatmap_kw={"vmin": vmin, "vmax": vmax},
    **common_params,
)
print(f"done in {time() - tic:.3f}s")
_ = display.figure_.suptitle(
    "1-way vs 2-way of numerical ALE using gradient boosting", fontsize=16
)

# %%
# Since this model cannot learn interactions, its two-way accumulated local effects
# are zero everywhere: the effects of the temperature and the humidity on the
# predictions simply add up.
#
# The 1D accumulated local effects of this model show local spikes for each feature
# individually, in particular for the humidity. Those spikes might be reflecting a
# degraded behavior of the model that attempts to compensate for the forbidden
# interactions by overfitting particular training points. Note that the predictive
# performance of this model as measured on the test set is significantly worse than
# that of the original, unconstrained model.
#
# 3D representation
# ~~~~~~~~~~~~~~~~~
#
# Let's make the same accumulated local effects plot for the 2 features
# interaction, this time in 3 dimensions.

import numpy as np

from sklearn.inspection import accumulated_local_effects

fig = plt.figure(figsize=(5.5, 5))

features = ("temp", "humidity")
ale = accumulated_local_effects(
    hgbdt_model, X_train, features=list(features), grid_resolution=10
)
XX, YY = np.meshgrid(ale["grid_values"][0], ale["grid_values"][1])
Z = ale.effects[0].T
ax = fig.add_subplot(projection="3d")
fig.add_axes(ax)

surf = ax.plot_surface(XX, YY, Z, rstride=1, cstride=1, cmap=plt.cm.BuPu, edgecolor="k")
ax.set_xlabel(features[0])
ax.set_ylabel(features[1])
fig.suptitle(
    "ALE of number of bike rentals on\nthe temperature and humidity GBDT model",
    fontsize=16,
)
# pretty init view
ax.view_init(elev=22, azim=122)
clb = plt.colorbar(surf, pad=0.08, shrink=0.6, aspect=10)
clb.ax.set_title("Accumulated\nlocal effect")
plt.show()
