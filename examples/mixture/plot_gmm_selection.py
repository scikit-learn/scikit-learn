"""
================================
Gaussian Mixture Model Selection
================================

This example selects the covariance type and number of components of a
Gaussian mixture model (GMM) using the Bayesian Information Criterion
(:ref:`BIC <aic_bic>`) and cross-validated log-likelihood.

"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

# %%
# Data generation
# ---------------
#
# We generate two components (each one containing `n_samples`) by randomly
# sampling the standard normal distribution.
# One component is kept spherical yet shifted and re-scaled. The other one is
# deformed to have a more general covariance matrix.

import numpy as np

n_samples = 500
rng = np.random.default_rng(0)
C = np.array([[0.0, -0.1], [1.7, 0.4]])
component_1 = rng.normal(size=(n_samples, 2)) @ C  # general
component_2 = 0.7 * rng.normal(size=(n_samples, 2)) + np.array([-4, 1])  # spherical

X = np.concatenate([component_1, component_2])

# %%
# We can visualize the different components:

import matplotlib.pyplot as plt

plt.scatter(component_1[:, 0], component_1[:, 1], s=0.8)
plt.scatter(component_2[:, 0], component_2[:, 1], s=0.8)
plt.title("Gaussian Mixture components")
plt.axis("equal")
plt.show()

# %%
# Model selection with BIC
# ------------------------
#
# We vary the number of components from 1 to 6 and the type of covariance
# parameters to use:
#
# - `"full"`: each component has its own general covariance matrix.
# - `"tied"`: all components share the same general covariance matrix.
# - `"diag"`: each component has its own diagonal covariance matrix.
# - `"spherical"`: each component has its own single variance.
#
# BIC balances the log-likelihood on the training data against a penalty
# based on the number of fitted parameters and the number of samples. We fit
# each candidate once on the full dataset and compute its BIC on that same
# dataset. Lower values indicate a better trade-off between fit and complexity.

import pandas as pd

from sklearn.mixture import GaussianMixture
from sklearn.model_selection import ParameterGrid

param_grid = {
    "n_components": range(1, 7),
    "covariance_type": ["spherical", "tied", "diag", "full"],
}

bic_results = []
for params in ParameterGrid(param_grid):
    model = GaussianMixture(**params, random_state=0).fit(X)
    bic_results.append({**params, "BIC": model.bic(X)})

bic_results = pd.DataFrame(bic_results)
bic_results.sort_values("BIC").head()

# %%
# Plot the BIC scores
# -------------------
import seaborn as sns

g = sns.catplot(
    data=bic_results,
    kind="bar",
    x="n_components",
    y="BIC",
    hue="covariance_type",
)
g.set_axis_labels("Number of components", "BIC (lower is better)")
g.legend.set_title("Covariance type")
plt.show()

# %%
# Model selection with cross-validated log-likelihood
# ---------------------------------------------------
#
# As an alternative, we can evaluate how well each candidate assigns
# probability density to unseen samples. By default,
# :class:`~sklearn.model_selection.GridSearchCV` uses
# :meth:`~sklearn.mixture.GaussianMixture.score`, which returns the average
# log-likelihood per sample on each held-out fold. The grid search selects the
# candidate with the highest mean score across folds. We shuffle the splits
# because the samples in `X` are ordered by their generating component.

from sklearn.model_selection import GridSearchCV, KFold

cv = KFold(n_splits=5, shuffle=True, random_state=0)
grid_search = GridSearchCV(GaussianMixture(random_state=0), param_grid, cv=cv)
grid_search.fit(X)

cv_results = pd.DataFrame(grid_search.cv_results_)

# %%
# Plot the cross-validated scores
# -------------------------------

g = sns.relplot(
    data=cv_results,
    kind="line",
    x="param_n_components",
    y="mean_test_score",
    hue="param_covariance_type",
    marker="o",
)
g.set_axis_labels("Number of components", "Mean held-out log-likelihood per sample")
g.legend.set_title("Covariance type")
plt.show()

# %%
# Both methods select a model with two components and full covariance on this
# dataset. BIC requires one fit per candidate, while cross-validation fits each
# candidate once per fold to estimate performance on unseen samples.

# %%
# Plot the best model
# -------------------
#
# The grid search refits the selected model on the full dataset. Its
# `best_estimator_` attribute holds the fitted model used below.
#
# We plot an ellipse to show each Gaussian component of the selected model. For
# such purpose, one needs to find the eigenvalues of the covariance matrices as
# returned by the `covariances_` attribute. The shape of such matrices depends
# on the `covariance_type`:
#
# - `"full"`: (`n_components`, `n_features`, `n_features`)
# - `"tied"`: (`n_features`, `n_features`)
# - `"diag"`: (`n_components`, `n_features`)
# - `"spherical"`: (`n_components`,)

from matplotlib.patches import Ellipse
from scipy import linalg

color_iter = sns.color_palette("tab10", 2)[::-1]
Y_ = grid_search.predict(X)

fig, ax = plt.subplots()

for i, (mean, cov, color) in enumerate(
    zip(
        grid_search.best_estimator_.means_,
        grid_search.best_estimator_.covariances_,
        color_iter,
    )
):
    v, w = linalg.eigh(cov)
    if not np.any(Y_ == i):
        continue
    plt.scatter(X[Y_ == i, 0], X[Y_ == i, 1], 0.8, color=color)

    angle = np.arctan2(w[0][1], w[0][0])
    angle = 180.0 * angle / np.pi  # convert to degrees
    v = 2.0 * np.sqrt(2.0) * np.sqrt(v)
    ellipse = Ellipse(mean, v[0], v[1], angle=180.0 + angle, color=color)
    ellipse.set_clip_box(fig.bbox)
    ellipse.set_alpha(0.5)
    ax.add_artist(ellipse)

plt.title(
    f"Selected GMM: {grid_search.best_params_['covariance_type']} model, "
    f"{grid_search.best_params_['n_components']} components"
)
plt.axis("equal")
plt.show()
