# ruff: noqa: CPY001
"""
========================================
Release Highlights for scikit-learn 1.10
========================================

.. currentmodule:: sklearn

We are pleased to announce the release of scikit-learn 1.10! Many bug fixes
and improvements were added, as well as some new key features. Below we
detail the highlights of this release. **For an exhaustive list of
all the changes**, please refer to the :ref:`release notes <release_notes_1_10>`.

To install the latest version (with pip)::

    pip install --upgrade scikit-learn

or with conda::

    conda install -c conda-forge scikit-learn

"""

# %%
# Native categorical support in decision trees and random forests
# ----------------------------------------------------------------
# Decision trees, random forests and their extra-trees variants now handle categorical
# features natively, like :class:`~ensemble.HistGradientBoostingClassifier` already
# does. The new `categorical_features` parameter is available in
# :class:`~tree.DecisionTreeClassifier`, :class:`~tree.ExtraTreeClassifier`,
# :class:`~ensemble.RandomForestClassifier`, :class:`~ensemble.ExtraTreesClassifier`
# and their regressor counterparts.
#
# No encoder is needed: with `categorical_features="from_dtype"`, the categorical
# columns of a pandas or polars dataframe are detected automatically, even if they
# contain strings. A split can then send any group of categories to each child,
# instead of being limited to a threshold on an arbitrary ordering of the categories,
# such as ordinal codes.
#
# In the toy example below, the target is 1 for three of six colors. A single native
# categorical split separates them perfectly. On ordinal codes, one split is not
# enough: here the tree needs three.
import numpy as np
import pandas as pd

from sklearn.tree import DecisionTreeClassifier

rng = np.random.default_rng(0)
colors = ["red", "green", "blue", "yellow", "purple", "orange"]
X = pd.DataFrame({"color": pd.Categorical(rng.choice(colors, size=1_000))})
y = X["color"].isin(["red", "blue", "purple"]).astype(int)
X_codes = X["color"].cat.codes.to_frame()

native = DecisionTreeClassifier(max_depth=1, categorical_features="from_dtype")
print(f"One native categorical split: accuracy {native.fit(X, y).score(X, y):.2f}")

ordinal = DecisionTreeClassifier(max_depth=1).fit(X_codes, y)
print(f"One split on ordinal codes:   accuracy {ordinal.score(X_codes, y):.2f}")

ordinal_deep = DecisionTreeClassifier().fit(X_codes, y)
n_splits = ordinal_deep.get_n_leaves() - 1
print(f"Splits needed on ordinal codes for accuracy 1.00: {n_splits}")

# %%
# Some limitations apply, for instance on the number of categories and the type of
# target. See the `categorical_features` parameter of
# :class:`~tree.DecisionTreeClassifier` and :class:`~ensemble.RandomForestClassifier`
# for details.

# %%
# Lasso and Elastic-Net penalties for GLMs, with automatic solver selection
# -------------------------------------------------------------------------
# The generalized linear models :class:`~linear_model.PoissonRegressor`,
# :class:`~linear_model.GammaRegressor` and :class:`~linear_model.TweedieRegressor`
# can now fit :math:`\ell_1` (Lasso) and Elastic-Net penalties with the new `l1_ratio`
# parameter. This brings feature selection to models for counts and for positive,
# skewed targets. A multinomial :class:`~linear_model.LogisticRegression` with an
# :math:`\ell_1` or Elastic-Net penalty no longer requires the `"saga"` solver.
#
# You do not need to choose a solver: the new default `solver="auto"` selects one that
# works with the chosen `l1_ratio` and stores it in the new `solver_` attribute. With
# the default `l1_ratio=0`, it still selects `"lbfgs"`, so existing models do not
# change. The selection rule may change in future versions without deprecation.
#
# This is made possible by two new solvers, `"newton-cd"` and `"newton-cd-gram"`; see
# :ref:`logistic_regression_solvers` for when to choose one yourself.
#
# In the example below, only `l1_ratio` is set. The :math:`\ell_1` penalty sets the
# coefficients of the features that do not influence the target to exactly zero, for
# a Poisson regression on counts and for a logistic regression on whether the count
# is positive.
import numpy as np

from sklearn.linear_model import LogisticRegression, PoissonRegressor

rng = np.random.default_rng(0)
n_samples, n_features = 500, 20
X = rng.normal(size=(n_samples, n_features))
true_coef = np.zeros(n_features)
true_coef[:3] = [0.5, -0.4, 0.3]
y = rng.poisson(np.exp(X @ true_coef))

glm = PoissonRegressor(alpha=0.1, l1_ratio=1.0).fit(X, y)
print(f"PoissonRegressor selected solver: {glm.solver_}")
print(f"Non-zero coefficients: {np.flatnonzero(glm.coef_)}")

clf = LogisticRegression(alpha=30, l1_ratio=1.0).fit(X, y > 0)
print(f"LogisticRegression selected solver: {clf.solver_}")
print(f"Non-zero coefficients: {np.flatnonzero(clf.coef_)}")

# %%
# Penalty strength `alpha` instead of `C` in logistic regression
# --------------------------------------------------------------
# The penalty strength of :class:`~linear_model.LogisticRegression` is now set with
# `alpha = 1 / C`. This is the same convention as in :class:`~linear_model.Ridge`,
# :class:`~linear_model.Lasso` and almost all other penalized linear models: the
# larger `alpha`, the stronger the penalty. The default `alpha=1.0` gives the same
# model as the previous default `C=1.0`.
#
# .. code-block:: python
#
#    # Before
#    LogisticRegression(C=10)
#    # Now
#    LogisticRegression(alpha=0.1)
#
# In :class:`~linear_model.LogisticRegressionCV`, `Cs` is replaced by `alphas`, and
# the fitted attributes `C_` and `Cs_` by `alpha_` and `alphas_`. An integer keeps its
# meaning, the number of values in the grid, but an explicit grid must be inverted:
# `Cs=[0.1, 1, 10]` becomes `alphas=[10, 1, 0.1]`.
#
# `C` and `Cs` are deprecated and will be removed in 1.14.

# %%
# Easier metadata routing through auto-requests
# ---------------------------------------------
# Metadata routing no longer needs boilerplate. Once it is enabled, scikit-learn
# estimators and scorers auto-request `sample_weight`, and estimators that use a
# validation set also auto-request `X_val`, `y_val` and `sample_weight_val`. Calls to
# `set_fit_request` or `set_score_request` are only needed to opt out or for other
# metadata. Metadata routing itself is still experimental and off by default.
#
# In the example below, 30% of the labels are flipped and those samples get zero
# weight. A single `sample_weight` argument reaches the scaler, the classifier and the
# scorer, so the corrupted samples are ignored everywhere. In particular, the second
# cross-validation score below is computed only on the samples with correct labels,
# while the first one also counts the flipped labels. Without metadata routing, the
# weighted call fails because a :class:`~pipeline.Pipeline` does not know which step
# should receive the weights.
import numpy as np

from sklearn import config_context
from sklearn.datasets import make_classification
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

X, y = make_classification(n_samples=500, random_state=0)
flipped = np.random.default_rng(0).random(len(y)) < 0.3
y_noisy = np.where(flipped, 1 - y, y)
sample_weight = np.where(flipped, 0.0, 1.0)

pipe = make_pipeline(StandardScaler(), LogisticRegression())
search = GridSearchCV(pipe, param_grid={"logisticregression__alpha": [0.1, 1, 10]})

with config_context(enable_metadata_routing=True):
    search.fit(X, y_noisy)
    print(f"CV accuracy, all samples:                 {search.best_score_:.2f}")
    search.fit(X, y_noisy, sample_weight=sample_weight)
    print(f"CV accuracy, zero-weight samples ignored: {search.best_score_:.2f}")

# %%
# An explicit `set_{method}_request` still takes precedence over the auto-requests:
# `set_fit_request(sample_weight=False)` opts out of receiving `sample_weight`.
# `set_config(enable_metadata_auto_requests=False)` restores the previous behaviour,
# where passing metadata that was not explicitly requested raises an
# `UnsetMetadataPassedError`.
#
# A validation set for the early stopping of
# :class:`~ensemble.HistGradientBoostingClassifier` and
# :class:`~ensemble.HistGradientBoostingRegressor` travels the same way: pass `X_val`
# and `y_val` to `fit`. Inside a :class:`~pipeline.Pipeline`, `X_val` is now
# transformed by the preceding steps by default (`transform_input=("X_val",)`). See
# :ref:`sphx_glr_auto_examples_compose_plot_metadata_routing_validation_set.py`.
#
# For more details, see :ref:`auto-requested metadata
# <metadata_routing_auto_request_user>`. Third-party estimators do not auto-request
# metadata unless they implement it; see :ref:`metadata_routing_auto_request`.

# %%
# Performance update
# ------------------
# Many estimators are faster in this release, without any change in user code. Some
# improvements speed up a single core, which helps most when many models are fitted
# in parallel, for example in a hyperparameter search with `n_jobs=-1`. Others let a
# single fit benefit more from all the cores of the machine.
#
# :class:`~ensemble.HistGradientBoostingClassifier` and
# :class:`~ensemble.HistGradientBoostingRegressor` bin features and build histograms
# much more efficiently and optimize their internal use of threading based on the
# shape of the data. On machines with many CPU cores, fits can be up to 20 times
# faster on datasets with many rows but a small number of features. Single-threaded
# fits are also faster, by 10 to 50% depending on the dataset and the parameters.
#
# Other notable speed-ups:
#
# - The k-means++ initialization of :class:`~cluster.KMeans` and
#   :class:`~cluster.MiniBatchKMeans` now runs in parallel: a `KMeans` fit is up to
#   5 times faster on many threads.
# - Queries on :class:`~neighbors.KDTree` and :class:`~neighbors.BallTree` now scale
#   with the number of threads: a :class:`~neighbors.KNeighborsClassifier` prediction
#   is up to 20 times faster on many threads.
# - :class:`~preprocessing.OneHotEncoder`, :class:`~preprocessing.OrdinalEncoder` and
#   :class:`~preprocessing.TargetEncoder` are up to 2 times faster on integer
#   categories, and up to 4 times faster on strings with `min_frequency`.
# - With :ref:`array API support <array_api>` enabled, :class:`~linear_model.Ridge`
#   now uses its `"cholesky"` solver on GPU arrays: fitting with PyTorch on a GPU is
#   up to 12 times faster than with NumPy on the CPU.
# - :class:`~linear_model.ElasticNetCV` and :class:`~linear_model.LassoCV` are up to
#   4 times faster on sparse data.
# - :class:`~isotonic.IsotonicRegression` is up to 3 times faster to fit.
#
# See the "Efficiency" entries of the :ref:`release notes <release_notes_1_10>` for
# the full list.
