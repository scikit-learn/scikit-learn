"""
=================================================
Advanced Plotting With Accumulated Local Effects
=================================================
The :class:`~sklearn.inspection.AccumulatedLocalEffectsDisplay` object can be used
for plotting without needing to recalculate the accumulated local effects. In this
example, we show how to plot accumulated local effects and how to quickly
customize the plot with the visualization API.

.. note::

    See also :ref:`sphx_glr_auto_examples_inspection_plot_partial_dependence_visualization_api.py`

"""  # noqa: E501

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import matplotlib.pyplot as plt
import pandas as pd

from sklearn.datasets import load_diabetes
from sklearn.inspection import AccumulatedLocalEffectsDisplay
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.tree import DecisionTreeRegressor

# %%
# Train models on the diabetes dataset
# ================================================
#
# First, we train a decision tree and a multi-layer perceptron on the diabetes
# dataset.

diabetes = load_diabetes()
X = pd.DataFrame(diabetes.data, columns=diabetes.feature_names)
y = diabetes.target

tree = DecisionTreeRegressor()
mlp = make_pipeline(
    StandardScaler(),
    MLPRegressor(hidden_layer_sizes=(100, 100), tol=1e-2, max_iter=500, random_state=0),
)
tree.fit(X, y)
mlp.fit(X, y)

# %%
# Plotting accumulated local effects for two features
# ===================================================
#
# We plot accumulated local effects curves for features "age" and "bmi" (body mass
# index) for the decision tree. With two features,
# :func:`~sklearn.inspection.AccumulatedLocalEffectsDisplay.from_estimator` expects
# to plot two curves, so we pass one axes for each.
fig, ax = plt.subplots(ncols=2, figsize=(12, 6))
fig.suptitle("Decision Tree")
tree_disp = AccumulatedLocalEffectsDisplay.from_estimator(
    tree, X, ["age", "bmi"], ax=ax
)

# %%
# The accumulated local effects curves can be plotted for the multi-layer
# perceptron. In this case, `line_kw` is passed to
# :func:`~sklearn.inspection.AccumulatedLocalEffectsDisplay.from_estimator` to
# change the color of the curve.
fig, ax = plt.subplots(ncols=2, figsize=(12, 6))
fig.suptitle("Multi-layer Perceptron")
mlp_disp = AccumulatedLocalEffectsDisplay.from_estimator(
    mlp, X, ["age", "bmi"], ax=ax, line_kw={"color": "red"}
)

# %%
# Plotting accumulated local effects of the two models together
# =============================================================
#
# The `tree_disp` and `mlp_disp`
# :class:`~sklearn.inspection.AccumulatedLocalEffectsDisplay` objects contain all
# the computed information needed to recreate the accumulated local effects curves.
# This means we can easily create additional plots without needing to recompute
# the curves.
#
# One way to plot the curves is to place them in the same figure, with the
# curves of each model on each row. First, we create a figure with two rows of two
# axes. Each row is passed to the
# :func:`~sklearn.inspection.AccumulatedLocalEffectsDisplay.plot` function of
# `tree_disp` and `mlp_disp`. The given axes will be used by the plotting
# function to draw the accumulated local effects. The resulting plot places the
# decision tree accumulated local effects curves in the first row and the
# multi-layer perceptron in the second row.

fig, (ax1, ax2) = plt.subplots(2, 2, figsize=(10, 10))
tree_disp.plot(ax=ax1)
ax1[0].set_title("Decision Tree")
mlp_disp.plot(ax=ax2, line_kw={"color": "red"})
ax2[0].set_title("Multi-layer Perceptron")

# %%
# Another way to compare the curves is to plot them on top of each other. Here,
# we create a figure with one row and two columns. The axes are passed into the
# :func:`~sklearn.inspection.AccumulatedLocalEffectsDisplay.plot` function as a
# list, which will plot the accumulated local effects curves of each model on the
# same axes. The length of the axes list must be equal to the number of plots
# drawn.

# sphinx_gallery_thumbnail_number = 4
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 6))
tree_disp.plot(ax=[ax1, ax2], line_kw={"label": "Decision Tree"})
mlp_disp.plot(
    ax=[ax1, ax2], line_kw={"label": "Multi-layer Perceptron", "color": "red"}
)
ax1.legend()
ax2.legend()

# %%
# `tree_disp.axes_` is a numpy array containing the axes used to draw the
# accumulated local effects plots. This can be passed to `mlp_disp` to have the
# same effect of drawing the plots on top of each other. Furthermore, the
# `mlp_disp.figure_` stores the figure, which allows for resizing the figure
# after calling `plot`. In this case `tree_disp.axes_` has two dimensions, thus
# `plot` will only show the y label and y ticks on the left most plot.

tree_disp.plot(line_kw={"label": "Decision Tree"})
mlp_disp.plot(
    line_kw={"label": "Multi-layer Perceptron", "color": "red"}, ax=tree_disp.axes_
)
tree_disp.figure_.set_size_inches(10, 6)
tree_disp.axes_[0, 0].legend()
tree_disp.axes_[0, 1].legend()
plt.show()

# %%
# Plotting accumulated local effects for one feature
# ==================================================
#
# Here, we plot the accumulated local effects curves for a single feature, "age",
# on the same axes. In this case, `tree_disp.axes_` is passed into the second
# plot function.
tree_disp = AccumulatedLocalEffectsDisplay.from_estimator(tree, X, ["age"])
mlp_disp = AccumulatedLocalEffectsDisplay.from_estimator(
    mlp, X, ["age"], ax=tree_disp.axes_, line_kw={"color": "red"}
)
