.. _accumulated_local_effects:

===============================
Accumulated Local Effects Plots
===============================

.. currentmodule:: sklearn.inspection

Accumulated local effects (ALE) plots [AZ2020]_ can be used to visualize and
analyze interaction between the target response  [1]_ and a set of input
features of interest.

ALE plots are an alternative to :ref:`partial dependence <partial_dependence>` plots
(PDP) that aim to prevent the generation of unrealistic samples when features
are correlated [Mol2025]_.

ALE plots were developed for continuous features. While practical implementation
allows their use with categorical and discrete features, their interpretation has
limitations.

Accumulated local effects Plots
===============================

Accumulated local effects (ALE) plots show how the target response changes, on
average, as an input feature of interest changes. The model predictions are
compared at nearby values of the feature, using only samples whose feature
values fall between those values. This keeps the model evaluations close to the
data. The local changes are then accumulated over the range of the feature.

Due to the limits of human perception, the size of the set of input features of
interest must be small (usually, one or two) thus the input features of interest
are usually chosen among the most important features.

The figure below shows two one-way and one two-way ALE plots for the bike sharing
dataset, with a :class:`~sklearn.ensemble.HistGradientBoostingRegressor`:

.. figure:: ../auto_examples/inspection/images/sphx_glr_plot_accumulated_local_effects_006.png
   :target: ../auto_examples/inspection/plot_accumulated_local_effects.html
   :align: center
   :scale: 70

One-way ALE plots tell us about the effect of a single feature on the target
response. The left plot in the above figure shows the effect of the temperature on
the number of bike rentals: the number of rentals increases with the temperature up
to about 28 degrees Celsius, and decreases above that. Similarly, the middle plot
shows that the number of rentals decreases when the humidity is higher than about
0.45. The small ticks at the bottom of each plot mark the bounds of the intervals
in which the feature is split (see :ref:`ale_computation`). All one-way plots share
the same y-axis scale, so that the effects of the different features can be
compared.

ALE plots with two input features of interest show only the interaction between the
two features: the effect that the features have together, beyond the effect that each
feature has on its own. Positive values mean that the combination of the two feature
values increases the prediction more than their one-way effects suggest, and
negative values mean that it decreases the prediction more. If the two features do
not interact, the two-way ALE is zero everywhere, even when each feature has a strong
one-way effect. To read the total effect of the two features, keep their one-way ALE
plots in mind. In the above figure, the number of bike rentals is higher than the
one-way effects of the temperature and the humidity suggest on days above 26 degrees
Celsius with a humidity between 0.4 and 0.65 (yellow cells), and lower on days
between 20 and 25 degrees with a humidity above 0.85 (purple cells). Each cell is
estimated with the samples that fall into it, so cells with few samples give less
reliable estimates.

Some cells of the two-way plot are white. These cells contain no samples: for
example, there are no days that are both very hot and very humid. There is no data
to estimate the effects in these cells, so they are left blank instead of showing
values that the model would extrapolate. This is important because evaluating the
model where there is no data is precisely what ALE plots aim to avoid, and because
it shows which combinations of the two features exist in the data. The cells
without samples are those with a `bin_sizes` of 0 in the output of
:func:`accumulated_local_effects`.

The :mod:`sklearn.inspection` module provides a convenience function
:func:`~AccumulatedLocalEffectsDisplay.from_estimator` to create one-way and two-way
ALE plots. In the below example we show how to create a grid of ALE plots: two
one-way ALE plots for the features ``0`` and ``1`` and a two-way ALE plot between
the two features:

.. plot::
   :align: center

    >>> import matplotlib.pyplot as plt
    >>> from sklearn.datasets import make_hastie_10_2
    >>> from sklearn.ensemble import GradientBoostingClassifier
    >>> from sklearn.inspection import AccumulatedLocalEffectsDisplay
    >>> X, y = make_hastie_10_2(random_state=0)
    >>> clf = GradientBoostingClassifier(n_estimators=100, learning_rate=1.0,
    ...     max_depth=1, random_state=0).fit(X, y)
    >>> features = [0, 1, (0, 1)]
    >>> _, ax = plt.subplots(ncols=3, figsize=(12, 4), constrained_layout=True)
    >>> AccumulatedLocalEffectsDisplay.from_estimator(
    ...     clf, X, features, grid_resolution=20, ax=ax)
    <...>
    >>> plt.show()

You can access the newly created figure and Axes objects using the `figure_` and
`axes_` attributes of the display.

Discrete and categorical features, which you specify with the parameter
`categorical_features`, are shown as bar plots. Read the sections on
:ref:`discrete <ale_discrete_features>` and
:ref:`categorical <ale_categorical_features>` features before interpreting them.

.. dropdown:: ALE plots for multi-class classification

    For multi-class classification, you need to set the class label for which
    the ALE plots should be created via the ``target`` argument::

        >>> from sklearn.datasets import load_iris
        >>> iris = load_iris()
        >>> mc_clf = GradientBoostingClassifier(n_estimators=10,
        ...     max_depth=1).fit(iris.data, iris.target)
        >>> features = [3, 2, (3, 2)]
        >>> AccumulatedLocalEffectsDisplay.from_estimator(
        ...     mc_clf, iris.data, features, target=0)
        <...>

    The same parameter ``target`` is used to specify the target in multi-output
    regression settings.

If you need the raw values of the accumulated local effects rather than the plots,
you can use the :func:`sklearn.inspection.accumulated_local_effects` function::

    >>> from sklearn.inspection import accumulated_local_effects

    >>> results = accumulated_local_effects(clf, X, [0])
    >>> results["effects"]
    array([[ 0.502...,  0.384..., ...
    >>> results["grid_values"]
    [array([-4.659..., -2.323..., ...

The ``grid_values`` field gives the values of the feature at which the effects are
computed. They also correspond to the x-axis of the plots.

Mathematical Definition
=======================

Let :math:`X_S` be the input feature of interest (i.e. the `features` parameter)
and let :math:`X_C` be its complement. The accumulated local effect of the response
:math:`f` at a point :math:`x_S` is defined as [AZ2020]_:

.. math::

    f_{S,ALE}(x_S) \overset{def}{=} \int_{z_0}^{x_S}
    \mathbb{E}\left[ \frac{\partial f(X_S, X_C)}{\partial X_S}
    \,\middle|\, X_S = z \right] dz - \text{constant},

where :math:`f(x_S, x_C)` is the response function (:term:`predict`,
:term:`predict_proba` or :term:`decision_function`), :math:`z_0` is the smallest
value of :math:`X_S`, and the constant is chosen so that the mean of
:math:`f_{S,ALE}` over the distribution of :math:`X_S` is zero.

The definition has three parts:

- The partial derivative :math:`\partial f / \partial X_S` is the local effect: how
  much the prediction changes when :math:`X_S` changes slightly and the other
  features stay the same.
- The local effect is averaged over the conditional distribution of :math:`X_C`
  given :math:`X_S = z`, that is, over the samples whose value of :math:`X_S` is
  :math:`z`. Only combinations of feature values that occur in the data are used.
- The averaged local effects are accumulated, by integration, from the smallest
  value of :math:`X_S` up to :math:`x_S`, and centered.

For two features of interest :math:`X_{S_1}` and :math:`X_{S_2}`, the derivative
is replaced by the second-order derivative
:math:`\partial^2 f / \partial X_{S_1} \partial X_{S_2}`, integrated over both
features. The one-way accumulated local effects of each feature are then removed, so
that the result describes only the interaction between the two features.

.. _ale_computation:

Computation
===========

Single feature
--------------

To approximate the integral above, the range of the feature is split into narrow
intervals. Each sample is moved only to the bounds of the interval that contains it,
so the model is always evaluated close to the observed data.

The bounds of the intervals are quantiles of the feature, so that each interval
contains about the same number of samples. The bounds are values observed in the
data, and every interval contains at least one sample. `grid_resolution` sets the
maximum number of bounds: more bounds give narrower intervals and more detailed
effects, fewer bounds give wider intervals and smoother effects. Features with fewer
unique values than `grid_resolution` give fewer bounds.

For each interval :math:`k`, with bounds :math:`z_{k-1}` and :math:`z_k`, every sample
in the interval is predicted twice: once with its value of :math:`x_S` replaced by the
upper bound, and once with the lower bound, keeping the values of the other features.
For example, if an interval spans temperatures from 20 to 22 degrees, a day at 21
degrees is predicted with 22 and with 20 degrees, keeping its humidity. The local
effect of the interval is the average difference of these predictions over the
:math:`n_k` samples in the interval:

.. math::

    \Delta_k = \frac{1}{n_k} \sum_{i: x_S^{(i)} \in (z_{k-1}, z_k]}
    \left[ f(z_k, x_C^{(i)}) - f(z_{k-1}, x_C^{(i)}) \right]

The intervals include their upper bound, and the smallest value of the feature is
included in the first interval.

The local effects are then accumulated from the smallest value of the feature: the
accumulated effect at the bound :math:`z_k` is the sum of the local effects of the
intervals up to :math:`k`, :math:`\tilde{f}(z_k) = \sum_{j \leq k} \Delta_j`, and
:math:`\tilde{f}(z_0) = 0`. This gives one value at each bound, and these values,
once centered, are the points of the ALE plot.

Finally, the accumulated effects are centered, so that their average over the samples
is zero. Each sample contributes the mean of the accumulated effects at the two
bounds of its interval:

.. math::

    \hat{f}(z_k) = \tilde{f}(z_k) - \frac{1}{n} \sum_{j=1}^{K} n_j
    \frac{\tilde{f}(z_{j-1}) + \tilde{f}(z_j)}{2},

where :math:`n` is the number of samples and :math:`K` the number of intervals. As a
result, a positive value means that the feature increases the prediction
compared to its average effect over the data, and a negative value means that it
decreases it.

Samples with a missing value in the feature are ignored, since they do not fall
in any interval.

Two features
------------

Each of the two features is split into intervals as above, and together these
intervals form a grid of cells. Every sample in a cell with bounds
:math:`(z_{k-1}, z_k]` for the first feature and :math:`(w_{m-1}, w_m]` for the second
feature is predicted at the four corners of the cell, keeping the values of the other
features. Its local effect is:

.. math::

    \left[ f(z_k, w_m, x_C^{(i)}) - f(z_{k-1}, w_m, x_C^{(i)}) \right]
    - \left[ f(z_k, w_{m-1}, x_C^{(i)}) - f(z_{k-1}, w_{m-1}, x_C^{(i)}) \right],

that is, how much the effect of moving the first feature across the cell changes when
the second feature moves from the lower to the upper bound of the cell. If the two
features do not interact, this difference is zero.

The local effects are averaged per cell and accumulated over both features. Then, the
one-way effects of each feature are removed, so that only the interaction remains,
and the result is centered. Cells without samples get a local effect of 0 and are
left blank in the plot. Pairs with discrete or categorical features are not
supported yet.

.. _ale_discrete_features:

Discrete features
=================

ALE plots were developed for continuous features. They can still be computed for
discrete features, such as the number of rooms of a house or the hour of the day,
assuming that their values have a meaningful order. To do so, declare them in
`categorical_features`. Otherwise, they are treated as continuous features and split
into intervals.

Discrete features are not split into intervals. Instead, the local effects are
computed between each pair of consecutive values. The samples at the lower value are
moved to the upper value, the samples at the upper value are moved to the lower
value, and the local effect is the average of the differences of their predictions.
For example, for a feature with values 4, 5 and 6, the samples at 5 are moved to 4
and to 6. The local effects are then accumulated in the order of the values, and
centered so that their mean, weighted by the number of samples at each value, is
zero.

The figure below shows the ALE plots of three discrete features for the bike sharing
dataset, with a :class:`~sklearn.ensemble.HistGradientBoostingRegressor`:

.. figure:: ../auto_examples/inspection/images/sphx_glr_plot_accumulated_local_effects_004.png
   :target: ../auto_examples/inspection/plot_accumulated_local_effects.html
   :align: center
   :scale: 70

.. _ale_categorical_features:

Categorical features
====================

.. warning::

    The effects are accumulated in the order of the categories, which are sorted.
    For nominal features, this order is arbitrary, and so are the accumulated
    local effects: with another order, the effects of the categories can change
    when the categorical feature is correlated with, or interacts with, other
    features. For nominal features, prefer :ref:`partial dependence plots
    <partial_dependence>`.

The accumulated local effects of a categorical feature are meaningful only when its
categories have a meaningful order. Ordinal features, such as the size of a garment,
have a natural order. For nominal features, an encoding can give the categories a
meaningful order, for example a :class:`~sklearn.preprocessing.TargetEncoder`,
which orders them by the mean of the target.

When the encoding is part of a :class:`~sklearn.pipeline.Pipeline`, the samples are
moved between the original categories, before the encoding step. The categories are
therefore sorted by their original values, for example alphabetically, and not by
their encoded values. To
use the order given by the encoding, transform the data with the preprocessing
steps of the pipeline, and pass the transformed data with the final estimator::

    >>> import numpy as np
    >>> import pandas as pd
    >>> from sklearn.compose import make_column_transformer
    >>> from sklearn.ensemble import HistGradientBoostingRegressor
    >>> from sklearn.pipeline import make_pipeline
    >>> from sklearn.preprocessing import TargetEncoder

    >>> rng = np.random.RandomState(0)
    >>> X = pd.DataFrame({
    ...     "color": rng.choice(["blue", "green", "red"], size=200),
    ...     "size": rng.uniform(size=200),
    ... })
    >>> y = X["color"].map({"blue": 1, "green": 0, "red": 2}) + X["size"]
    >>> encoder = make_column_transformer(
    ...     (TargetEncoder(), ["color"]),
    ...     remainder="passthrough",
    ...     verbose_feature_names_out=False,
    ... )
    >>> model = make_pipeline(encoder, HistGradientBoostingRegressor())
    >>> model = model.set_output(transform="pandas").fit(X, y)

    >>> results = accumulated_local_effects(
    ...     model, X, "color", categorical_features=["color"])
    >>> results["grid_values"]
    [array(['blue', 'green', 'red'], dtype=object)]

    >>> X_encoded = model[:-1].transform(X)
    >>> results = accumulated_local_effects(
    ...     model[-1], X_encoded, "color", categorical_features=["color"])
    >>> results["grid_values"]
    [array([0.493..., 1.533..., 2.495...])]

`model[:-1]` is a pipeline with all the steps but the last one, and `model[-1]` is
the final estimator.

The grid values are now the encoded values. To find the category of each value::

    >>> target_encoder = model[0].named_transformers_["targetencoder"]
    >>> order = np.argsort(target_encoder.encodings_[0])
    >>> target_encoder.categories_[0][order]
    array(['green', 'blue', 'red'], dtype=object)

This works with encoders that return one column per feature, such as the
:class:`~sklearn.preprocessing.TargetEncoder` or the
:class:`~sklearn.preprocessing.OrdinalEncoder`. It does not work with the
:class:`~sklearn.preprocessing.OneHotEncoder`, which returns one column per
category.

.. rubric:: Examples

* :ref:`sphx_glr_auto_examples_inspection_plot_accumulated_local_effects.py`

.. rubric:: Footnotes

.. [1] For classification, the target response may be the probability of a
   class (the positive class for binary classification), or the decision
   function.

.. rubric:: References

.. [AZ2020] D. W. Apley and J. Zhu, "Visualizing the effects of predictor
    variables in black box supervised learning models", Journal of the Royal
    Statistical Society Series B, 82(4), 1059-1086, 2020.
    :doi:`10.1111/rssb.12377`

.. [Mol2025] C. Molnar,
    `Interpretable Machine Learning: A Guide for Making Black Box Models
    Explainable <https://christophm.github.io/interpretable-ml-book/ale.html>`_,
    3rd edition, Chapter 20, 2025.
