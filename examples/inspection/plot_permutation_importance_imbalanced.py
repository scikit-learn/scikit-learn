"""
Permutation importance on imbalanced data
=========================================

Can shuffling a feature improve accuracy while hurting recall? We use
:func:`~sklearn.inspection.permutation_importance` to compare three scores
on the same fitted classifier and the same permutations of a test set.
"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

# %%
# Fit a classifier with a rare positive class
# ------------------------------------------
#
# Only 2% of the samples are positive. We use inverse-frequency class weights
# during training and keep the original class proportions in the test set.
# The random seed was chosen to illustrate a sign change in importance.
from sklearn.datasets import make_classification
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split

X, y = make_classification(
    n_samples=5_000,
    n_features=5,
    n_informative=3,
    n_redundant=0,
    weights=[0.98, 0.02],
    flip_y=0,
    shuffle=False,
    random_state=3,
)
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.4, stratify=y, random_state=42
)
classifier = LogisticRegression(class_weight="balanced").fit(X_train, y_train)

# %%
# Compare scores on the same permutations
# ----------------------------------------
#
# Importance is the original score minus the score after shuffling one
# feature. Positive values indicate a loss in performance after shuffling.
# We show the mean and standard deviation across 100 permutations.
import matplotlib.pyplot as plt

from sklearn.inspection import permutation_importance

scores = ["accuracy", "balanced_accuracy", "recall"]
results = permutation_importance(
    classifier, X_test, y_test, scoring=scores, n_repeats=100, random_state=42
)

# Focus on the third feature, for which the scores disagree.
feature_idx = 2
means = [results[score].importances_mean[feature_idx] for score in scores]
stds = [results[score].importances_std[feature_idx] for score in scores]
labels = [score.replace("_", " ").capitalize() for score in scores]

fig, ax = plt.subplots(figsize=(7, 3), layout="constrained")
ax.axvline(0, color="0.5", linewidth=1)
ax.errorbar(means, labels, xerr=stds, fmt="o", capsize=4)
ax.set(xlabel="Score decrease after permuting feature 2")
ax.invert_yaxis()
plt.show()

# %%
# For feature 2, shuffling improves accuracy but reduces positive-class
# recall. Of the 2,000 test samples, 1,960 are negative. A small improvement
# in the fraction of negatives correctly classified can outweigh a much
# larger drop in the fraction of positives correctly classified. Balanced
# accuracy weights the two fractions equally, so it decreases here.
#
# A negative importance for accuracy alone does not tell us whether removing
# the feature and retraining would improve the model. Choose scores that
# reflect the errors of interest before using importances to select features.
