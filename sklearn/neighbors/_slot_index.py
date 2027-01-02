"""Class-aware boxes for Euclidean neighbor search."""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import numpy as np

from sklearn.neighbors._slot_query import slot_query


def _projection(X):
    # Power iteration approximates the first principal direction without a
    # covariance matrix. Only packing uses the projection, so loss of precision
    # here can affect pruning efficiency but cannot change a distance.
    scale = np.max(np.abs(X))
    centered = X / (scale or 1.0)
    centered -= centered.mean(axis=0)
    direction = np.ones(X.shape[1])
    for _ in range(6):
        candidate = centered.T @ (centered @ direction)
        norm = np.linalg.norm(candidate)
        if norm == 0:
            break
        direction = candidate / norm
    return centered @ direction


class _SlotIndex:
    """Pack nearby rows of each class into boxes of at most 16 points."""

    def __init__(self, X, y):
        X = np.asarray(X, dtype=np.float64)
        self.indices = np.lexsort((_projection(X), y))
        self.train = np.ascontiguousarray(X[self.indices])

        # Start a new box every 16 rows, resetting the count at class boundaries.
        labels = y[self.indices]
        starts = np.r_[True, labels[1:] != labels[:-1]]
        rows = np.arange(len(X), dtype=np.intp)
        class_start = np.maximum.accumulate(np.where(starts, rows, 0))
        boxes = np.flatnonzero((rows - class_start) % 16 == 0)
        self.offsets = np.append(boxes, np.intp(len(X)))
        prefix = self.train[:, :8]
        self.lower = np.minimum.reduceat(prefix, boxes, axis=0)
        self.upper = np.maximum.reduceat(prefix, boxes, axis=0)

    def query(self, X, k, return_distance=True):
        distances, indices = slot_query(
            np.ascontiguousarray(X, dtype=np.float64),
            self.train,
            self.indices,
            self.offsets,
            self.lower,
            self.upper,
            k,
        )
        return (distances, indices) if return_distance else indices
