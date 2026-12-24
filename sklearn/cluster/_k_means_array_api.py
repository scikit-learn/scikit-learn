"""Array API implementation of K-Means clustering."""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

import math

from sklearn.externals.array_api_compat import is_cupy_array, is_torch_array
from sklearn.utils._array_api import get_namespace_and_device


def _item(value):
    """Convert a 0-d array or scalar to a Python float."""
    if hasattr(value, "item"):
        return float(value.item())
    return float(value)


def _tile_schedule(X, n_clusters, device_):
    """Choose bounded sample and cluster tile sizes from shape and device."""
    n_samples, n_features = int(X.shape[0]), int(X.shape[1])
    is_cpu = "cpu" in str(device_).lower()
    if is_cpu:
        return {
            "tile_n": min(n_samples, 4096),
            "tile_k": min(n_clusters, 256),
            "update_tile_n": min(n_samples, 4096),
            "update_tile_k": min(n_clusters, 256),
        }
    return {
        "tile_n": min(n_samples, 65_536),
        "tile_k": min(
            n_clusters, 128 if n_features <= 8 and n_clusters >= 512 else 256
        ),
        "update_tile_n": min(n_samples, 16_384),
        "update_tile_k": min(n_clusters, 512),
    }


def _native_accumulate(X, n_clusters):
    """Return a backend-native keyed sums-and-counts callable, or None.

    The Python array API standard has no keyed (segmented) reduction, so the
    portable centroid update multiplies one-hot membership tiles by ``X``.
    PyTorch and CuPy expose scatter-add primitives that sum rows by label
    directly without materializing a membership matrix.

    On GPU backends (CUDA, MPS), atomic scatter-adds serialize when many
    samples share few clusters, while the one-hot GEMM stays bandwidth-bound
    at small ``k``. The portable one-hot path is therefore kept for wide data
    with few clusters (``16 * k < d`` for PyTorch CUDA, ``k < 32`` or
    ``16 * k < d`` for PyTorch MPS, and ``64 * k < d`` for CuPy).
    """
    n_features = int(X.shape[1])
    if is_torch_array(X):
        if X.device.type == "cuda" and 16 * n_clusters < n_features:
            return None
        if X.device.type == "mps" and (n_clusters < 32 or 16 * n_clusters < n_features):
            return None
        return _torch_accumulate
    if is_cupy_array(X):
        if 64 * n_clusters < n_features:
            return None
        return _cupy_accumulate
    return None


def _torch_accumulate(X, labels, n_clusters, sample_weight=None, tile_n=None):
    """Accumulate per-cluster sums and weights using PyTorch scatter-add."""
    import torch

    sums = torch.zeros((n_clusters, X.shape[1]), dtype=X.dtype, device=X.device)
    if sample_weight is None:
        sums.index_add_(0, labels, X)
        weights = torch.bincount(labels, minlength=n_clusters).to(X.dtype)
    else:
        n_samples = int(X.shape[0])
        step = n_samples if tile_n is None else tile_n
        for n0 in range(0, n_samples, step):
            n1 = min(n0 + step, n_samples)
            sums.index_add_(
                0,
                labels[n0:n1],
                X[n0:n1, :] * sample_weight[n0:n1, None],
            )
        weights = torch.bincount(
            labels, weights=sample_weight, minlength=n_clusters
        ).to(X.dtype)
    return sums, weights


def _cupy_accumulate(X, labels, n_clusters, sample_weight=None, tile_n=None):
    """Accumulate per-cluster sums and weights using CuPy scatter-add."""
    import cupy

    sums = cupy.zeros((n_clusters, X.shape[1]), dtype=X.dtype)
    if sample_weight is None:
        cupy.add.at(sums, labels, X)
        weights = cupy.bincount(labels, minlength=n_clusters).astype(X.dtype)
    else:
        n_samples = int(X.shape[0])
        step = n_samples if tile_n is None else tile_n
        for n0 in range(0, n_samples, step):
            n1 = min(n0 + step, n_samples)
            cupy.add.at(
                sums,
                labels[n0:n1],
                X[n0:n1, :] * sample_weight[n0:n1, None],
            )
        weights = cupy.bincount(
            labels, weights=sample_weight, minlength=n_clusters
        ).astype(X.dtype)
    return sums, weights


def _squared_distances_broadcast_tiled(xp, X, centroids, max_bytes=64 * 2**20):
    """Direct broadcast squared Euclidean distances with bounded 3D temporaries."""
    _, _, device_ = get_namespace_and_device(X, centroids)
    n_samples, n_features = int(X.shape[0]), int(X.shape[1])
    n_centroids = int(centroids.shape[0])
    itemsize = 4 if X.dtype == xp.float32 else 8
    max_pairs = max(1, max_bytes // max(1, itemsize * n_features))
    sub_k = min(n_centroids, max(1, min(64, max_pairs)))
    sub_n = min(n_samples, max(1, max_pairs // sub_k))

    distances = xp.empty((n_samples, n_centroids), dtype=X.dtype, device=device_)
    for n0 in range(0, n_samples, sub_n):
        n1 = min(n0 + sub_n, n_samples)
        x_sub = X[n0:n1, :]
        for k0 in range(0, n_centroids, sub_k):
            k1 = min(k0 + sub_k, n_centroids)
            diff = x_sub[:, None, :] - centroids[None, k0:k1, :]
            distances[n0:n1, k0:k1] = xp.sum(diff * diff, axis=2)
    return distances


def _stable_gemm_distances(
    xp,
    X,
    x_norm,
    centroids,
    c_norm=None,
    *,
    clip=True,
    max_pair_bytes=64 * 2**20,
    dense_threshold=0.05,
):
    """Pairwise squared distances via GEMM with cancellation-safe recomputation.

    Uses the relative criterion from cakedev0/scikit-learn#23: recompute pairs
    whose Gram residual is below ``1e-2 * (||x||^2 + ||c||^2)`` in float32 or
    ``1e-8`` in float64. When few pairs trigger on PyTorch/CuPy, only those
    pairs are gathered and recomputed; when many pairs trigger (e.g. translated
    data) or on strict array API namespaces without 2D fancy indexed assignment,
    the tile falls back to bounded direct broadcast differences.
    """
    if c_norm is None:
        c_norm = xp.sum(centroids * centroids, axis=1)
    threshold = 1e-2 if X.dtype == xp.float32 else 1e-8
    norms = x_norm[:, None] + c_norm[None, :]

    if is_torch_array(X):
        import torch

        distances = torch.addmm(norms, X, centroids.T, alpha=-2.0)
        suspicious = distances < norms.mul_(threshold)
        n_suspicious = int(torch.count_nonzero(suspicious).item())
        if n_suspicious == 0:
            if clip:
                distances.clamp_(min=0.0)
            return distances

        n_samples, n_features = int(X.shape[0]), int(X.shape[1])
        n_centroids = int(centroids.shape[0])
        if n_suspicious > dense_threshold * (n_samples * n_centroids):
            return _squared_distances_broadcast_tiled(
                xp, X, centroids, max_bytes=max_pair_bytes
            )

        flat = torch.nonzero(suspicious.reshape(-1), as_tuple=False).squeeze(1)
        n_pairs = int(flat.shape[0])
        itemsize = 4 if X.dtype == torch.float32 else 8
        pair_tile = max(1, max_pair_bytes // max(1, 2 * itemsize * n_features))
        flat_distances = distances.reshape(-1)
        for p0 in range(0, n_pairs, pair_tile):
            selected = flat[p0 : min(p0 + pair_tile, n_pairs)]
            sample_indices = selected // n_centroids
            center_indices = selected % n_centroids
            difference = X.index_select(0, sample_indices) - centroids.index_select(
                0, center_indices
            )
            exact = torch.sum(difference * difference, dim=1)
            flat_distances.scatter_(0, selected, exact)
        if clip:
            distances.clamp_(min=0.0)
        return distances

    distances = norms - 2 * xp.matmul(X, xp.matrix_transpose(centroids))
    suspicious = distances < threshold * norms

    if not bool(xp.any(suspicious)):
        return xp.clip(distances, min=0.0) if clip else distances

    n_samples, n_features = int(X.shape[0]), int(X.shape[1])
    n_centroids = int(centroids.shape[0])
    total_pairs = n_samples * n_centroids
    n_suspicious = int(_item(xp.sum(xp.astype(suspicious, xp.int64))))

    if n_suspicious > dense_threshold * total_pairs or not is_cupy_array(X):
        return _squared_distances_broadcast_tiled(
            xp, X, centroids, max_bytes=max_pair_bytes
        )

    flat = xp.nonzero(xp.reshape(suspicious, (-1,)))[0]
    n_pairs = int(flat.shape[0])
    itemsize = 4 if X.dtype == xp.float32 else 8
    pair_tile = max(1, max_pair_bytes // max(1, 2 * itemsize * n_features))
    for p0 in range(0, n_pairs, pair_tile):
        selected = flat[p0 : min(p0 + pair_tile, n_pairs)]
        sample_indices = selected // n_centroids
        center_indices = selected % n_centroids
        rows = xp.take(X, sample_indices, axis=0)
        centers = xp.take(centroids, center_indices, axis=0)
        difference = rows - centers
        exact = xp.sum(difference * difference, axis=1)
        distances[sample_indices, center_indices] = exact
    return xp.clip(distances, min=0.0) if clip else distances


def _probe_direct_distances(
    xp,
    X,
    x_squared_norms=None,
    *,
    dense_threshold=0.05,
    max_probe_rows=256,
    max_probe_cols=64,
):
    """Probe a strided subsample of ``X`` to decide if GEMM distances are unstable.

    Returns True when the fraction of subsample pairs triggering the relative
    cancellation criterion exceeds ``dense_threshold``, signalling callers to
    use direct broadcast differences directly instead of running GEMM first.
    """
    n_samples = int(X.shape[0])
    if n_samples <= 1:
        return False
    row_step = max(1, n_samples // max_probe_rows)
    col_step = max(1, n_samples // max_probe_cols)
    row_stop = min(n_samples, max_probe_rows * row_step)
    col_stop = min(n_samples, max_probe_cols * col_step)
    X_rows = X[0:row_stop:row_step, :]
    X_cols = X[0:col_stop:col_step, :]
    if x_squared_norms is None:
        row_norms = xp.sum(X_rows * X_rows, axis=1)
        col_norms = xp.sum(X_cols * X_cols, axis=1)
    else:
        row_norms = x_squared_norms[0:row_stop:row_step]
        col_norms = x_squared_norms[0:col_stop:col_step]

    threshold = 1e-2 if X.dtype == xp.float32 else 1e-8
    norms = row_norms[:, None] + col_norms[None, :]
    distances = norms - 2 * xp.matmul(X_rows, xp.matrix_transpose(X_cols))
    suspicious = distances < threshold * norms
    n_suspicious = int(_item(xp.sum(xp.astype(suspicious, xp.int64))))
    total_pairs = int(X_rows.shape[0]) * int(X_cols.shape[0])
    return n_suspicious > dense_threshold * total_pairs


def _gemm_scores_argmin(
    xp, X, x_norm, centroids, c_norm, *, use_direct_distances=False
):
    """Argmin and winning squared distance for one centroid tile."""
    if use_direct_distances:
        scores = _squared_distances_broadcast_tiled(xp, X, centroids)
    else:
        scores = _stable_gemm_distances(xp, X, x_norm, centroids, c_norm, clip=False)
    labels = xp.argmin(scores, axis=1)
    values = xp.take_along_axis(scores, labels[:, None], axis=1)[:, 0]
    return labels, values


def _gemm_labels(xp, X, x_norm, centroids, c_norm, *, use_direct_distances=False):
    """Nearest-center indices when one GEMM covers all centroids."""
    if use_direct_distances:
        scores = _squared_distances_broadcast_tiled(xp, X, centroids)
    else:
        scores = _stable_gemm_distances(xp, X, x_norm, centroids, c_norm, clip=False)
    return xp.argmin(scores, axis=1)


def _assign_gemm_tiled(
    X,
    centroids,
    tile_n=None,
    tile_k=None,
    *,
    x_squared_norms=None,
    use_direct_distances=False,
):
    """Assign each sample to its nearest centroid using tiled Gram distances.

    Returns int64 labels on the same namespace and device as ``X``.
    """
    xp, _, device_ = get_namespace_and_device(X, centroids)
    n_samples = int(X.shape[0])
    n_clusters = int(centroids.shape[0])
    if tile_n is None or tile_k is None:
        tiles_cfg = _tile_schedule(X, n_clusters, device_)
        if tile_n is None:
            tile_n = tiles_cfg["tile_n"]
        if tile_k is None:
            tile_k = tiles_cfg["tile_k"]

    labels = xp.zeros(n_samples, dtype=xp.int64, device=device_)
    center_tiles = []
    for k0 in range(0, n_clusters, tile_k):
        k1 = min(k0 + tile_k, n_clusters)
        c_tile = centroids[k0:k1, :]
        c_norm = None if use_direct_distances else xp.sum(c_tile * c_tile, axis=1)
        center_tiles.append((k0, c_tile, c_norm))

    if len(center_tiles) == 1:
        _, c_tile, c_norm = center_tiles[0]
        for n0 in range(0, n_samples, tile_n):
            n1 = min(n0 + tile_n, n_samples)
            x_tile = X[n0:n1, :]
            x_norm_tile = (
                None
                if use_direct_distances
                else (
                    xp.sum(x_tile * x_tile, axis=1)
                    if x_squared_norms is None
                    else x_squared_norms[n0:n1]
                )
            )
            labels[n0:n1] = _gemm_labels(
                xp,
                x_tile,
                x_norm_tile,
                c_tile,
                c_norm,
                use_direct_distances=use_direct_distances,
            )
        return labels

    for n0 in range(0, n_samples, tile_n):
        n1 = min(n0 + tile_n, n_samples)
        x_tile = X[n0:n1, :]
        x_norm_tile = (
            None
            if use_direct_distances
            else (
                xp.sum(x_tile * x_tile, axis=1)
                if x_squared_norms is None
                else x_squared_norms[n0:n1]
            )
        )
        best = xp.full((n1 - n0,), xp.inf, dtype=X.dtype, device=device_)
        local = xp.zeros(n1 - n0, dtype=xp.int64, device=device_)
        for k0, c_tile, c_norm in center_tiles:
            tile_labels, tile_scores = _gemm_scores_argmin(
                xp,
                x_tile,
                x_norm_tile,
                c_tile,
                c_norm,
                use_direct_distances=use_direct_distances,
            )
            better = tile_scores < best
            best = xp.where(better, tile_scores, best)
            local = xp.where(better, tile_labels + k0, local)
        labels[n0:n1] = local
    return labels


def _assigned_squared_distances(xp, X, labels, centers, tile_n, device_):
    """Squared distance from each sample to its assigned center, in tiles."""
    n_samples = int(X.shape[0])
    distances = xp.empty((n_samples,), dtype=X.dtype, device=device_)
    for n0 in range(0, n_samples, tile_n):
        n1 = min(n0 + tile_n, n_samples)
        assigned = xp.take(centers, labels[n0:n1], axis=0)
        difference = X[n0:n1, :] - assigned
        distances[n0:n1] = xp.sum(difference * difference, axis=1)
    return distances


def _relocate_empty_clusters(
    xp, X, labels, old_centers, sums, weights, sample_weight, tile_n, device_
):
    """Relocate empty clusters to samples farthest from their assigned centers."""
    empty_indices = xp.nonzero(weights == 0)[0]
    n_empty = int(empty_indices.shape[0])
    if n_empty == 0:
        return sums, weights

    distances = _assigned_squared_distances(
        xp, X, labels, old_centers, min(int(tile_n), 8192), device_
    )
    if _item(xp.max(distances)) == 0:
        return sums, weights

    # XXX: Distances are unweighted (matching Cython's _relocate_empty_clusters_dense),
    # so a zero-weighted sample farthest from its center can be selected to relocate an
    # empty cluster, leaving that cluster with weight 0.
    farthest = xp.argsort(distances, descending=True)[:n_empty]
    one = xp.asarray(1, dtype=weights.dtype, device=device_)
    for idx in range(n_empty):
        picked = int(farthest[idx])
        donor = int(labels[picked])
        empty = int(empty_indices[idx])
        if sample_weight is None:
            sums[donor, :] = sums[donor, :] - X[picked, :]
            sums[empty, :] = X[picked, :]
            weights[donor] = weights[donor] - one
            weights[empty] = one
        else:
            w = sample_weight[picked]
            xw = X[picked, :] * w
            sums[donor, :] = sums[donor, :] - xw
            sums[empty, :] = xw
            weights[donor] = weights[donor] - w
            weights[empty] = w
    return sums, weights


def _update_centroids_tiled(
    X,
    labels,
    centroids,
    *,
    sample_weight=None,
    tile_k=256,
    tile_n=4096,
    accumulate=None,
):
    """Update centroids with optional native scatter-add or tiled one-hot GEMM."""
    xp, _, device_ = get_namespace_and_device(X, labels, centroids)
    n_samples = int(X.shape[0])
    n_clusters = int(centroids.shape[0])
    n_features = int(X.shape[1])

    if accumulate is not None:
        sums, all_weights = accumulate(
            X, labels, n_clusters, sample_weight=sample_weight, tile_n=tile_n
        )
    else:
        sums = xp.zeros((n_clusters, n_features), dtype=X.dtype, device=device_)
        all_weights = xp.zeros(n_clusters, dtype=X.dtype, device=device_)
        for k0 in range(0, n_clusters, tile_k):
            k1 = min(k0 + tile_k, n_clusters)
            ids = xp.arange(k1 - k0, dtype=labels.dtype, device=device_) + k0
            width = k1 - k0
            if tile_n >= n_samples:
                membership = xp.astype(labels[:, None] == ids[None, :], X.dtype)
                if sample_weight is not None:
                    membership = membership * sample_weight[:, None]
                all_weights[k0:k1] = xp.sum(membership, axis=0)
                sums[k0:k1, :] = xp.matmul(xp.matrix_transpose(membership), X)
            else:
                tile_w = xp.zeros(width, dtype=X.dtype, device=device_)
                tile_s = xp.zeros((width, n_features), dtype=X.dtype, device=device_)
                for n0 in range(0, n_samples, tile_n):
                    n1 = min(n0 + tile_n, n_samples)
                    membership = xp.astype(labels[n0:n1, None] == ids[None, :], X.dtype)
                    if sample_weight is not None:
                        membership = membership * sample_weight[n0:n1, None]
                    tile_w = tile_w + xp.sum(membership, axis=0)
                    tile_s = tile_s + xp.matmul(
                        xp.matrix_transpose(membership), X[n0:n1, :]
                    )
                all_weights[k0:k1] = tile_w
                sums[k0:k1, :] = tile_s

    n_empty = int(_item(xp.sum(xp.astype(all_weights == 0, xp.int64))))
    if n_empty > 0:
        sums, all_weights = _relocate_empty_clusters(
            xp,
            X,
            labels,
            centroids,
            sums,
            all_weights,
            sample_weight,
            tile_n,
            device_,
        )

    weights_safe = xp.where(all_weights == 0, xp.ones_like(all_weights), all_weights)
    return xp.where(all_weights[:, None] == 0, centroids, sums / weights_safe[:, None])


def _inertia_array_api(X, labels, centers, *, sample_weight=None, tile_n=8192):
    """Sum of (weighted) squared distances from samples to assigned centers."""
    xp, _, _ = get_namespace_and_device(X, labels, centers)
    n_samples = int(X.shape[0])
    total = None
    for n0 in range(0, n_samples, tile_n):
        n1 = min(n0 + tile_n, n_samples)
        assigned = xp.take(centers, labels[n0:n1], axis=0)
        diff = X[n0:n1, :] - assigned
        sq_dist = xp.sum(diff * diff, axis=1)
        if sample_weight is not None:
            sq_dist = sq_dist * sample_weight[n0:n1]
        part = xp.sum(sq_dist)
        total = part if total is None else total + part
    return _item(total)


def _mean_feature_variance(xp, X, device_, tile_d=128):
    """Mean over features of population variance, computed in feature tiles."""
    n_samples = int(X.shape[0])
    n_features = int(X.shape[1])
    n = xp.asarray(n_samples, dtype=X.dtype, device=device_)
    total = xp.asarray(0, dtype=X.dtype, device=device_)
    for d0 in range(0, n_features, tile_d):
        block = X[:, d0 : min(d0 + tile_d, n_features)]
        mean = xp.mean(block, axis=0)
        centered = block - mean[None, :]
        total = total + xp.sum(centered * centered) / n
    return _item(total / xp.asarray(n_features, dtype=X.dtype, device=device_))


def _row_squared_norm(xp, X, tile_d=256):
    """Squared row norm, computed in feature tiles to avoid copying ``X``."""
    n_features = int(X.shape[1])
    total = None
    for d0 in range(0, n_features, tile_d):
        block = X[:, d0 : min(d0 + tile_d, n_features)]
        part = xp.sum(block * block, axis=1)
        total = part if total is None else total + part
    return total


def _distances_to_candidates(xp, X, x_norm, candidates, *, use_direct_distances=False):
    """Squared distances from every sample to a small set of candidate rows."""
    if use_direct_distances:
        return _squared_distances_broadcast_tiled(xp, X, candidates)
    return _stable_gemm_distances(xp, X, x_norm, candidates)


def _weighted_draw(xp, weights, random_state, n_draws, device_):
    """Draw ``n_draws`` indices with probability proportional to ``weights``."""
    cumulative = xp.cumulative_sum(weights)
    total = _item(cumulative[-1])
    n_samples = int(weights.shape[0])
    if not total > 0:
        return xp.asarray(
            random_state.randint(0, n_samples, size=n_draws),
            dtype=xp.int64,
            device=device_,
        )
    draws = (
        xp.asarray(
            random_state.uniform(size=n_draws), dtype=weights.dtype, device=device_
        )
        * cumulative[-1]
    )
    found = xp.searchsorted(cumulative, draws, side="right")
    last = xp.asarray(n_samples - 1, dtype=found.dtype, device=device_)
    return xp.minimum(found, last)


def _kmeans_plusplus_array_api(
    X,
    n_clusters,
    *,
    x_squared_norms=None,
    sample_weight=None,
    random_state=None,
    n_local_trials=None,
    use_direct_distances=False,
):
    """Greedy k-means++ initialization using portable array API operations."""
    xp, _, device_ = get_namespace_and_device(X)
    n_samples = int(X.shape[0])
    n_clusters = int(n_clusters)
    if n_local_trials is None:
        n_local_trials = 2 + int(math.log(n_clusters))
    n_local_trials = max(1, min(int(n_local_trials), n_samples))

    if sample_weight is None:
        first_idx = min(int(random_state.uniform() * n_samples), n_samples - 1)
    else:
        first_idx = int(_weighted_draw(xp, sample_weight, random_state, 1, device_)[0])
    chosen = [first_idx]

    if not use_direct_distances and x_squared_norms is None:
        x_squared_norms = _row_squared_norm(xp, X)

    first_row = X[first_idx : first_idx + 1, :]
    closest = _distances_to_candidates(
        xp,
        X,
        x_squared_norms,
        first_row,
        use_direct_distances=use_direct_distances,
    )[:, 0]

    for _ in range(1, n_clusters):
        weights = closest if sample_weight is None else sample_weight * closest
        picks = _weighted_draw(xp, weights, random_state, n_local_trials, device_)
        candidates = xp.take(X, picks, axis=0)
        distances = _distances_to_candidates(
            xp,
            X,
            x_squared_norms,
            candidates,
            use_direct_distances=use_direct_distances,
        )
        updated = xp.minimum(closest[:, None], distances)
        if sample_weight is None:
            potentials = xp.sum(updated, axis=0)
        else:
            potentials = xp.sum(updated * sample_weight[:, None], axis=0)
        best = int(xp.argmin(potentials))
        closest = updated[:, best]
        chosen.append(int(picks[best]))

    indices = xp.asarray(chosen, dtype=xp.int64, device=device_)
    return xp.take(X, indices, axis=0), indices


def _kmeans_single_lloyd_array_api(
    X,
    sample_weight,
    centers_init,
    *,
    x_squared_norms=None,
    max_iter=300,
    verbose=False,
    tol=1e-4,
    use_direct_distances=False,
):
    """Run a single Lloyd k-means fit using array API operations."""
    xp, _, device_ = get_namespace_and_device(X, centers_init)
    n_clusters = int(centers_init.shape[0])
    tiles = _tile_schedule(X, n_clusters, device_)
    accumulate = _native_accumulate(X, n_clusters)

    centers = centers_init
    labels_old = None
    strict_convergence = False
    n_iter = 0

    for i in range(max_iter):
        n_iter = i + 1
        labels = _assign_gemm_tiled(
            X,
            centers,
            tile_n=tiles["tile_n"],
            tile_k=tiles["tile_k"],
            x_squared_norms=x_squared_norms,
            use_direct_distances=use_direct_distances,
        )
        centers_new = _update_centroids_tiled(
            X,
            labels,
            centers,
            sample_weight=sample_weight,
            tile_k=tiles["update_tile_k"],
            tile_n=tiles["update_tile_n"],
            accumulate=accumulate,
        )

        if verbose:
            inertia_val = _inertia_array_api(
                X,
                labels,
                centers,
                sample_weight=sample_weight,
                tile_n=min(tiles["tile_n"], 8192),
            )
            print(f"Iteration {i}, inertia {inertia_val}.")

        if labels_old is not None and bool(xp.all(labels == labels_old)):
            if verbose:
                print(f"Converged at iteration {i}: strict convergence.")
            centers = centers_new
            strict_convergence = True
            break

        diff = centers_new - centers
        center_shift_tot = _item(xp.sum(diff * diff))
        centers = centers_new
        if center_shift_tot <= tol:
            if verbose:
                print(
                    f"Converged at iteration {i}: center shift "
                    f"{center_shift_tot} within tolerance {tol}."
                )
            break

        labels_old = labels

    if not strict_convergence:
        labels = _assign_gemm_tiled(
            X,
            centers,
            tile_n=tiles["tile_n"],
            tile_k=tiles["tile_k"],
            x_squared_norms=x_squared_norms,
            use_direct_distances=use_direct_distances,
        )

    inertia_val = _inertia_array_api(
        X,
        labels,
        centers,
        sample_weight=sample_weight,
        tile_n=min(tiles["tile_n"], 8192),
    )
    return xp.astype(labels, xp.int32), inertia_val, centers, n_iter
