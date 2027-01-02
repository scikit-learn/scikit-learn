# cython: boundscheck=False, wraparound=False, initializedcheck=False, cdivision=True

# SPDX-License-Identifier: BSD-3-Clause

"""Euclidean neighbor search with bucketed box bounds."""

import numpy as np
cimport numpy as cnp
from libc.math cimport INFINITY, sqrt


cdef inline bint _worse(double da, cnp.intp_t ia,
                        double db, cnp.intp_t ib) noexcept nogil:
    return da > db or (da == db and ia > ib)


cdef inline void _sift_down(Py_ssize_t size, double[::1] heap_dist,
                            cnp.intp_t[::1] heap_idx) noexcept nogil:
    cdef Py_ssize_t child, parent = 0
    cdef double td
    cdef cnp.intp_t ti
    while True:
        child = (parent << 1) + 1
        if child >= size:
            break
        if child + 1 < size and _worse(heap_dist[child + 1], heap_idx[child + 1],
                                       heap_dist[child], heap_idx[child]):
            child += 1
        if not _worse(heap_dist[child], heap_idx[child],
                      heap_dist[parent], heap_idx[parent]):
            break
        td = heap_dist[parent]
        ti = heap_idx[parent]
        heap_dist[parent] = heap_dist[child]
        heap_idx[parent] = heap_idx[child]
        heap_dist[child] = td
        heap_idx[child] = ti
        parent = child


cdef inline Py_ssize_t _offer(
        double distance, cnp.intp_t index, Py_ssize_t k, Py_ssize_t size,
        double[::1] heap_dist, cnp.intp_t[::1] heap_idx) noexcept nogil:
    cdef Py_ssize_t child, parent
    cdef double td
    cdef cnp.intp_t ti
    if size < k:
        child = size
        size += 1
        heap_dist[child] = distance
        heap_idx[child] = index
        while child:
            parent = (child - 1) >> 1
            if not _worse(heap_dist[child], heap_idx[child],
                          heap_dist[parent], heap_idx[parent]):
                break
            td = heap_dist[parent]
            ti = heap_idx[parent]
            heap_dist[parent] = heap_dist[child]
            heap_idx[parent] = heap_idx[child]
            heap_dist[child] = td
            heap_idx[child] = ti
            child = parent
        return size
    if not _worse(heap_dist[0], heap_idx[0], distance, index):
        return size
    heap_dist[0] = distance
    heap_idx[0] = index
    _sift_down(size, heap_dist, heap_idx)
    return size


cdef inline double _distance(const double[:, ::1] X,
                             const double[:, ::1] train,
                             Py_ssize_t q, Py_ssize_t packed_row,
                             Py_ssize_t n_features, double cutoff,
                             bint partial, bint* pruned) noexcept nogil:
    cdef Py_ssize_t start, stop, dim
    cdef double total = 0.0
    cdef double delta
    pruned[0] = False
    for start in range(0, n_features, 8):
        stop = start + 8
        if stop > n_features:
            stop = n_features
        for dim in range(start, stop):
            delta = X[q, dim] - train[packed_row, dim]
            total += delta * delta
        if partial and total > cutoff:
            pruned[0] = True
            return total
    return total


def slot_query(const double[:, ::1] X,
               const double[:, ::1] train,
               const cnp.intp_t[::1] indices,
               const cnp.intp_t[::1] offsets,
               const double[:, ::1] lower,
               const double[:, ::1] upper,
               int k):
    """Return exact nearest distances and original row indices, sorted by rank.

    ``indices`` packs original row numbers by box and ``offsets`` delimits each
    box. ``train`` is packed in the same order as ``indices``. Bounds are in
    original coordinates and cover at most the first eight
    dimensions. The heap's root is the worst retained (distance, row) pair.
    """
    cdef Py_ssize_t n_query = X.shape[0]
    cdef Py_ssize_t n_features = X.shape[1]
    cdef Py_ssize_t n_boxes = offsets.shape[0] - 1
    cdef Py_ssize_t n_bound = lower.shape[1]
    cdef Py_ssize_t q, b, seed, p, dim, slot
    cdef Py_ssize_t heap_size, out_pos
    cdef cnp.intp_t row
    cdef double gap, bound, min_bound, cutoff, total, ratio
    cdef bint pruned

    if k < 1:
        raise ValueError("k must be positive")
    if offsets.shape[0] < 2:
        raise ValueError("offsets must delimit at least one box")
    if X.shape[1] != train.shape[1]:
        raise ValueError("X and train must have the same number of features")
    if lower.shape[0] != n_boxes or upper.shape[0] != n_boxes or lower.shape[1] != upper.shape[1]:
        raise ValueError("box bounds must have matching shapes")
    if n_bound != min(n_features, 8) or n_boxes < 1:
        raise ValueError("invalid box bounds or empty box collection")
    if indices.shape[0] != train.shape[0] or offsets[0] != 0 or offsets[n_boxes] != indices.shape[0]:
        raise ValueError("packed rows and box offsets are inconsistent")
    if k > indices.shape[0]:
        raise ValueError("k cannot exceed the number of packed training rows")
    for b in range(n_boxes):
        if offsets[b] >= offsets[b + 1]:
            raise ValueError("box offsets must be strictly increasing")

    out_dist = np.empty((n_query, k), dtype=np.float64)
    out_idx = np.empty((n_query, k), dtype=np.intp)
    cdef double[:, ::1] out_d = out_dist
    cdef cnp.intp_t[:, ::1] out_i = out_idx
    cdef double[::1] heap_dist = np.empty(k, dtype=np.float64)
    cdef cnp.intp_t[::1] heap_idx = np.empty(k, dtype=np.intp)
    cdef double[::1] box_bound = np.empty(n_boxes, dtype=np.float64)
    cdef cnp.intp_t[::1] next_box = np.empty(n_boxes, dtype=np.intp)
    cdef Py_ssize_t heads[64]

    with nogil:
        for q in range(n_query):
            heap_size = 0
            seed = 0
            min_bound = INFINITY
            for b in range(n_boxes):
                bound = 0.0
                for dim in range(n_bound):
                    if X[q, dim] < lower[b, dim]:
                        gap = lower[b, dim] - X[q, dim]
                    elif X[q, dim] > upper[b, dim]:
                        gap = X[q, dim] - upper[b, dim]
                    else:
                        gap = 0.0
                    bound += gap * gap
                box_bound[b] = bound
                if bound < min_bound:
                    min_bound = bound
                    seed = b

            # Visit the closest box first so a finite cutoff is established early.
            for p in range(offsets[seed], offsets[seed + 1]):
                row = indices[p]
                total = _distance(X, train, q, p, n_features, INFINITY, False, &pruned)
                heap_size = _offer(total, row, k, heap_size, heap_dist, heap_idx)

            cutoff = heap_dist[0] if heap_size == k else INFINITY
            for slot in range(64):
                heads[slot] = -1
            # Bounds above this initial cutoff cannot contribute, and later cutoffs only fall.
            for b in range(n_boxes):
                if b == seed or box_bound[b] > cutoff:
                    next_box[b] = -1
                    continue
                if cutoff == 0.0 or cutoff == INFINITY:
                    slot = 0
                else:
                    ratio = box_bound[b] / cutoff
                    slot = <Py_ssize_t>(ratio * 64.0)
                    if slot > 63:
                        slot = 63
                next_box[b] = heads[slot]
                heads[slot] = b

            for slot in range(64):
                b = heads[slot]
                while b != -1:
                    if box_bound[b] <= (heap_dist[0] if heap_size == k else INFINITY):
                        for p in range(offsets[b], offsets[b + 1]):
                            row = indices[p]
                            total = _distance(X, train, q, p, n_features,
                                              heap_dist[0] if heap_size == k else INFINITY,
                                              heap_size == k, &pruned)
                            if not pruned:
                                heap_size = _offer(total, row, k, heap_size, heap_dist, heap_idx)
                    b = next_box[b]

            # Pop the max heap into output from the end to produce ascending rank.
            for out_pos in range(k - 1, -1, -1):
                out_d[q, out_pos] = sqrt(heap_dist[0])
                out_i[q, out_pos] = heap_idx[0]
                heap_size -= 1
                if heap_size:
                    heap_dist[0] = heap_dist[heap_size]
                    heap_idx[0] = heap_idx[heap_size]
                    _sift_down(heap_size, heap_dist, heap_idx)
    return out_dist, out_idx
