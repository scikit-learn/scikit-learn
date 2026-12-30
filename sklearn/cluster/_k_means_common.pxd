from cython cimport floating


cdef floating _euclidean_dense_dense(
    const floating* a,
    const floating* b,
    int n_features,
    bint squared
) noexcept nogil

cdef floating _euclidean_sparse_dense(
    const floating[::1] a_data,
    const int[::1] a_indices,
    int a_start,
    int a_end,
    const floating[::1] b,
    floating b_squared_norm,
    bint squared
) noexcept nogil

cpdef void _relocate_empty_clusters_dense(
    const floating[:, ::1] X,
    const floating[::1] sample_weight,
    const floating[:, ::1] centers_old,
    floating[:, ::1] centers_new,
    floating[::1] weight_in_clusters,
    const int[::1] labels
)

cpdef void _relocate_empty_clusters_sparse(
    const floating[::1] X_data,
    const int[::1] X_indices,
    const int[::1] X_indptr,
    const floating[::1] sample_weight,
    const floating[:, ::1] centers_old,
    floating[:, ::1] centers_new,
    floating[::1] weight_in_clusters,
    const int[::1] labels
)

cdef void _average_centers(
    floating[:, ::1] centers,
    const floating[::1] weight_in_clusters
)

cdef void _center_shift(
    const floating[:, ::1] centers_old,
    const floating[:, ::1] centers_new,
    floating[::1] center_shift
)

cdef void _reduce_thread_buffers(
    floating[:, ::1] thread_buffers,
    int n_threads,
    floating[:, ::1] centers_new,
    floating[::1] weight_in_clusters
) noexcept nogil
