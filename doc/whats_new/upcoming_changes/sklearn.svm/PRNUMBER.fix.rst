- :class:`svm.SVC`, :class:`svm.NuSVC`, :class:`svm.SVR`, :class:`svm.NuSVR` and
  :class:`svm.OneClassSVM` no longer run indefinitely when the solver cannot converge
  (for instance on unscaled data with a large `gamma` or `degree`) and `max_iter=-1`.
  `max_iter=-1` now means the default limit of LIBSVM,
  `max(10_000_000, 100 * n_samples)` iterations, after which a
  :class:`~sklearn.exceptions.ConvergenceWarning` is raised.
  By :user:`amirbnash-star <amirbnash-star>`.
