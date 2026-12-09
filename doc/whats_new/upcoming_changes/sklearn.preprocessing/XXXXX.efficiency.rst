- :meth:`preprocessing.SplineTransformer.transform` is ~4x faster on a single
  thread (more than 25x with `sparse_output=True`), and is now parallelized with
  OpenMP. `fit` is also faster with `knots="uniform"`.
  By :user:`Arthur Lacote <cakedev0>`.
