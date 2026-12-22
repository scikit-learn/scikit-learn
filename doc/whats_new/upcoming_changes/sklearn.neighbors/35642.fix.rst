- :class:`neighbors.KernelDensity` with `kernel="cosine"` now returns correctly
  normalised densities. Previously the density did not integrate to one when
  `n_features` was even (for example it integrated to 0.363 in 2-D), and
  `score_samples` and `score` returned NaN for 4 and 8 features. The
  normalisation also lost accuracy from about 15 features on and became
  meaningless or infinite from about 20.
  By :user:`no0bie`.
