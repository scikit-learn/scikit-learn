- :class:`decomposition.FastICA` and :func:`decomposition.fastica` with
  `algorithm="deflation"` no longer produce NaNs or raise an error for some
  `random_state` values with float32 input. The initial guess of each component
  is now made orthogonal to the components already extracted. The order and
  sign of the components found with `algorithm="deflation"` may therefore change.
  By :user:`Jyotishman Das <rishi02102017>`.
