- :func:`metrics.label_ranking_average_precision_score` is now vectorized over
  samples instead of looping over them in Python, which makes it up to ~90x faster
  on data with many samples. Scores of unsigned integer dtype are now also ranked
  correctly.
  By :user:`Tathya Sharma <tathyasharma>`.
