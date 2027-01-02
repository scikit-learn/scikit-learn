"""
===============================
Wikipedia principal eigenvector
===============================

A classical way to assert the relative importance of vertices in a
graph is to compute the principal eigenvector of the adjacency matrix
so as to assign to each vertex the values of the components of the first
eigenvector as a centrality score: https://en.wikipedia.org/wiki/Eigenvector_centrality.
On the graph of webpages and links those values are called the PageRank
scores by Google.

The goal of this example is to analyze the graph of links inside
wikipedia articles to rank articles by relative importance according to
this eigenvector centrality.

The traditional way to compute the principal eigenvector is to use the
`power iteration method <https://en.wikipedia.org/wiki/Power_iteration>`_.
Here the computation is achieved thanks to Martinsson's Randomized SVD
algorithm implemented in scikit-learn.

The graph data comes from the Wikispeedia dataset [1]_, which contains the
hyperlinks between about 4600 articles of a 2007 selection of Wikipedia
articles for schools.

.. rubric:: References

.. [1] R. West and J. Leskovec, `Human Wayfinding in Information Networks
   <https://cs.stanford.edu/people/jure/pubs/wikispeedia-www12.pdf>`_,
   21st International World Wide Web Conference (WWW), 2012.

"""

# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

# %%
import tarfile
from pprint import pprint
from time import time
from urllib.parse import unquote

import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse

from sklearn.datasets import fetch_file
from sklearn.decomposition import randomized_svd

# %%
# Download data
# -------------
data_url = (
    "https://snap.stanford.edu/data/wikispeedia/wikispeedia_paths-and-graph.tar.gz"
)
data_filename = fetch_file(
    data_url,
    sha256="97697096f5d2dcb77aa69e3992305c6c561de89edb9fb10b5ad9feaf8ba534d5",
)


# %%
# Computing the Adjacency matrix
# ------------------------------
def read_tsv_lines(tar, member):
    """Yield the non-empty, non-comment lines of a TSV file in the archive."""
    with tar.extractfile(member) as f:
        for line in f.read().decode("utf-8").splitlines():
            if line and not line.startswith("#"):
                yield line


def get_adjacency_matrix(data_filename):
    """Extract the adjacency graph as a scipy sparse matrix

    Returns X, the scipy sparse adjacency matrix (where `X[i, j] = 1` if
    article `i` links to article `j`) and names, the list of article names
    such that `names[i]` is the name of article `i`.
    """
    prefix = "wikispeedia_paths-and-graph/"
    with tarfile.open(data_filename) as tar:
        names = [unquote(line) for line in read_tsv_lines(tar, prefix + "articles.tsv")]
        index_map = {name: i for i, name in enumerate(names)}
        links = [
            (index_map[unquote(source)], index_map[unquote(target)])
            for source, target in (
                line.split("\t") for line in read_tsv_lines(tar, prefix + "links.tsv")
            )
        ]

    rows, cols = np.array(links, dtype=np.int32).T
    data = np.ones(len(rows), dtype=np.float32)
    n = len(names)
    X = sparse.csr_array((data, (rows, cols)), shape=(n, n))
    # Multiple links between the same pair of pages must still count as a
    # single edge, so we set the data to 1 after the CSR matrix constructor
    # which sums duplicate (row, col) entries.
    X.data[:] = 1.0
    return X, names


X, names = get_adjacency_matrix(data_filename)
print(f"{X.shape[0]} articles, {X.nnz} links")


# %%
# Computing Principal Singular Vector using Randomized SVD
# --------------------------------------------------------
print("Computing the principal singular vectors using randomized_svd")
t0 = time()
U, s, V = randomized_svd(X, 5, n_iter=3)
print("done in %0.3fs" % (time() - t0))

# print the names of the wikipedia related strongest components of the
# principal singular vector which should be similar to the highest eigenvector
print("Top wikipedia pages according to principal singular vectors")
pprint([names[i] for i in np.abs(U.T[0]).argsort()[-10:]])
pprint([names[i] for i in np.abs(V[0]).argsort()[-10:]])


# %%
# Computing Centrality scores
# ---------------------------
def centrality_scores(X, alpha=0.85, max_iter=100, tol=1e-10):
    """Power iteration computation of the principal eigenvector

    This method is also known as Google PageRank and the implementation
    is based on the one from the NetworkX project (BSD licensed too)
    with copyrights by:

      Aric Hagberg <hagberg@lanl.gov>
      Dan Schult <dschult@colgate.edu>
      Pieter Swart <swart@lanl.gov>
    """
    n = X.shape[0]
    X = X.copy()
    incoming_counts = np.asarray(X.sum(axis=1)).ravel()

    print("Normalizing the graph")
    for i in incoming_counts.nonzero()[0]:
        X.data[X.indptr[i] : X.indptr[i + 1]] *= 1.0 / incoming_counts[i]
    dangle = np.asarray(np.where(np.isclose(X.sum(axis=1), 0), 1.0 / n, 0)).ravel()

    scores = np.full(n, 1.0 / n, dtype=np.float32)  # initial guess
    errors = []
    for i in range(max_iter):
        print("power iteration #%d" % i)
        prev_scores = scores
        scores = (
            alpha * (scores @ X + dangle @ prev_scores)
            + (1 - alpha) * prev_scores.sum() / n
        )
        # check convergence: normalized l_inf norm
        scores_max = np.abs(scores).max()
        if scores_max == 0.0:
            scores_max = 1.0
        err = np.abs(scores - prev_scores).max() / scores_max
        errors.append(err)
        print("error: %0.6f" % err)
        if err < n * tol:
            break

    return scores, np.asarray(errors)


print("Computing principal eigenvector score using a power iteration method")
t0 = time()
scores, errors = centrality_scores(X, max_iter=100)
print("done in %0.3fs" % (time() - t0))
top_abs_score_indices = np.abs(scores).argsort()[-5:]
pprint([names[i] for i in top_abs_score_indices])

# %%
# Plot results
# ------------

fig, ax = plt.subplots()
ax.semilogy(range(1, len(errors) + 1), errors)
ax.set_xlabel("power iteration")
ax.set_ylabel("convergence error (normalized $\\ell_\\infty$)")
ax.set_title("PageRank power-iteration convergence")
plt.show()

# %%
fig, ax = plt.subplots()
ax.barh([names[i] for i in top_abs_score_indices], scores[top_abs_score_indices])
ax.set_xlabel("PageRank score")
ax.set_title("Wikipedia pages with the highest eigenvector centrality")
plt.tight_layout()
plt.show()
