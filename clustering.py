import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

from geo import chord_m, ground_m


def complete_linkage_labels(xyz, max_diameter_m):
    """Cluster labels 0..k-1 for points (from geo.to_xyz) by complete linkage cut at max_diameter_m.

    No two points with the same label are more than max_diameter_m apart. Clustering runs
    separately on each group of points connected by chains of links <= max_diameter_m,
    since no cluster can span two such groups; this gives the same result as clustering
    everything at once, without an all-pairs distance matrix. max_diameter_m == 0 puts
    every point in its own cluster. Labels follow the order of the points.
    """
    n = len(xyz)
    labels = np.arange(n)
    if max_diameter_m <= 0 or n < 2:
        return labels
    pairs = cKDTree(xyz).query_pairs(chord_m(max_diameter_m), output_type="ndarray")
    links = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, group_of = connected_components(links, directed=False)
    order = np.argsort(group_of, kind="stable")
    next_label = 0
    for members in np.split(order, np.flatnonzero(np.diff(group_of[order])) + 1):
        if len(members) == 1:
            sub_labels = np.array([1])
        else:
            # Chord distance is a monotonic function of ground distance, so complete
            # linkage builds the same tree and the cut at chord_m(max) is exact
            tree = linkage(pdist(xyz[members]), method="complete")
            sub_labels = fcluster(tree, chord_m(max_diameter_m), criterion="distance")
        labels[members] = next_label + sub_labels - 1
        next_label += sub_labels.max()
    return labels


def medoid(xyz, weights=None):
    """Index of the medoid of the points and their diameter in meters.

    The medoid is the point with the smallest (weighted) total distance to the others.
    """
    distances = ground_m(squareform(pdist(xyz)))
    totals = distances.sum(axis=1) if weights is None else distances @ np.asarray(weights, dtype=float)
    return int(totals.argmin()), float(distances.max())
