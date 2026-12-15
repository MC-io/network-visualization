"""Doubly constrained gravity model with an exponential deterrence, balanced by Furness (IPF).

T_ij = a_i b_j P_i A_j exp(-beta c_ij), with a_i, b_j such that every row sums to P_i and
every column to A_j (Wilson, 1970; Ortuzar & Willumsen, 2011, ch. 5). beta can be given,
set by the placeholder rule ln 2 / median cost, or calibrated so a trip statistic (mean
time, mean distance) matches a target (Hyman, 1969; here by bisection, since such a
statistic is monotonic in beta).
"""

import math

import numpy as np


def furness(productions, attractions, deterrence, tolerance=1e-9, max_iterations=10_000):
    """T_ij = r_i f_ij c_j with every row summing to P_i and every column to A_j.

    This is the doubly constrained model with r_i = a_i P_i and c_j = b_j A_j. Attractions
    are first scaled to the productions' total. Returns (matrix, iterations, largest
    relative row or column error).
    """
    p = np.asarray(productions, dtype=float)
    a = np.asarray(attractions, dtype=float) * (p.sum() / np.sum(attractions))
    f = np.asarray(deterrence, dtype=float)
    if ((p > 0) & (f @ (a > 0).astype(float) == 0)).any():
        raise ValueError("a zone produces trips but can reach no zone that attracts any")
    # Scaling a row of f is absorbed by its row factor, so the balanced matrix is the same;
    # it keeps the factors in range when beta is large
    f = f / f.max(axis=1, keepdims=True)
    col = (a > 0).astype(float)
    error = math.inf
    for iteration in range(1, max_iterations + 1):
        row = np.divide(p, f @ col, out=np.zeros_like(p), where=p > 0)
        col = np.divide(a, f.T @ row, out=np.zeros_like(a), where=a > 0)
        t = row[:, None] * f * col[None, :]
        error = max(_relative_error(t.sum(axis=1), p), _relative_error(t.sum(axis=0), a))
        if error < tolerance:
            return t, iteration, error
    return t, max_iterations, error


def _relative_error(got, want):
    mask = want > 0
    return float(np.max(np.abs(got[mask] - want[mask]) / want[mask])) if mask.any() else 0.0


def mean_of(matrix, values):
    """Trip-weighted mean of values (a cost or distance matrix)."""
    return float((matrix * values).sum() / matrix.sum())


def calibrate(statistic, target, low=1e-4, high=0.5, steps=60):
    """The beta in [low, high] at which statistic(beta) equals target, by bisection on log beta.

    statistic must be monotonic in beta (a mean trip time or distance falls as beta grows;
    a share of short trips rises).
    """
    s_low, s_high = statistic(low), statistic(high)
    if not min(s_low, s_high) <= target <= max(s_low, s_high):
        raise ValueError(
            f"target {target:g} is outside what beta in [{low}, {high}] gives ({s_low:.4g} to {s_high:.4g})"
        )
    rising = s_high > s_low
    lo, hi = math.log(low), math.log(high)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if (statistic(math.exp(mid)) < target) == rising:
            lo = mid
        else:
            hi = mid
    return math.exp((lo + hi) / 2)


def weighted_median(values, weights):
    order = np.argsort(values, kind="stable")
    values, weights = np.asarray(values)[order], np.asarray(weights)[order]
    cumulative = np.cumsum(weights)
    return float(values[np.searchsorted(cumulative, cumulative[-1] / 2)])


def histogram(matrix, values, width):
    """Share of trips per band of values: [0, width), [width, 2 width), ..."""
    top = max(math.ceil(values.max() / width), 1) * width
    edges = np.arange(0, top + width, width)
    shares, _ = np.histogram(values, bins=edges, weights=matrix)
    shares = shares / matrix.sum()
    return [{"from": float(edges[k]), "to": float(edges[k + 1]), "share": round(float(s), 4)} for k, s in enumerate(shares)]
