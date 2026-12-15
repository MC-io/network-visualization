"""Doubly constrained gravity model with an exponential deterrence, balanced by Furness (IPF).

T_ij = a_i b_j P_i A_j exp(-beta c_ij), with a_i, b_j such that every row sums to P_i and
every column to A_j (Wilson, 1970; Ortuzar & Willumsen, 2011, ch. 5). beta can be given,
set by the placeholder rule ln 2 / median cost, or calibrated so the mean trip cost matches
a target (Hyman, 1969; here by bisection, since the mean cost falls as beta grows).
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


def gravity(productions, attractions, cost, beta, tolerance=1e-9):
    return furness(productions, attractions, np.exp(-beta * cost), tolerance)


def mean_cost(matrix, cost):
    return float((matrix * cost).sum() / matrix.sum())


def calibrate_beta(productions, attractions, cost, target_mean, low=1e-4, high=0.5, steps=60):
    """The beta whose balanced matrix has mean trip cost target_mean (bisection on log beta)."""
    def mean_at(beta):
        return mean_cost(gravity(productions, attractions, cost, beta)[0], cost)

    if not mean_at(high) <= target_mean <= mean_at(low):
        raise ValueError(
            f"target mean cost {target_mean} min is outside what beta in [{low}, {high}] can give "
            f"({mean_at(high):.1f} to {mean_at(low):.1f} min)"
        )
    lo, hi = math.log(low), math.log(high)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if mean_at(math.exp(mid)) > target_mean:
            lo = mid  # trips still too long: deter more
        else:
            hi = mid
    return math.exp((lo + hi) / 2)


def weighted_median(values, weights):
    order = np.argsort(values, kind="stable")
    values, weights = np.asarray(values)[order], np.asarray(weights)[order]
    cumulative = np.cumsum(weights)
    return float(values[np.searchsorted(cumulative, cumulative[-1] / 2)])


def cost_histogram(matrix, cost, bin_min):
    """Share of trips per cost band [0, bin_min), [bin_min, 2 bin_min), ..."""
    top = math.ceil(cost.max() / bin_min) * bin_min
    edges = np.arange(0, top + bin_min, bin_min)
    shares, _ = np.histogram(cost, bins=edges, weights=matrix)
    shares = shares / matrix.sum()
    return [{"from_min": float(edges[k]), "to_min": float(edges[k + 1]), "share": round(float(s), 4)} for k, s in enumerate(shares)]
