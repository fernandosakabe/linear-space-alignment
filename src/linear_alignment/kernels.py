"""Dependency-safe dynamic-programming kernels, optionally compiled by Numba."""

import numpy as np

try:
    from numba import njit
    NUMBA_AVAILABLE = True
except ImportError:
    NUMBA_AVAILABLE = False

    def njit(*args, **kwargs):
        def decorate(fn):
            return fn
        return decorate


@njit(cache=True)
def local_bounds(x, y, substitution, gap):
    """Carry the start of each optimal path alongside its rolling score."""
    n = len(y)
    previous = np.zeros(n + 1, dtype=np.int64)
    current = np.zeros(n + 1, dtype=np.int64)
    prev_a = np.zeros(n + 1, dtype=np.int64)
    curr_a = np.zeros(n + 1, dtype=np.int64)
    prev_b = np.zeros(n + 1, dtype=np.int64)
    curr_b = np.zeros(n + 1, dtype=np.int64)
    best = 0
    start_a = start_b = end_a = end_b = 0
    for i in range(1, len(x) + 1):
        current[0] = 0
        curr_a[0] = curr_b[0] = 0
        for j in range(1, n + 1):
            value = previous[j - 1] + substitution[x[i - 1], y[j - 1]]
            sa, sb = i - 1, j - 1
            if previous[j - 1] > 0:
                sa, sb = prev_a[j - 1], prev_b[j - 1]
            if previous[j] + gap > value:
                value = previous[j] + gap
                sa, sb = prev_a[j], prev_b[j]
            if current[j - 1] + gap > value:
                value = current[j - 1] + gap
                sa, sb = curr_a[j - 1], curr_b[j - 1]
            if value <= 0:
                value, sa, sb = 0, i, j
            current[j], curr_a[j], curr_b[j] = value, sa, sb
            if value > best:
                best = value
                start_a, start_b, end_a, end_b = sa, sb, i, j
        previous, current = current, previous
        prev_a, curr_a = curr_a, prev_a
        prev_b, curr_b = curr_b, prev_b
    return best, start_a, end_a, start_b, end_b


@njit(cache=True)
def local_score(x, y, substitution, gap):
    previous = np.zeros(len(y) + 1, dtype=np.int64)
    current = np.zeros(len(y) + 1, dtype=np.int64)
    best = 0
    for i in range(1, len(x) + 1):
        current[0] = 0
        for j in range(1, len(y) + 1):
            current[j] = max(
                0,
                previous[j - 1] + substitution[x[i - 1], y[j - 1]],
                previous[j] + gap,
                current[j - 1] + gap,
            )
            best = max(best, current[j])
        previous, current = current, previous
    return best


@njit(cache=True)
def global_row(x, y, a0, a1, b0, b1, substitution, gap, reverse):
    """Return NW scores without constructing sliced or reversed sequences."""
    n = b1 - b0
    previous = np.arange(n + 1, dtype=np.int64) * gap
    current = np.empty(n + 1, dtype=np.int64)
    for i in range(1, a1 - a0 + 1):
        current[0] = i * gap
        xi = a1 - i if reverse else a0 + i - 1
        for j in range(1, n + 1):
            yj = b1 - j if reverse else b0 + j - 1
            current[j] = max(
                previous[j - 1] + substitution[x[xi], y[yj]],
                previous[j] + gap,
                current[j - 1] + gap,
            )
        previous, current = current, previous
    return previous


@njit(cache=True)
def full_matrix(x, y, substitution, gap):
    matrix = np.zeros((len(x) + 1, len(y) + 1), dtype=np.int64)
    best = end_a = end_b = 0
    for i in range(1, len(x) + 1):
        for j in range(1, len(y) + 1):
            value = max(
                0,
                matrix[i - 1, j - 1] + substitution[x[i - 1], y[j - 1]],
                matrix[i - 1, j] + gap,
                matrix[i, j - 1] + gap,
            )
            matrix[i, j] = value
            if value > best:
                best, end_a, end_b = value, i, j
    return matrix, best, end_a, end_b
