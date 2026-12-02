"""Local endpoints followed by Hirschberg global reconstruction."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np

from .kernels import full_matrix, global_row, local_bounds, local_score


@dataclass(frozen=True)
class Alignment:
    score: int
    aligned_a: str
    aligned_b: str
    start_a: int
    end_a: int
    start_b: int
    end_b: int


def _integer(value, name):
    if not isinstance(value, Integral) or isinstance(value, bool):
        raise ValueError(f"{name} must be an integer")
    if abs(int(value)) > 1_000_000_000:
        raise ValueError(f"{name} magnitude must be at most 1,000,000,000")
    return int(value)


@dataclass(frozen=True)
class Scoring:
    """Integer substitution scores and a negative score for each gap symbol."""

    alphabet: str
    matrix: np.ndarray
    gap: int
    name: str = "custom"

    def __post_init__(self):
        gap = _integer(self.gap, "gap")
        if gap >= 0:
            raise ValueError("gap must be negative")
        if not self.alphabet or len(set(self.alphabet)) != len(self.alphabet):
            raise ValueError("alphabet must contain distinct symbols")
        if any(c.isspace() or c == "-" or c != c.upper() for c in self.alphabet):
            raise ValueError("alphabet symbols must be uppercase, non-whitespace, and not '-' ")
        raw = np.asarray(self.matrix)
        if raw.shape != (len(self.alphabet), len(self.alphabet)):
            raise ValueError("substitution matrix shape must match the alphabet")
        if not np.issubdtype(raw.dtype, np.integer):
            raise ValueError("substitution matrix must contain integers")
        if np.any(raw > 1_000_000_000) or np.any(raw < -1_000_000_000):
            raise ValueError("substitution score magnitudes must be at most 1,000,000,000")
        matrix = np.array(raw, dtype=np.int64, order="C", copy=True)
        matrix.flags.writeable = False
        object.__setattr__(self, "matrix", matrix)
        object.__setattr__(self, "gap", gap)

    @classmethod
    def dna(cls, match=2, mismatch=-1, gap=-2):
        match = _integer(match, "match")
        mismatch = _integer(mismatch, "mismatch")
        if match <= 0 or mismatch > 0:
            raise ValueError("DNA match must be positive and mismatch nonpositive")
        matrix = np.full((5, 5), mismatch, dtype=np.int64)
        np.fill_diagonal(matrix, match)
        return cls("ACGTN", matrix, gap, "DNA")

    @classmethod
    def blosum62(cls, gap=-4):
        from Bio.Align import substitution_matrices
        matrix = substitution_matrices.load("BLOSUM62")
        return cls(matrix.alphabet, np.asarray(matrix, dtype=np.int64), gap, "BLOSUM62")


def _prepare(sequence, scoring):
    if not isinstance(sequence, str):
        raise TypeError("sequences must be strings")
    sequence = sequence.upper()
    lookup = {symbol: index for index, symbol in enumerate(scoring.alphabet)}
    invalid = sorted(set(sequence) - set(lookup))
    if invalid:
        raise ValueError(f"unsupported sequence symbol(s): {', '.join(repr(x) for x in invalid)}")
    encoded = np.fromiter((lookup[c] for c in sequence), dtype=np.int64, count=len(sequence))
    return sequence, encoded


def _inputs(seq_a, seq_b, scoring):
    scoring = Scoring.dna() if scoring is None else scoring
    if not isinstance(scoring, Scoring):
        raise TypeError("scoring must be a Scoring instance")
    a, x = _prepare(seq_a, scoring)
    b, y = _prepare(seq_b, scoring)
    largest = max(abs(scoring.gap), int(np.max(np.abs(scoring.matrix))))
    if (len(a) + len(b) + 1) * largest > np.iinfo(np.int64).max:
        raise ValueError("input lengths and scores exceed the int64 score range")
    return a, b, x, y, scoring


def _single_row(a, b, x, y, a0, b0, b1, substitution, gap, chunks_a, chunks_b):
    """Align one symbol to a range, including the all-gap alternative."""
    n = b1 - b0
    best_score = (n + 1) * gap
    best_j = -1
    for j in range(b0, b1):
        value = int(substitution[x[a0], y[j]]) + (n - 1) * gap
        if value > best_score:
            best_score, best_j = value, j
    if best_j < 0:
        chunks_a.extend((a[a0], "-" * n))
        chunks_b.extend(("-", b[b0:b1]))
    else:
        chunks_a.extend(("-" * (best_j - b0), a[a0], "-" * (b1 - best_j - 1)))
        chunks_b.append(b[b0:b1])


def _hirschberg(a, b, x, y, a0, a1, b0, b1, substitution, gap, chunks_a, chunks_b):
    m, n = a1 - a0, b1 - b0
    if m == 0:
        chunks_a.append("-" * n)
        chunks_b.append(b[b0:b1])
        return
    if n == 0:
        chunks_a.append(a[a0:a1])
        chunks_b.append("-" * m)
        return
    if m == 1:
        _single_row(a, b, x, y, a0, b0, b1, substitution, gap, chunks_a, chunks_b)
        return
    middle = a0 + m // 2
    forward = global_row(x, y, a0, middle, b0, b1, substitution, gap, False)
    reverse = global_row(x, y, middle, a1, b0, b1, substitution, gap, True)
    # The reverse slice is a view. Delete every row before either recursive call.
    split = int(np.argmax(forward + reverse[::-1])) + b0
    del forward, reverse
    _hirschberg(a, b, x, y, a0, middle, b0, split, substitution, gap, chunks_a, chunks_b)
    _hirschberg(a, b, x, y, middle, a1, split, b1, substitution, gap, chunks_a, chunks_b)


def align(seq_a, seq_b, scoring=None):
    """Recover an exact local alignment using linear DP storage.

    Coordinates are zero-based, half-open intervals in the original strings.
    Tied optimal paths may differ from those returned by ``align_full``.
    Encoded input and output storage is O(m+n); DP rows use O(min(m,n)).
    """
    a, b, x, y, scoring = _inputs(seq_a, seq_b, scoring)
    swapped = len(b) > len(a)
    substitution = scoring.matrix
    if swapped:
        a, b, x, y = b, a, y, x
        substitution = substitution.T
    score, start_a, end_a, start_b, end_b = map(int, local_bounds(x, y, substitution, scoring.gap))
    chunks_a, chunks_b = [], []
    if score:
        _hirschberg(a, b, x, y, start_a, end_a, start_b, end_b,
                    substitution, scoring.gap, chunks_a, chunks_b)
    aligned_a, aligned_b = "".join(chunks_a), "".join(chunks_b)
    if swapped:
        return Alignment(score, aligned_b, aligned_a, start_b, end_b, start_a, end_a)
    return Alignment(score, aligned_a, aligned_b, start_a, end_a, start_b, end_b)


def align_score(seq_a, seq_b, scoring=None):
    """Compute only the optimal local score using two score rows."""
    a, b, x, y, scoring = _inputs(seq_a, seq_b, scoring)
    if len(b) > len(a):
        return int(local_score(y, x, scoring.matrix.T, scoring.gap))
    return int(local_score(x, y, scoring.matrix, scoring.gap))


def align_full(seq_a, seq_b, scoring=None, *, max_cells=25_000_000):
    """Full int64 matrix baseline; reject oversized allocations by default."""
    a, b, x, y, scoring = _inputs(seq_a, seq_b, scoring)
    if max_cells is not None and (not isinstance(max_cells, Integral) or max_cells < 1):
        raise ValueError("max_cells must be a positive integer or None")
    cells = (len(a) + 1) * (len(b) + 1)
    if max_cells is not None and cells > max_cells:
        raise ValueError(
            f"full matrix needs {cells:,} cells ({cells * 8:,} bytes), "
            f"exceeding max_cells={max_cells:,}; use the linear method"
        )
    matrix, score, i, j = full_matrix(x, y, scoring.matrix, scoring.gap)
    end_a, end_b = int(i), int(j)
    chunks_a, chunks_b = [], []
    while i > 0 and j > 0 and matrix[i, j] > 0:
        value = matrix[i, j]
        if value == matrix[i - 1, j - 1] + scoring.matrix[x[i - 1], y[j - 1]]:
            chunks_a.append(a[i - 1])
            chunks_b.append(b[j - 1])
            i, j = i - 1, j - 1
        elif value == matrix[i - 1, j] + scoring.gap:
            chunks_a.append(a[i - 1])
            chunks_b.append("-")
            i -= 1
        else:
            chunks_a.append("-")
            chunks_b.append(b[j - 1])
            j -= 1
    return Alignment(int(score), "".join(reversed(chunks_a)), "".join(reversed(chunks_b)),
                     int(i), end_a, int(j), end_b)


def score_alignment(aligned_a, aligned_b, scoring=None):
    """Independently rescore gapped strings, charging once per gap symbol."""
    scoring = Scoring.dna() if scoring is None else scoring
    if len(aligned_a) != len(aligned_b):
        raise ValueError("aligned strings must have equal lengths")
    lookup = {symbol: index for index, symbol in enumerate(scoring.alphabet)}
    total = 0
    for a, b in zip(aligned_a.upper(), aligned_b.upper()):
        if a == "-" and b == "-":
            raise ValueError("an alignment column cannot contain two gaps")
        for symbol in (a, b):
            if symbol != "-" and symbol not in lookup:
                raise ValueError(f"unsupported sequence symbol: {symbol!r}")
        total += scoring.gap if a == "-" or b == "-" else int(scoring.matrix[lookup[a], lookup[b]])
    return int(total)
