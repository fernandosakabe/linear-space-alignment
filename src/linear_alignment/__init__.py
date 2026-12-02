"""Exact Smith-Waterman alignment with full or linear-space traceback."""

from .core import Alignment, Scoring, align, align_full, align_score, score_alignment
from .kernels import NUMBA_AVAILABLE

__all__ = [
    "Alignment", "Scoring", "align", "align_full", "align_score",
    "score_alignment", "NUMBA_AVAILABLE",
]
