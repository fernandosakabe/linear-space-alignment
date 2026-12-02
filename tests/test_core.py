"""Correctness checks compare scores and validate paths, allowing optimal ties."""

from itertools import product
import random

from Bio.Align import PairwiseAligner, substitution_matrices
import numpy as np
import pytest

from linear_alignment import Alignment, Scoring, align, align_full, align_score, score_alignment


def assert_path(result, a, b, scoring):
    assert len(result.aligned_a) == len(result.aligned_b)
    assert 0 <= result.start_a <= result.end_a <= len(a)
    assert 0 <= result.start_b <= result.end_b <= len(b)
    assert result.aligned_a.replace("-", "") == a.upper()[result.start_a:result.end_a]
    assert result.aligned_b.replace("-", "") == b.upper()[result.start_b:result.end_b]
    assert score_alignment(result.aligned_a, result.aligned_b, scoring) == result.score
    if result.score == 0:
        assert result == Alignment(0, "", "", 0, 0, 0, 0)


def oracle(scoring):
    tool = PairwiseAligner(mode="local")
    tool.substitution_matrix = substitution_matrices.Array(scoring.alphabet, dims=2, data=scoring.matrix)
    tool.open_gap_score = scoring.gap
    tool.extend_gap_score = scoring.gap
    return tool


@pytest.mark.parametrize("a,b", [
    ("", ""), ("", "ACGT"), ("ACGT", ""), ("A", "T"),
    ("A", "A"), ("AAAA", "AA"), ("ACACAC", "CACACA"),
    ("GGGACGTTGACCTAAA", "TTTACGTCGACCTCCC"),
    ("acgt", "ACGT"), ("NNNN", "NN"),
    ("A" * 150, "TA"), ("TA", "A" * 150),
])
def test_edge_cases(a, b):
    scoring = Scoring.dna()
    first, second = align(a, b, scoring), align_full(a, b, scoring)
    assert first.score == second.score == align_score(a, b, scoring)
    for result in (first, second):
        assert_path(result, a, b, scoring)


@pytest.mark.parametrize("gap", [-1, -2, -5])
def test_exhaustive_binary_sequences(gap):
    strings = ["".join(chars) for n in range(5) for chars in product("AC", repeat=n)]
    scoring = Scoring.dna(match=2, mismatch=-3, gap=gap)
    reference = oracle(scoring)
    for a in strings:
        for b in strings:
            expected = int(reference.score(a, b)) if a and b else 0
            linear, full = align(a, b, scoring), align_full(a, b, scoring)
            assert linear.score == full.score == expected
            assert_path(linear, a, b, scoring)
            assert_path(full, a, b, scoring)


def test_randomized_dna_against_biopython():
    rng = random.Random(20261130)
    configurations = [Scoring.dna(2, -1, -2), Scoring.dna(3, -8, -1), Scoring.dna(5, 0, -4)]
    for scoring in configurations:
        reference = oracle(scoring)
        for _ in range(400):
            a = "".join(rng.choices("ACGT", k=rng.randrange(1, 90)))
            b = "".join(rng.choices("ACGT", k=rng.randrange(1, 90)))
            expected = int(reference.score(a, b))
            linear, full = align(a, b, scoring), align_full(a, b, scoring)
            assert linear.score == full.score == align_score(a, b, scoring) == expected
            assert_path(linear, a, b, scoring)
            assert_path(full, a, b, scoring)


def test_blosum62_against_biopython():
    rng = random.Random(466)
    scoring = Scoring.blosum62(gap=-4)
    reference = oracle(scoring)
    for _ in range(300):
        a = "".join(rng.choices("ARNDCQEGHILKMFPSTWYV", k=rng.randrange(1, 75)))
        b = "".join(rng.choices("ARNDCQEGHILKMFPSTWYV", k=rng.randrange(1, 75)))
        linear, full = align(a, b, scoring), align_full(a, b, scoring)
        assert linear.score == full.score == int(reference.score(a, b))
        assert_path(linear, a, b, scoring)


def test_asymmetric_matrix_when_inputs_swap():
    scoring = Scoring("AC", np.array([[3, 2], [-5, 4]], dtype=np.int64), -1)
    reference = oracle(scoring)
    for a, b in [("AC", "CCCCACCC"), ("CAACCCCA", "CC"), ("CA", "AACCCA")]:
        result = align(a, b, scoring)
        assert result.score == align_full(a, b, scoring).score == int(reference.score(a, b))
        assert_path(result, a, b, scoring)


def test_all_negative_custom_scores_and_single_symbol_inputs():
    negative = Scoring("AC", np.array([[-2, -3], [-4, -1]], dtype=np.int64), -2)
    assert align("ACC", "CAAAC", negative) == Alignment(0, "", "", 0, 0, 0, 0)
    assert align_full("ACC", "CAAAC", negative).score == 0
    scoring = Scoring.dna(match=2, mismatch=0, gap=-1)
    for a, b in [("A", "C" * 2000 + "A"), ("C" * 2000 + "A", "A")]:
        result = align(a, b, scoring)
        assert result.score == 2
        assert_path(result, a, b, scoring)


def test_planted_exact_region():
    a, b = "TTTACGACGACGAAA", "CCCACGACGACGGGG"
    scoring = Scoring.dna(match=3, mismatch=-10, gap=-10)
    result = align(a, b, scoring)
    assert result == Alignment(27, "ACGACGACG", "ACGACGACG", 3, 12, 3, 12)


def test_full_matrix_limit():
    with pytest.raises(ValueError, match="exceeding max_cells"):
        align_full("A" * 100, "A" * 100, max_cells=100)
    assert align_full("A", "A", max_cells=4).score == 2
    for invalid in (0, -1, 2.5):
        with pytest.raises(ValueError):
            align_full("A", "A", max_cells=invalid)


@pytest.mark.parametrize("bad", ["AX", "A-C", "A C", "A\nC", "é"])
def test_invalid_sequence_symbols(bad):
    with pytest.raises(ValueError, match="unsupported"):
        align(bad, "A")


@pytest.mark.parametrize("kwargs", [{"gap": 0}, {"gap": 1}, {"match": 0}, {"mismatch": 1}, {"gap": -1.5}, {"match": True}])
def test_invalid_scoring(kwargs):
    with pytest.raises(ValueError):
        Scoring.dna(**kwargs)


def test_rescoring_validation():
    with pytest.raises(ValueError, match="equal lengths"):
        score_alignment("A", "")
    with pytest.raises(ValueError, match="two gaps"):
        score_alignment("-", "-")
    with pytest.raises(ValueError, match="unsupported"):
        score_alignment("?", "-")
    assert score_alignment("A-C", "ATC") == 2


def test_custom_matrix_validation():
    with pytest.raises(ValueError):
        Scoring("AA", np.eye(2, dtype=np.int64), -1)
    with pytest.raises(ValueError):
        Scoring("AC", np.eye(3, dtype=np.int64), -1)
    with pytest.raises(ValueError):
        Scoring("AC", np.eye(2), -1)
    original = np.array([[2, -1], [-1, 2]])
    scoring = Scoring("AC", original, -2)
    original[0, 0] = 100
    assert scoring.matrix[0, 0] == 2
    with pytest.raises(ValueError):
        scoring.matrix[0, 0] = 100
