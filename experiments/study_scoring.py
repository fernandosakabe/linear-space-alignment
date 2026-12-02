"""One scoring specification shared by every implementation in the study."""
import numpy as np
from Bio.Align import PairwiseAligner
from linear_alignment import Scoring

MATCH = 1
MISMATCH = -1
GAP = -1
DNA_ALPHABET = 'ACGTN'
PROTEIN_ALPHABET = 'ARNDCQEGHILKMFPSTWYVBZX*'
SCORING_METADATA = {
    'match': MATCH,
    'mismatch': MISMATCH,
    'insertion_per_symbol': GAP,
    'deletion_per_symbol': GAP,
    'protein_model': 'identity substitution scores, not BLOSUM62',
}


def scoring(protein=False):
    alphabet = PROTEIN_ALPHABET if protein else DNA_ALPHABET
    matrix = np.full((len(alphabet), len(alphabet)), MISMATCH, dtype=np.int64)
    np.fill_diagonal(matrix, MATCH)
    return Scoring(alphabet, matrix, GAP, 'identity +1/-1; linear gap -1')


def oracle():
    return PairwiseAligner(mode='local', match_score=MATCH,
                          mismatch_score=MISMATCH, open_gap_score=GAP,
                          extend_gap_score=GAP)
