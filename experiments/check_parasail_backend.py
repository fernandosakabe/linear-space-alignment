"""Record an observed Parasail backend discrepancy without assuming it persists.

Run this on each machine before selecting a Parasail implementation for comparison.
The output records scores even if every backend agrees on a different installation.
"""

from __future__ import annotations

import json
from pathlib import Path
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import Bio
from Bio.Align import PairwiseAligner
import parasail

from linear_alignment import align, align_full


SEQUENCE_A = "GCCATAAAGTTGTGGATATTTAGTAGTACTCACACTTGTATTCAAACCCGACGCCAATTCTGATAGCACTCAGAAGTCCCTTATACCTTC"
SEQUENCE_B = "TACCGAGAAGCCGATGGCCGTAAGCCGAGTTAGAGAAGCGAATGATTTTTAATGATAGATGGTTTGATCAGAGCAGAAGTC"


def main():
    matrix = parasail.matrix_create("ACGT", 2, -1)
    oracle = PairwiseAligner(mode="local", match_score=2, mismatch_score=-1,
                            open_gap_score=-2, extend_gap_score=-2)
    reference = int(oracle.score(SEQUENCE_A, SEQUENCE_B))
    scores = {
        "biopython": reference,
        "linear_alignment": align(SEQUENCE_A, SEQUENCE_B).score,
        "full_matrix": align_full(SEQUENCE_A, SEQUENCE_B).score,
    }
    kernels = {}
    for name in ("sw", "sw_scan_32", "sw_striped_32", "sw_striped_16", "sw_diag_32",
                 "sw_trace_scan_32", "sw_trace_striped_32", "sw_trace_diag_32"):
        function = getattr(parasail, name, None)
        if function is None:
            kernels[name] = {"available": False}
            continue
        try:
            result = function(SEQUENCE_A, SEQUENCE_B, 2, 2, matrix)
            kernels[name] = {"available": True, "score": int(result.score),
                             "saturated": bool(result.saturated),
                             "matches_reference": int(result.score) == reference}
        except Exception as error:
            kernels[name] = {"available": True, "error": str(error)}
    report = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "parasail": parasail.__version__,
        "biopython": Bio.__version__,
        "sequence_a": SEQUENCE_A,
        "sequence_b": SEQUENCE_B,
        "scoring": {"match": 2, "mismatch": -1, "gap_per_symbol": -2,
                    "parasail_open": 2, "parasail_extend": 2},
        "reference_scores": scores,
        "kernels": kernels,
        "interpretation": (
            "This is a diagnostic of the installed build on this platform. "
            "It does not establish behavior on other builds or architectures. "
            "The benchmark uses sw_scan_32, separately validated on the full correctness set."
        ),
    }
    destination = ROOT / "results" / "parasail_backend_check.json"
    destination.parent.mkdir(exist_ok=True)
    destination.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
