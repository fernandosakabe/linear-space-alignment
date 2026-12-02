"""FASTA command-line interface."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from .core import Scoring, align, align_full, align_score


def read_fasta(path):
    records = []
    name, chunks = None, []
    with Path(path).open(encoding="utf-8") as stream:
        for number, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].strip()
                if not name:
                    raise ValueError(f"{path}:{number}: FASTA header is empty")
                chunks = []
            else:
                if name is None:
                    raise ValueError(f"{path}:{number}: expected a FASTA header before sequence")
                chunks.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def main(argv=None):
    parser = argparse.ArgumentParser(description="Exact local sequence alignment with linear-space traceback.")
    parser.add_argument("fasta", type=Path, help="FASTA with two records, or first single-record FASTA")
    parser.add_argument("second", type=Path, nargs="?", help="second single-record FASTA")
    parser.add_argument("--method", choices=("linear", "full", "score"), default="linear")
    parser.add_argument("--scoring", choices=("dna", "blosum62"), default="dna")
    parser.add_argument("--match", type=int, default=2, help="DNA match score (default: 2)")
    parser.add_argument("--mismatch", type=int, default=-1, help="DNA mismatch score (default: -1)")
    parser.add_argument("--gap", type=int, default=None, help="negative gap score per symbol (DNA: -2, BLOSUM62: -4)")
    parser.add_argument("--max-cells", type=int, default=25_000_000, help="full-matrix allocation limit")
    parser.add_argument("--json", action="store_true", help="emit machine-readable JSON")
    args = parser.parse_args(argv)
    try:
        records = read_fasta(args.fasta)
        if args.second:
            second = read_fasta(args.second)
            if len(records) != 1 or len(second) != 1:
                raise ValueError("each FASTA must contain exactly one record when two paths are supplied")
            records.extend(second)
        if len(records) != 2:
            raise ValueError("provide exactly two FASTA records")
        gap = args.gap if args.gap is not None else (-2 if args.scoring == "dna" else -4)
        scoring = (Scoring.dna(args.match, args.mismatch, gap)
                   if args.scoring == "dna" else Scoring.blosum62(gap))
        seq_a, seq_b = records[0][1], records[1][1]
        if args.method == "score":
            result = {"score": align_score(seq_a, seq_b, scoring)}
        else:
            alignment = (align_full(seq_a, seq_b, scoring, max_cells=args.max_cells)
                         if args.method == "full" else align(seq_a, seq_b, scoring))
            result = asdict(alignment)
        result.update({"sequence_a": records[0][0], "sequence_b": records[1][0],
                       "method": args.method, "scoring": scoring.name, "gap": scoring.gap,
                       "coordinates": "zero-based half-open"})
    except (OSError, ValueError, ImportError) as error:
        parser.error(str(error))
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"Score: {result['score']}")
        if args.method != "score":
            print(f"A [{result['start_a']}:{result['end_a']}] {result['aligned_a']}")
            print(f"B [{result['start_b']}:{result['end_b']}] {result['aligned_b']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
