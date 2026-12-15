# Linear-Space Local Sequence Alignment

An exact Smith–Waterman implementation that reconstructs an optimal local alignment using Hirschberg's divide-and-conquer method. The project compares it with a full-matrix baseline, Biopython, and Parasail, and evaluates real protein reference alignments alongside controlled synthetic inputs.

CS 466 project by Fernando Kenji Sakabe.

[Extended scientific paper](docs/CS466-Sakabe-Extended.pdf) · [Short course report](docs/CS466-Sakabe.pdf) · [LaTeX source](docs/CS466-Sakabe.tex)

## Results

The current study uses **match +1, mismatch -1, insertion -1, and deletion -1** for DNA and proteins. Protein comparisons use identity scores in this rerun rather than BLOSUM62. Settings are shared by every implementation in `experiments/study_scoring.py`.

- **5,970 pairs:** no optimal-score disagreements against the full baseline, Biopython, and the validated Parasail scan backend. Every alignment from the project implementations re-scores correctly.
- **4,096 characters per sequence:** sampled RSS growth of **0.39 MiB** for linear space versus **128.38 MiB** for the full matrix, with **3.94x** the median running time. Calculated DP array bounds are **0.188 MiB** and **128.063 MiB**, respectively.
- **100,000 characters per sequence:** complete linear traceback in **121.32 seconds** in one run, with the optimal score independently confirmed. The full matrix at this size is a theoretical **80.0 GB** allocation and was not run.
- **41 passing package tests**, including exhaustive short cases, randomized comparisons, and CLI checks.

These measurements exclude compilation. Sampled process memory is not the same as algorithm array storage. See the [PDF report](docs/CS466-Sakabe.pdf), [study notes](docs/report.md) and [raw results](results/summary.json) for the protocol, biological results, and limitations.

![Runtime and storage scaling](results/scaling.png)

## Installation

Python 3.10 or newer is required. Use an isolated environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[fast,dev,comparison]'
```

The `fast` extra enables Numba compilation. The package also runs without Numba, but Python loops are suitable only for small examples. Parasail is an optional external comparison and may require a native compiler on platforms without a binary wheel. For the core package and its tests without Parasail, install `'.[fast,dev]'`.

## Command-line examples

```bash
# Recover a DNA alignment using the study scoring.
linear-align examples/dna.fasta --match 1 --mismatch -1 --gap -1

# Emit coordinates and gapped sequences as JSON.
linear-align examples/dna.fasta --match 1 --mismatch -1 --gap -1 --json

# Full-matrix reference under exactly the same scoring model.
linear-align examples/dna.fasta --method full --match 1 --mismatch -1 --gap -1 --json

# Protein alignment with BLOSUM62 and a linear gap cost of -4.
linear-align examples/proteins.fasta --scoring blosum62 --json

# Compute only the optimal score.
linear-align examples/dna.fasta --method score --match 1 --mismatch -1 --gap -1
```

Two separate FASTA paths are also supported, with one record in each. Output coordinates are zero-based, half-open intervals. Different tied optimal paths can have the same score. The CLI defaults remain separate from the explicit study settings. DNA defaults are match `+2`, mismatch `-1`, and gap `-2` per symbol. The DNA alphabet is `ACGTN`; `N` is treated as an ordinary fifth symbol, not a wildcard. Protein scoring uses Biopython's BLOSUM62 alphabet.

The full baseline refuses more than 25,000,000 cells by default. `--max-cells` changes that limit. Increasing it can exhaust memory: the score matrix alone uses eight bytes per cell. The first call to a Numba kernel includes compilation or cache-loading overhead.

## Python API

```python
from linear_alignment import Scoring, align, align_full, score_alignment

scoring = Scoring.dna(match=1, mismatch=-1, gap=-1)
result = align("GGGACGTACCCC", "TTTACGTAGGG", scoring)
assert result.score == align_full("GGGACGTACCCC", "TTTACGTAGGG", scoring).score
assert score_alignment(result.aligned_a, result.aligned_b, scoring) == result.score
print(result)
```

`Scoring` also accepts a custom integer substitution matrix. Scores use int64, and input validation rejects unsupported symbols, invalid gap costs, and score ranges that could overflow.

## Method

1. Run Smith–Waterman with rolling score rows and propagate each selected path's starting coordinates.
2. Keep the start and end boundaries of one highest-scoring local alignment.
3. Reconstruct a global alignment inside that rectangle using Hirschberg's forward and reverse score vectors.

The method takes `O(m*n)` time. Dynamic-programming rows use `O(min(m,n))` space, with logarithmic recursion metadata and `O(m+n)` encoded input/output storage. Total space is linear. Compiled loops preserve the left-neighbor dependency that prevents a naive elementwise NumPy row update.

Read the [algorithm and correctness argument](docs/algorithm.md), [professor feedback explanation](docs/professor-feedback.md), and [experiment report](docs/report.md).

## Validation and reproduction

```bash
python -m pytest
python experiments/fetch_data.py
python experiments/run_study.py
```

The repository includes measured results and figures under `results/`, data provenance under `data/`, and a timed presentation script under `presentation/`. Raw external data are downloaded separately and are excluded from Git. Keep the recorded checksums when reproducing the study.

`requirements-study.txt` records the exact packages used for the study on Python 3.12 and macOS ARM64. It is an environment record, not a cross-platform lock file. The benchmark scripts use POSIX process resource measurements.

Correctness means matching the optimal score and returning a valid alignment that re-scores to that value. Structural reference agreement measures biological fidelity under the chosen scoring model. These are separate tests.


## Scope

This version supports linear gap penalties and returns one optimum. Affine gaps using Myers–Miller, multiple local alignments, and statistical significance calibration are future work. Linear storage does not remove quadratic running time. Results describe the recorded machine, selected datasets, scoring parameters, and measurement protocol; they are not a claim that this educational implementation outperforms production alignment libraries.

## References

- Hirschberg (1975), [A linear space algorithm for computing maximal common subsequences](https://doi.org/10.1145/360825.360861).
- Smith and Waterman (1981), [Identification of common molecular subsequences](https://doi.org/10.1016/0022-2836(81)90087-5).
- Huang and Miller (1991), [A time-efficient, linear-space local similarity algorithm](https://digitalcommons.mtu.edu/michigantech-p/5622/).
- Myers and Miller (1988), [Optimal alignments in linear space](https://pubmed.ncbi.nlm.nih.gov/3382986/).
- [Biopython PairwiseAligner documentation](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html).
- Daily (2016), [Parasail](https://doi.org/10.1186/s12859-016-0930-z).
