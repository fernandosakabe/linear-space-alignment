# Three-minute presentation script

Five slides, 180 seconds, approximately 372 words. Rehearse at a comfortable pace and advance at the time marks.

## Slide 1: Linear-Space Local Sequence Alignment (0:00–0:20)

My project finds the best matching regions in two biological sequences while reducing the memory needed to recover the alignment. It combines Smith–Waterman local alignment with Hirschberg’s divide-and-conquer reconstruction. The aim is to preserve the exact optimal score while avoiding the full dynamic-programming matrix.

## Slide 2: The memory bottleneck (0:20–0:50)

Smith–Waterman normally stores a score for every pair of sequence positions so it can trace the answer back. For two sequences of length one hundred thousand, that is about ten billion cells, or eighty gigabytes with eight-byte scores alone. That full-matrix figure is a theoretical estimate. Linear space addresses that storage problem, but it does not remove the quadratic amount of computation.

## Slide 3: Recovering the exact local alignment (0:50–1:35)

The implementation first scans the dynamic-programming grid using rolling rows. Along with each score, it carries the coordinates where that path began. The highest score therefore identifies both ends of an optimal local region. Inside that region, Hirschberg finds an optimal global alignment. It computes scores forward to a middle row and backward from the end, finds a compatible split, and recursively reconstructs the two halves. The dynamic-programming workspace follows the shorter sequence, with additional space for the input and returned alignment. Compiled Numba loops preserve the dependency on the left neighbor, which a simple whole-row NumPy update would violate.

## Slide 4: Experimental results (1:35–2:20)

I used plus one for a match and minus one for a mismatch or each gap character, for both DNA and proteins. Across 5,970 pairs, both project implementations matched Biopython and Parasail scores, and their alignments rescored correctly. At length 4,096, sampled memory growth was 0.39 mebibytes for linear space versus 128.38 for the full matrix. The linear method took 3.94 times as long. These are increases above warmed process baselines, and sampling can miss brief peaks. Structural agreement fell with identity scoring, showing that an exact score does not guarantee biological accuracy.

## Slide 5: Exact alignment with lower memory (2:20–3:00)

The linear version also completed a pair of 100,000-character sequences in 121 seconds, including traceback. This was a single run, with the score independently confirmed. The main result is exact local alignment with much less dynamic-programming storage. Reconstruction takes extra score passes, and runtime is still quadratic. The current study uses linear gaps. A natural extension is affine gaps, where opening a gap costs more than extending it, using a state-aware linear-space reconstruction.

## Preparation

- The current study uses match +1, mismatch -1, and gap -1 for DNA and proteins. Protein results no longer use BLOSUM62.
- MiB means mebibytes. RSS growth measures additional sampled process memory, not total memory.
- The full matrix at 100,000 characters is a calculated estimate. Only the linear method completed full traceback at that size.

## Sources for questions

- Slide 1: Project proposal, pages 2–3. Smith and Waterman, Journal of Molecular Biology 147(1), 195–197 (1981). Hirschberg, Communications of the ACM 18(6), 341–343 (1975).
- Slide 2: Calculated from 8 × (100,000 + 1)² bytes for the full int64 matrix. This is a theoretical baseline estimate, excluding overhead and output.
- Slide 3: src/linear_alignment/core.py and src/linear_alignment/kernels.py. DP workspace excludes encoded input, recursion stack, and returned alignment storage. Total storage is O(m+n).
- Slide 4: results/correctness.json, results/benchmark.json, and experiments/study_scoring.py. Match +1, mismatch -1, and gap -1 for all experiments, including identity-scored proteins. Three repetitions of full traceback at each short size, excluding JIT warmup. At n=4096: full 128.375000 MiB sampled RSS increase and 0.054587625 s median; linear 0.390625 MiB and 0.215069458 s. Biopython 0.372543 s and 20.843750 MiB increase; Parasail 0.024956 s and 64.140625 MiB increase. Total process peaks differ from RSS increases. Sampling includes rescoring and cleanup. SISY linear mean recall 3.52%, RIPC 21.01%. Score checks do not require identical tied paths.
- Slide 5: results/benchmark.json: one measured 100,000-by-100,000 synthetic DNA traceback, 121.321 seconds, score 33,493 independently confirmed with Biopython score-only. Scoring: match +1, mismatch -1, insertion -1, deletion -1. Sampled RSS increase 11.562 MiB above warmed baseline. Full matrix at this size was not executed. Affine gaps remain future work.
