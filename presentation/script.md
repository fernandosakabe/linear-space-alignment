# Three-minute presentation script

Five black-and-white slides. The spoken sections total approximately 361 words; allow three minutes with rehearsal. Optional explanations are for preparation and questions, not part of the timed speech.

## Slide 1: Linear-Space Local Sequence Alignment (0:00–0:20)

### Say this

This project finds the best matching regions inside two biological sequences. A match earns one point; a mismatch, insertion, or deletion loses one point. Smith–Waterman finds the highest-scoring local region, and Hirschberg reconstructs its alignment while keeping memory small.

### Optional explanation / questions

- Local alignment means we may ignore unrelated prefixes and suffixes. For example, TTACGTGG and CCACGTAA contain the shared local region ACGT; aligning that region gives four matches and score 4.

- A linear gap charges once per missing character: a three-character insertion costs −3. Insertions and deletions receive the same penalty. The rerun uses identity scoring for proteins as well as DNA; it does not use BLOSUM62.

- The output contains the score, start/end coordinates in both sequences, and the two aligned strings. Coordinates are zero-based and half-open: [2, 6) includes positions 2, 3, 4, and 5.

## Slide 2: The memory bottleneck (0:20–0:50)

### Say this

Each matrix cell chooses the best of four options: restart at zero, match or mismatch diagonally, or insert a gap from above or the left. The usual traceback stores the whole matrix. Two sequences of one hundred thousand characters need about ten billion cells: eighty gigabytes for eight-byte scores alone. That is a calculated estimate. My implementation keeps only two score rows, but still performs quadratic computation.

### Optional explanation / questions

- The recurrence is H(i,j) = max(0, H(i−1,j−1)+s, H(i−1,j)−1, H(i,j−1)−1), where s is +1 for equal characters and −1 otherwise. Diagonal consumes one character from each sequence; vertical or horizontal consumes one character and creates a gap.

- Zero lets a local alignment restart when continuing would not help. In a stored matrix, ordinary traceback starts at a highest-scoring cell and follows predecessor choices until a zero.

- The full score array needs 8 × (m+1) × (n+1) bytes. At m=n=100,000 this is 80,001,600,008 bytes, about 80 GB or 74.5 GiB, before overhead. This large full matrix was not allocated.

- Linear-space DP workspace grows with the shorter sequence: O(min(m,n)). Encoded inputs and returned alignment add O(m+n) storage. Runtime remains O(mn); doubling both lengths gives roughly four times as many DP cells.

## Slide 3: Recovering the exact local alignment (0:50–1:45)

### Say this

Each active cell also carries one starting-coordinate pair for its selected path. Separately, I save the best score and its start and end. I cannot keep only that best path, because another active path may win later. After a row is complete, the older row can be reused: the needed starts have already been copied forward. Once the scan finishes, Hirschberg reconstructs the winning region. Forward and backward scores identify where an optimal path crosses a middle row. I release those score arrays, reconstruct each half, and join the answers. Numba compiles the loops while preserving their left-to-right dependency. A naive whole-row NumPy update would use stale left-neighbor values.

### Optional explanation / questions

- Store one chosen start per active cell, not every possible start or every complete path. At the same cell, a lower-scoring path cannot beat a higher-scoring path after an identical continuation under this scoring model. If paths tie, one representative is enough to return one optimum.

- The implementation uses six rolling integer arrays: previous/current scores, previous/current start row, and previous/current start column. The separate best-so-far record contains one score and four boundary coordinates.

- When a positive predecessor wins, copy its start coordinates. When the score resets to zero, reset the start to the current boundary. A new positive diagonal path starts at the preceding boundary. Update the saved best boundaries only when the score strictly improves; ties keep an already found optimum.

- Do not discard an active path merely because its score is below the global best. It is at a different position and may have a different, better continuation. Reuse the older row only after finishing the current row; the current row then becomes the previous row for the next iteration.

- For Hirschberg, split one sequence at its middle. Compute prefix scores F[j] and suffix scores B[j] for all positions j in the other sequence. Choose j maximizing F[j]+B[j], with suffix indices mapped to the same boundary. Release F and B before recursing. Small base cases produce alignment characters directly; concatenate the two answers.

- Hirschberg runs global alignment only inside the selected local rectangle. It does not restart at zero during reconstruction. A different tied alignment is acceptable if its score is optimal and its emitted characters and intervals validate.

- NumPy provides array storage. Numba compiles the sequential loops. Each current-row value needs the newly computed cell immediately to its left, so replacing the loop with a naive array-wide expression changes the dependency.

## Slide 4: Correctness, speed, and memory (1:45–2:30)

### Say this

Across 5,970 pairs, both project implementations matched Biopython and Parasail scores. Returned project alignments also rescored correctly. At length 4,096, my linear method took 215 milliseconds and added about 0.39 mebibytes of sampled memory. The full matrix took 55 milliseconds and added 128 mebibytes. Biopython took 373 milliseconds; Parasail took 25. So my method was faster than Biopython here, but slower than Parasail and the full matrix. These are warmed, full-traceback benchmarks. Memory figures measure growth above baseline, not total process memory.

### Optional explanation / questions

- The 5,970 checks include 2,000 random DNA pairs, 500 planted DNA pairs, 500 random protein pairs, 130 structural-reference pairs, and 2,840 SCOP domain pairs. Reference sets include 107 SISY and 23 RIPC pairs. Matching scores establishes computational agreement; structural references assess biological agreement.

- At n=4,096, median full-traceback times over three runs were: full matrix 0.054588 s; linear space 0.215069 s; Biopython 0.372543 s; Parasail 0.024956 s. The linear method took 3.94 times the full-matrix time, was about 1.73 times faster than Biopython, and took about 8.62 times the Parasail time in this benchmark.

- Sampled memory growth above warmed baseline was: full 128.375 MiB; linear 0.390625 MiB; Biopython 20.843750 MiB; Parasail 64.140625 MiB. MiB means 1,048,576 bytes. RSS is resident set size: process memory resident in RAM.

- Total sampled peak RSS was approximately 245.61 MiB full, 118.09 MiB linear, 107.03 MiB Biopython, and 149.95 MiB Parasail. Thus the linear implementation had the smallest additional growth here, but Biopython had the lowest total peak. Do not confuse these two comparisons.

- RSS was sampled every two milliseconds and can miss short-lived peaks. The measurement includes rescoring and cleanup. JIT compilation and imports were warmed before the measured workload. These numbers describe this machine, input, and configuration; they are not universal library rankings.

- Biopython is a Python biology toolkit with a compiled alignment implementation. Parasail is an optimized alignment library; this study uses its sw_scan_32 backend. Comparing full traceback avoids treating a score-only result as if it returned an alignment.

## Slide 5: Exact alignment with lower memory (2:30–3:00)

### Say this

The linear method completed two one-hundred-thousand-character sequences in 121 seconds, including traceback. This was one run, with an independently confirmed score. The tradeoff is lower memory with extra reconstruction work. Biological reference tests also showed that the best mathematical score does not necessarily give the best biological alignment. This version supports linear gaps. Affine gaps, with separate opening and extension costs, are future work.

### Optional explanation / questions

- The 100,000-by-100,000 run took 121.321 seconds, returned score 33,493, and added 11.5625 MiB of sampled RSS. Biopython independently confirmed the score using score-only mode; that is a correctness cross-check, not an equivalent traceback timing.

- With the new +1/−1 identity scoring, linear-method mean structural recall was 3.52% on SISY and 21.01% on RIPC. Recall measures how many reference-aligned residue pairs were recovered. Weak recall can coexist with an exact optimum because the scoring rule may be a poor biological model.

- This implementation returns one optimal alignment, not all tied alignments. Full-matrix runs have a size guard. The large full-matrix memory figure is an estimate; the large linear run is measured.

- Affine gaps would charge a gap-opening cost plus an extension cost for additional characters. They require separate match/insertion/deletion states and a state-aware reconstruction, so they are not implemented by simply changing one constant.

## Sources and measurement notes

- Slide 1: Project proposal, pages 2–3. Smith and Waterman, Journal of Molecular Biology 147(1), 195–197 (1981). Hirschberg, Communications of the ACM 18(6), 341–343 (1975).

- Slide 2: Calculated from 8 × (100,000 + 1)² bytes for the full int64 matrix. This is a theoretical baseline estimate, excluding overhead and output.

- Slide 3: src/linear_alignment/core.py and src/linear_alignment/kernels.py. DP workspace excludes encoded input, recursion stack, and returned alignment storage. Total storage is O(m+n).

- Slide 4: results/correctness.json, results/benchmark.json, and experiments/study_scoring.py. Match +1, mismatch -1, and gap -1 for all experiments, including identity-scored proteins. Three repetitions of full traceback at each short size, excluding JIT warmup. At n=4096: full 128.375000 MiB sampled RSS increase and 0.054587625 s median; linear 0.390625 MiB and 0.215069458 s. Biopython 0.372543 s and 20.843750 MiB increase; Parasail 0.024956 s and 64.140625 MiB increase. Total process peaks differ from RSS increases. Sampling includes rescoring and cleanup. SISY linear mean recall 3.52%, RIPC 21.01%. Score checks do not require identical tied paths.

- Slide 5: results/benchmark.json: one measured 100,000-by-100,000 synthetic DNA traceback, 121.321 seconds, score 33,493 independently confirmed with Biopython score-only. Scoring: match +1, mismatch -1, insertion -1, deletion -1. Sampled RSS increase 11.562 MiB above warmed baseline. Full matrix at this size was not executed. Affine gaps remain future work.
