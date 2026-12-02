# Three-minute presentation script

Five slides, 180 seconds, approximately 367 words. Rehearse at a comfortable pace and advance at the time marks.

## Slide 1: Linear-Space Local Sequence Alignment (0:00–0:20)

My project finds the best matching regions in two biological sequences while reducing the memory needed to recover the alignment. It combines Smith–Waterman local alignment with Hirschberg’s divide-and-conquer reconstruction. The aim is to preserve the exact optimal score while avoiding the full dynamic-programming matrix.

## Slide 2: The memory bottleneck (0:20–0:50)

Smith–Waterman normally stores a score for every pair of sequence positions so it can trace the answer back. For two sequences of length one hundred thousand, that is about ten billion cells, or eighty gigabytes with eight-byte scores alone. That full-matrix figure is a theoretical estimate. Linear space addresses that storage problem, but it does not remove the quadratic amount of computation.

## Slide 3: Recovering the exact local alignment (0:50–1:35)

The implementation first scans the dynamic-programming grid using rolling rows. Along with each score, it carries the coordinates where that path began. The highest score therefore identifies both ends of an optimal local region. Inside that region, Hirschberg finds an optimal global alignment. It computes scores forward to a middle row and backward from the end, finds a compatible split, and recursively reconstructs the two halves. The dynamic-programming workspace follows the shorter sequence, with additional space for the input and returned alignment. Compiled Numba loops preserve the dependency on the left neighbor, which a simple whole-row NumPy update would violate.

## Slide 4: Experimental results (1:35–2:20)

Across 5,970 DNA and protein pairs, the full-matrix baseline, Biopython, and Parasail agreed with the reconstructed optimal scores. Every returned alignment also rescored correctly. For sequences of length 4,096, sampled memory growth was about 0.59 mebibytes for linear space, compared with 128.28 for the full matrix. These measurements subtract the warmed process baseline, and sampling can miss brief peaks. The linear method took about 3.76 times as long. Tests include existing SISY and RIPC references. Lower biological agreement shows that exact optimization still depends on the scoring model.

## Slide 5: Exact alignment with lower memory (2:20–3:00)

The linear version also completed a pair of 100,000-character sequences in 107 seconds, including traceback. This was a single run. The main result is exact local alignment with much less dynamic-programming storage. Reconstruction takes extra score passes, and runtime is still quadratic. The current package supports DNA and protein scoring with linear gaps. A natural extension is affine gaps, where opening a gap costs more than extending it, using a state-aware linear-space reconstruction.

## Preparation

- Say Smith–Waterman as “Smith Waterman” and Hirschberg as “Hirsh-berg.”
- Say O(mn) as “order m times n,” and O(min(m, n)) as “order the shorter sequence length.”
- A mebibyte (MiB) is 1,048,576 bytes. The 80 GB estimate uses decimal gigabytes.
- On the result slide, compare full-matrix memory with linear-space memory.
- The baseline at 100,000 by 100,000 is a calculation. Only the linear implementation completed a full alignment at that size.

## Sources for questions

- Slide 1: Project proposal, pages 2–3. Smith and Waterman, Journal of Molecular Biology 147(1), 195–197 (1981). Hirschberg, Communications of the ACM 18(6), 341–343 (1975).
- Slide 2: Calculated from 8 × (100,000 + 1)² bytes for the full int64 matrix. This is a theoretical baseline estimate, excluding overhead and output.
- Slide 3: src/linear_alignment/core.py and src/linear_alignment/kernels.py. DP workspace excludes encoded input, recursion stack, and returned alignment storage. Total storage is O(m+n).
- Slide 4: results/correctness.json and results/benchmark.json. Reproducible seeds and scoring are in experiments/. Chart uses sampled_rss_delta_bytes / 1,048,576 for synthetic pairs of length 512, 1024, 2048, and 4096. Samples span three full score-and-traceback calls per method in separate processes after JIT warmup and input construction. RSS includes allocator/output effects and sampling may miss short peaks. At 4096: full 128.28125 MiB and median 0.052327625 s, linear 0.59375 MiB and median 0.196783875 s. Time ratio 3.760612. Score agreement does not require identical paths under ties. SISY/RIPC reference agreement is distinct from optimal-score correctness.
- Slide 5: results/benchmark.json: one measured 100,000 × 100,000 synthetic DNA traceback, 107.064 seconds, score 83,638 independently confirmed with Biopython score-only. Sampled RSS growth about 10.9 MiB above the warmed baseline. The full-matrix baseline at this size was not executed. Current gap model charges once per gap symbol. Affine gaps are future work, not an implemented feature.
