# What the professor's feedback means

The professor considers the proposal strong. The comment identifies implementation risks and suggests a more defensible experimental design. It does not reject the project. The exported proposal uses a zero-point rubric (0 / 0), so that display alone is not a failing numerical grade.

## 1. A whole NumPy row cannot be updated independently

Smith–Waterman computes

```text
H[i,j] = max(0,
             H[i-1,j-1] + substitution(x[i-1], y[j-1]),
             H[i-1,j] + gap,
             H[i,j-1] + gap)
```

The last term uses the newly computed cell immediately to the left. A single elementwise NumPy expression using an old row would lose this dependency and could return the wrong score. NumPy is useful for storage, but does not automatically make this recurrence parallel.

The suggested alternatives are all valid ways to respect the dependencies: process anti-diagonals, derive a prefix-maximum scan for linear gaps, or compile ordinary loops with Numba. This project uses Numba loops, with a Python fallback. That is a direct response to the comment.

## 2. The full-matrix baseline needs a size limit

Two sequences of length 100,000 require 10,000,200,001 cells including the boundary row and column. An int64 score matrix alone needs about 80.0 decimal GB (74.5 GiB). Extra traceback storage and process overhead would add more.

The professor is saying to run the baseline only where it fits in memory, then clearly label larger matrix sizes as estimates. Running out of memory is not an informative benchmark. Linear space reduces storage but leaves quadratic running time, so it does not make arbitrarily long sequence pairs cheap.

## 3. Use existing reference alignments before making simulated examples

A planted shared substring is useful because its construction is known. It is still an artificial test. Published biological benchmarks contain real sequences with independent reference alignments, and provide evidence a custom generator cannot.

The experiments therefore distinguish implementation correctness (optimal scores agree), controlled scaling (seeded synthetic pairs), and biological agreement (residue-pair overlap with reference alignments). A structurally derived reference need not be the optimum for the chosen substitution matrix and linear gap penalty. Low overlap can reflect the scoring model, not a programming error.

## 4. Affine gaps are a possible extension

A linear gap penalty charges the same amount for each missing residue. An affine penalty charges a gap-opening cost plus a usually smaller extension cost, so one long gap can cost less than several short ones.

Affine gaps require additional dynamic-programming states and careful handling of a gap crossing a recursive split. Myers–Miller gives a linear-space approach to that problem. It is a natural follow-up, rather than a request to quietly change the baseline scoring model. This implementation explicitly supports linear gaps only.

## How to explain the response aloud

“The feedback helped me make the implementation and experiments more realistic. I used compiled loops to preserve the left-to-right dependency, limited the full matrix to sizes that fit in memory, and separated synthetic scaling tests from biological reference tests. Affine gaps remain a future extension.”

## References

- Professor's comment on the supplied CS 466 proposal export, page 1.
- Myers and Miller (1988), [Optimal alignments in linear space](https://pubmed.ncbi.nlm.nih.gov/3382986/).
- Huang and Miller (1991), [A time-efficient, linear-space local similarity algorithm](https://digitalcommons.mtu.edu/michigantech-p/5622/).
