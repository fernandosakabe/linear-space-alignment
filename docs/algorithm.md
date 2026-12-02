# Algorithm and correctness

The implementation returns one optimal local alignment under an integer substitution matrix and a strictly negative linear gap penalty. It does not enumerate every tied optimum or implement affine gaps.

## Local score and interval recovery

For input sequences `x` and `y`, let `H[i,j]` be the best local score ending at their prefix boundary `(i,j)`:

```text
H[i,j] = max(0,
             H[i-1,j-1] + s(x[i-1], y[j-1]),
             H[i-1,j] + g,
             H[i,j-1] + g)
```

Here `g < 0` and the boundary row and column are zero. The maximum over all cells is the optimal local score. Two score rows suffice because a cell only needs the previous row and the current row's left neighbor.

Along with each score, the forward pass carries the coordinates at which the selected path began. A reset to zero starts a new empty path at the current boundary. A positive diagonal, vertical, or horizontal transition inherits its predecessor's start coordinates. By induction, every stored origin belongs to a path attaining the stored score. Retaining the origin and endpoint of the largest score therefore identifies an optimal local rectangle.

The inner loop is sequential within a row. Numba compiles that loop without changing its dependency order. A Python fallback performs the same recurrence.

## Why global traceback works inside the rectangle

The forward pass establishes a path with the optimal local score `S` from `(i0,j0)` to `(i1,j1)`. A global alignment of `x[i0:i1]` and `y[j0:j1]` can therefore attain at least `S`.

If a global alignment of that rectangle scored more than `S`, it would also be an admissible alignment of two substrings of the original inputs. That would contradict the optimality of the local score. Consequently, the rectangle's global optimum is exactly `S`.

## Hirschberg reconstruction

Split the first substring at its midpoint. Compute a global-alignment score vector for its left half against every prefix of the second substring. Compute the corresponding reverse vector for its right half against every suffix. Choose a column maximizing the sum of the forward and reverse scores.

An optimal global path crosses this midpoint row at some column. The maximum sum equals the optimum for the full rectangle. Recursively solve the two resulting rectangles and concatenate their alignment fragments. Empty and single-character subproblems have direct solutions.

The implementation releases temporary score vectors before descending into the subproblems. It passes index ranges into the encoded sequences, avoiding recursive copies of input substrings.

## Complexity and memory accounting

The local pass visits `m*n` cells. Hirschberg's subproblems have geometrically decreasing total area, so reconstruction also costs `O(m*n)` time. Reconstruction adds work; the exact overhead depends on the size and shape of the chosen local rectangle and is measured rather than assumed to be 2x.

The score and origin vectors use `O(min(m,n))` dynamic-programming storage after orienting the shorter sequence along the row width. Recursive call metadata adds `O(log(max(m,n)))` space. Encoded input sequences and returned alignment fragments require `O(m+n)` storage. Thus total auxiliary space, including these representations, is `O(m+n)`. The full-matrix baseline uses `O(m*n)` score storage.

Peak process RSS also includes Python, NumPy, Numba's compiled code, allocator behavior, input objects, and the result. RSS is not interchangeable with the size of the dynamic-programming arrays. The benchmark reports its measurement protocol and distinguishes theoretical array sizes from measured process memory.

## Ties and independent verification

Different traceback rules can return different optimal alignments. Verification therefore checks the optimal score, re-scores the emitted alignment, and checks that each ungapped output equals the reported input slice. It does not require every implementation to emit the same path.

Biopython and Parasail comparisons use matching substitution scores and matching linear gap costs. An affine-gap library behaves as a linear-gap reference when its opening and extension costs both equal the per-character gap cost under the library's convention.

Biological reference overlap answers a different question: how many residue pairs in a structural reference are recovered by this scoring model? A score-optimal path can disagree with a structural reference. This is a limitation of the model and benchmark interpretation, not sufficient evidence of an implementation defect.

## Sources

- Hirschberg (1975), [A linear space algorithm for computing maximal common subsequences](https://doi.org/10.1145/360825.360861).
- Smith and Waterman (1981), [Identification of common molecular subsequences](https://doi.org/10.1016/0022-2836(81)90087-5).
- Huang and Miller (1991), [A time-efficient, linear-space local similarity algorithm](https://digitalcommons.mtu.edu/michigantech-p/5622/). This project reconstructs one optimum and does not reproduce that paper's full algorithm for multiple non-intersecting alignments.
- Myers and Miller (1988), [Optimal alignments in linear space](https://pubmed.ncbi.nlm.nih.gov/3382986/), the natural affine-gap extension.
