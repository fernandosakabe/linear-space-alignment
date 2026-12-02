# Linear-Space Local Sequence Alignment

Fernando Kenji Sakabe · CS 466

Study rerun: 2026-12-02. Match +1, mismatch -1, insertion -1, deletion -1 for both DNA and proteins.

## Research question

Can an implementation recover an exact Smith–Waterman local alignment while replacing the quadratic traceback matrix with linear storage, and what runtime cost accompanies that reduction?

The implementation first propagates local scores and their starting coordinates through rolling rows, identifies one optimal local interval, and reconstructs its alignment using Hirschberg recursion. It uses Numba to compile the dependent inner loops. The full baseline stores one int64 score matrix and traces back from its maximum. Both methods use the same substitution scores and strictly negative linear gap cost. See [the algorithm description](algorithm.md) for the correctness argument and precise space accounting.

## Data and evaluation

The study uses the original SISY/RIPC assessment archive, including historical PDB coordinates and reference residue correspondences. The download manifest records URLs and SHA256 checksums. Of 153 pairwise references, 130 are usable with the sequence model: 107 SISY and 23 RIPC. Nineteen multichain cases are excluded to avoid joining separate chains into an artificial sequence. Four additional cases have reference/PDB residue mismatches. The exact exclusions are in `results/data_exclusions.json`.

The archive also supplies 76 RIPC domains with historical SCOP labels. Pairing domains yields 59 pairs from the same superfamily and 2,781 pairs from different folds. Pairs from different superfamilies within the same fold are excluded from this classification sanity check. The class labels come from the supplied domain headers, not inferred sequence similarity.

Controlled inputs use a recorded random seed of 466. They include 2,000 random DNA pairs, 500 DNA pairs with an exact shared block, and 500 random protein pairs. Both DNA and protein experiments use match +1, mismatch -1, and gap -1 per character. The protein experiment now uses identity scores rather than BLOSUM62. All four implementations use these same settings, defined in `experiments/study_scoring.py`. The planted sequence is a known construction, not a guarantee that its entire interval is the unique score-optimal path.

HOMSTRAD's current host was unavailable during data acquisition. This study therefore uses SISY/RIPC rather than claiming HOMSTRAD coverage. The SCOP evaluation reuses RIPC domains; it is not an independent comprehensive SCOP or CATH test set. Real DNA scaling cases use versioned RefSeq records for phage lambda (NC_001416.1) and phage T7 (NC_001604.1).

## Correctness results

All 5,970 evaluated pairs agree on the optimal score across the linear implementation, full-matrix baseline, Biopython PairwiseAligner, and Parasail's `sw_scan_32` routine. Every alignment emitted by the two project implementations re-scores to that optimum and reconstructs the reported input intervals. Empty cases use the zero-score convention directly because some external APIs reject empty sequences.

| Input group | Pairs checked | Score disagreements |
|---|---:|---:|
| Random DNA | 2,000 | 0 |
| Planted DNA | 500 | 0 |
| Random proteins | 500 | 0 |
| SISY/RIPC reference proteins | 130 | 0 |
| SCOP-labeled domain pairs | 2,840 | 0 |
| Total | 5,970 | 0 |

A separate 41-test package suite covers exhaustive short strings, randomized inputs under multiple scoring systems, asymmetric substitution matrices, tied optima, empty sequences, unbalanced lengths, invalid inputs, and CLI behavior. The tests compare scores and valid reconstructed paths rather than requiring the same tie-breaking decision from every implementation.

The Parasail backend diagnostic was rerun using the new scoring. All eight available routines agree with the reference score of 12 on the diagnostic pair, with no saturation. The earlier backend discrepancy under the old scoring does not occur on this pair with the new scoring. The study retains `sw_scan_32`, validated on all 5,970 correctness cases, and `sw_trace_scan_32` for full-traceback timing.

## Biological agreement

For a returned alignment, predicted residue pairs are the nongap character pairs in original sequence coordinates. Reference recall is the fraction of reference pairs recovered. Predicted precision is the fraction of predicted pairs present in that reference. When the benchmark provides several structural alternatives, the analysis selects the alternative with the largest recall separately for each returned path. This optimistic convention applies equally to both methods and must be considered when interpreting the numbers.

| Dataset | Pairs | Linear mean recall | Full mean recall | Linear mean precision |
|---|---:|---:|---:|---:|
| SISY pairwise | 107 | 3.52% | 3.75% | 30.55% |
| RIPC | 23 | 21.01% | 21.01% | 18.29% |

Some references are sparse: a predicted pair absent from the supplied reference is not necessarily biologically wrong. The precision column measures reference support, not a complete false-positive rate.

Means give every pair equal weight. Pooling all reference residues produces different values, also recorded in `results/correctness.json`. Small differences between the two methods arise from different tied optimal paths despite equal scores.

These difficult structural references include nonmonotonic correspondences that an ordinary order-preserving sequence alignment cannot completely express. Identity substitution scores with linear gaps also need not prefer the structural reference. Compared with the earlier BLOSUM62 study, mean linear-method reference recall falls from 30.34% to 3.52% for SISY and from 38.48% to 21.01% for RIPC. This is a change in the scoring model, not a loss of score correctness. Consequently, exact score agreement establishes implementation correctness, while the lower reference overlap describes the limitations of this scoring model and alignment representation.

The planted-block mean recall is 99.63% for the linear implementation and 99.57% for the full baseline. Competing optimal alignments and flanking matches mean the construction need not be recovered identically in every case.

The SCOP sanity check gives raw-score ROC AUC **0.6740**. Dividing the score by the shorter sequence's length gives AUC **0.4111**. The difference indicates substantial sensitivity to the score normalization and possible length effects. These 76 domains form a small, selected convenience sample, and pairs share domains. There is no training or tuning, and the result does not establish general remote-homology classification performance.

## Memory and runtime at length 4,096

The short scaling experiment uses square DNA pairs with a shared block covering one quarter of each sequence. Every method/size runs in its own process. Two small warmup calls precede measurement, so imports and compilation are excluded. Timings include input encoding and materialized gapped output, and report the median of three repetitions. The parent samples worker RSS about every two milliseconds.

| Method | Median seconds | Warmed baseline RSS (MiB) | Sampled peak RSS (MiB) | RSS increase (MiB) |
|---|---:|---:|---:|---:|
| Full matrix | 0.0546 | 117.23 | 245.61 | 128.38 |
| Linear space | 0.2151 | 117.70 | 118.09 | 0.39 |
| Biopython traceback | 0.3725 | 86.19 | 107.03 | 20.84 |
| Parasail scan traceback | 0.0250 | 85.81 | 149.95 | 64.14 |

The linear implementation takes **3.94 times** the full baseline's time on this input. The proposal's approximate 2x overhead was an expectation, not a measured result. Start-coordinate propagation, reconstruction, recursion, and output handling add costs beyond a simple score pass.

Separately, calculated dynamic-programming array storage is **128.0625 MiB** for the full matrix and at most **0.1875 MiB** for the linear method, a **682.8x** reduction. These are exact formulas for the implemented buffers, not measured process peaks. They exclude encoded input, output fragments, the Python interpreter, and the compiled runtime.

RSS deltas are sampled observations and can miss short allocations. They also reflect allocator reuse and include the period of output rescoring and worker shutdown. Whole-process memory remains much larger than the rolling arrays. Highwater values are recorded separately because they also include startup allocations. The implementation-level buffer counts provide the cleanest evidence of linear versus quadratic storage.

The full baseline is measured only through length 4,096. At length 100,000 its int64 matrix would require 80,001,600,008 bytes (about 80.0 GB or 74.5 GiB), calculated as `8*(m+1)*(n+1)`. That matrix allocation is an estimate and was not attempted.

## Longer alignments

The linear implementation completed a **100,000-by-100,000** synthetic pair with full traceback in **121.32 seconds**. The score was **33,493**, independently confirmed by a Biopython score-only call. This is one measured run, not a median over repeated runs. The sampled post-warmup RSS increase was **11.56 MiB**. The calculated six-row DP bound was **4.58 MiB**.

For complete lambda and T7 genomes, lengths **48,502** and **39,937**, linear traceback took **22.47 seconds** in one run and produced score **4,581**, again matching Biopython's score-only calculation. These inputs have no supplied pairwise reference, so this measures performance and score consistency, not biological alignment accuracy.

Large Biopython calls compute scores only. Their times are saved as such and are not equivalent to timing a materialized alignment. Full traceback comparisons among all four implementations are limited to the shared short-size range. No one-million-by-one-million experiment was performed: linear memory does not eliminate quadratic time.

The saved environment records macOS on ARM64, Python 3.12, dependency versions, and the complete measurement protocol. Absolute times depend on hardware, compiler, input, and runtime state. The evidence supports the expected space reduction, with a measured runtime penalty relative to this full-matrix implementation. It does not establish an advantage over optimized libraries on every workload.

![Measured runtime and calculated DP storage](../results/scaling.png)

![Sampled RSS increase after warmup](../results/rss.png)

## Conclusions

The implementation recovers an exact local alignment while using linear total storage. All tested optimal scores match the independent references. The longer runs demonstrate that removing the quadratic matrix makes substantially larger pairs practical on the test machine, while the timing results confirm that reconstruction and start-coordinate tracking add work. Biological reference overlap remains limited by the scoring model and the order-preserving alignment representation. Affine gaps with Myers–Miller are a natural next extension, and remain outside this implementation's stated scope.

## Reproduction and artifacts

Install the package and study dependencies, then run:

```bash
python -m pytest
python experiments/fetch_data.py
python experiments/run_study.py
```

`requirements-study.txt` records the environment's installed package versions. The data manifest, raw result tables, summary JSON, and plotting code make the reported results inspectable. Raw external archives and genomes remain outside Git and can be downloaded with the source script.

## References

1. Hirschberg (1975), [A linear space algorithm for computing maximal common subsequences](https://doi.org/10.1145/360825.360861).
2. Smith and Waterman (1981), [Identification of common molecular subsequences](https://doi.org/10.1016/0022-2836(81)90087-5).
3. Huang and Miller (1991), [A time-efficient, linear-space local similarity algorithm](https://digitalcommons.mtu.edu/michigantech-p/5622/).
4. Myers and Miller (1988), [Optimal alignments in linear space](https://pubmed.ncbi.nlm.nih.gov/3382986/).
5. [SISY/RIPC complete assessment environment](https://pbwww.services.came.sbg.ac.at/?page_id=154).
6. [Biopython PairwiseAligner](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html).
7. Daily (2016), [Parasail](https://doi.org/10.1186/s12859-016-0930-z).
