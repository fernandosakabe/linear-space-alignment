# Data provenance

Run `python experiments/fetch_data.py` from the repository root. Downloads go to `data/raw/`, which is excluded from version control. `sources.json` records exact URLs, accession versions, byte counts, and SHA-256 hashes. Subsequent downloads must match these hashes. The project does not redistribute the benchmark archive or its scripts.

## Existing reference alignments

The [official structural alignment assessment environment](https://pbwww.services.came.sbg.ac.at/?page_id=154) provides the SISY pairwise and RIPC datasets, including historical PDB coordinate files and XML residue equivalences. We read the files directly. We do not execute the Python 2 scripts in the archive. Source authors request citation of Mayr et al., *Comparative analysis of protein structure alignments*, BMC Structural Biology 7:50 (2007), https://doi.org/10.1186/1472-6807-7-50. The assessment environment also cites the later comparison paper at https://doi.org/10.1002/pro.213.

The archive contains 130 SISY pairwise and 23 RIPC references. The evaluation includes 107 SISY and all 23 RIPC pairs. Nineteen SISY pairs contain multiple peptide chains. Joining these chains would create artificial adjacency, so they are excluded. Four additional pairs have inconsistent amino-acid identities between the supplied XML and PDB files and are excluded. Exact names and reasons appear in `results/data_exclusions.json`.

Sequences use observed C-alpha residues in the supplied PDB order. Repeated alternate atom positions collapse to a single residue. Residue identifiers retain both the chain and insertion code. Modified amino-acid codes use Biopython's PDB mapping. Every included reference residue must match its PDB amino-acid identity.

Reference recall is the number of predicted residue pairs shared with the reference divided by the number of reference pairs. Precision uses predicted residue pairs as the denominator. Some structural references are sparse, so this measures the fraction supported by the supplied reference, not proof that every other predicted pair is biologically wrong. If a case has multiple structural alternatives, we use the alternative with the highest recall for each method, an optimistic convention. Macro averages weight cases equally. Micro recall pools reference residue counts. Twenty-four included reference alternatives are nonmonotonic in sequence order. Ordinary sequence alignment cannot recover circular permutations and other rearrangements, so structural overlap tests the limitations of the scoring model as well as implementation behavior. Equally scoring paths can have different structural overlaps.

The [HOMSTRAD paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2143859/) and current host were checked before simulations. The current HOMSTRAD host did not resolve during acquisition. SISY/RIPC supplied existing reference alignments directly relevant to the proposed difficult cases. No HOMSTRAD results are claimed.

## SCOP sanity check

The 76 single-chain RIPC domain structures with SCOP classifications form a small convenience sample. The classifications come from the original ASTRAL/SCOP 1.73 PDB headers. Same-superfamily pairs share the first three dot-separated SCOP fields. Different-fold pairs differ in the first two fields. Pairs from different superfamilies within the same fold are omitted. This yields 59 positive and 2,781 negative pairs. Domains occur in multiple pairs, so observations are dependent. The set was selected for difficult structural relationships and does not represent a standard large remote-homology test. No model training or score tuning occurs.

## Real DNA

The NCBI RefSeq entries are Enterobacteria phage lambda `NC_001416.1` (48,502 bases) and Enterobacteria phage T7 `NC_001604.1` (39,937 bases). The study uses the complete downloaded sequences as a real-input scalability case. They do not supply a known pairwise reference alignment, so no biological alignment accuracy is inferred from this comparison.

## Synthetic controls

Only after locating the existing references, the study adds seeded random DNA and protein correctness checks and DNA pairs with an identical planted block. These controls isolate implementation behavior. They are not biological reference alignments. The scaling workload uses independent random DNA backgrounds with a shared block of one quarter of the sequence length, beginning one third of the way through each sequence. All random seeds are explicit in the experiment scripts.

## Current scoring

The rerun uses match +1, mismatch -1, insertion -1, and deletion -1 for all DNA and protein cases. Protein scoring is identity-based rather than BLOSUM62. Input sequences, reference mappings, exclusions, and random seeds are unchanged.
