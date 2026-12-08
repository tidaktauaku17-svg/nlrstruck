# NLR structure comparison in Solanaceae

## Question
Do NLR immune receptors from Solanaceae share a fold even when their sequences differ, and does structure group them differently from sequence?

Hypotheses (set before analysis):
- **H1:** the NB-ARC domain is structurally conserved across Solanaceae, even at low sequence identity.
- **H2:** the N-terminal and LRR regions carry most of the structural diversity (not tested yet, optional Step 8 of the plan).
- **H3:** structure clusters group NLRs differently from a sequence tree.

## Scope and gap
Predicted structures only, public data only, no wet lab. Related work clusters predicted structures across the whole tree of life (Barrio-Hernandez et al. 2023) or across many plant species (Chen et al. 2026, Plant Cell, in press; see the overview by Mbaluto 2026 and Yu et al. 2025). Plant structure predictions are also less well benchmarked than others (Haley et al. 2025, bioRxiv preprint). To my knowledge, I did not find a study that does a focused, family-level structural comparison of NLRs within one plant family and links it to a sequence-based tree. I have not done an exhaustive literature search. TODO: search PubMed and Google Scholar before publishing this claim.

## Data sources
- UniProtKB: proteins annotated with Pfam PF00931 (NB-ARC) for tomato (taxon 4081), potato (4113), pepper (4072) and *N. tabacum* (4097). TODO: access date.
- AlphaFold Protein Structure Database: predicted models. TODO: database version and access date.
- Pfam PF00931.30 HMM (152 positions), reused from my earlier NLR project.

## Methods
Scripts are in `scripts/` and run in numbered order (environment: `environment.yml`).

1. `01_fetch_ids.py`: UniProt query by Pfam PF00931 and organism.
2. `02_download_structures.py`: AlphaFold DB models. Only proteins of at least 300 aa were requested (to skip likely fragments). 2,597 proteins requested; the first run gave 1,595 models and 1,002 had none; 1,599 models were used for QC after a retry.
3. `03_plddt_qc.py`: mean pLDDT per full-length model.
4. `04a_fetch_fasta.py`, `04_trim_nbarc.py`: `hmmsearch` (E < 1e-5) to find the NB-ARC core; hits within 60 residues were merged and the best block kept; structures were cut to that region. 1,566 of 1,599 proteins had a hit.
   `04b_plddt_nbarc.py`, `04c_filter.py`: kept cores of at least 120 residues with mean pLDDT of at least 70. The 1,166 proteins left are the analysis set (potato 362, pepper 361, tobacco 241, tomato 202).
5. `05_foldseek.sh`: all-vs-all Foldseek search (TM-align mode, exhaustive search). TODO: Foldseek version.
6. `06_cluster.py`: similarity = mean of the two length-normalised TM-scores (qtmscore, ttmscore); pairs with no alignment set to 0; average-linkage clustering cut at TM 0.5, 0.7, 0.8 and 0.9 (all four fixed in advance, because 0.5 turned out to be uninformative for a conserved core).
7. `07_seq_vs_struct.py`: TM-score against identity inside the structural alignment.
8. `08a`-`08d`: sequence tree for H3. IDs from my earlier project's tree (RefSeq) could not be mapped well to UniProt (only 247 of 1,038 leaves matched by sequence), so a new tree was built from the 1,166 NB-ARC cores (MAFFT, FastTree with the LG model). Patristic distance was correlated with 1 - TM, and structure clusters at TM >= 0.9 were compared with sequence groups cut from the tree (adjusted Rand index against a shuffled-label baseline).

## Results
Numbers below are from the runs in this repository.

- **Confidence.** Full-length mean pLDDT was 75.2 (328 of 1,599 models below 70). On the NB-ARC core it was 81.3 (147 of 1,566 below 70), so the core is more reliably predicted than the full protein.
- **H1.** 98.5% of protein pairs had TM >= 0.5, 95.6% >= 0.7, 76.3% >= 0.8 and 26.4% >= 0.9 (median TM 0.85). At 0.5 the set formed one cluster of 1,157 of 1,166 proteins, so only the 0.8 to 0.9 range is informative. At 0.9 the set splits into 109 clusters (largest 556, 134, 133). Species are mixed within the large clusters, not separated. This supports a conserved NB-ARC core fold in confidently predicted models.
- **Sequence vs structure.** Median identity inside the structural alignment was 0.28; 55.9% of pairs had identity below 0.30 and TM >= 0.5 (35.4% with TM >= 0.8). Identity and TM are still correlated (Spearman 0.74).
- **H3.** TODO: fill in from `scripts/08d_h3_compare.py` (Spearman of tree distance vs 1 - TM, ARI against baseline, `fig3_tree_vs_structure.png`).

Figures: `results/figures/fig1_tm_clustermap.png`, `fig2_seq_vs_struct.png`, `fig3_tree_vs_structure.png`. Tables: `results/tables/`.

## Limitations
- Predicted single-chain structures only. NLRs are autoinhibited and form complexes when active, which a prediction does not capture. Nothing here says anything about function, activation or resistance.
- The set is selected: every protein has an NB-ARC Pfam hit and a confidently predicted domain (length and pLDDT filters). The NB-ARC core is expected to be conserved, so H1 is a relatively easy test. All proteins are already recognisable as family members by profile search, so "sequence-divergent" means low pairwise identity, not undetectable homology.
- The analysed region is the Pfam NB-ARC core (median about 150 residues), not the full NB-ARC-ARC region. N-terminal and LRR regions were not analysed (H2 untested).
- Identity is taken from Foldseek's structural alignment, a rough proxy for sequence identity.
- 1,002 of 2,597 requested proteins had no AlphaFold model; proteins shorter than 300 aa were not requested. 93 core sequences are exact duplicates of others. About 9,500 of the ~1.36 million pairs had no alignment and were set to TM = 0 in the matrix (excluded in the H3 analysis).
- One structure tool, fixed thresholds (decided before the analysis, not tuned to the results), and a fast tree (FastTree) on a short domain.
- The old sequence tree covered *S. pennellii* and *N. attenuata* instead of *N. tabacum*, so it was not reused.

## How to reproduce

cat > README.md << 'EOF'
# NLR structure comparison in Solanaceae

## Question
Do NLR immune receptors from Solanaceae share a fold even when their sequences differ, and does structure group them differently from sequence?

Hypotheses (set before analysis):
- **H1:** the NB-ARC domain is structurally conserved across Solanaceae, even at low sequence identity.
- **H2:** the N-terminal and LRR regions carry most of the structural diversity (not tested yet, optional Step 8 of the plan).
- **H3:** structure clusters group NLRs differently from a sequence tree.

## Scope and gap
Predicted structures only, public data only, no wet lab. Related work clusters predicted structures across the whole tree of life (Barrio-Hernandez et al. 2023) or across many plant species (Chen et al. 2026, Plant Cell, in press; see the overview by Mbaluto 2026 and Yu et al. 2025). Plant structure predictions are also less well benchmarked than others (Haley et al. 2025, bioRxiv preprint). To my knowledge, I did not find a study that does a focused, family-level structural comparison of NLRs within one plant family and links it to a sequence-based tree. I have not done an exhaustive literature search. TODO: search PubMed and Google Scholar before publishing this claim.

## Data sources
- UniProtKB: proteins annotated with Pfam PF00931 (NB-ARC) for tomato (taxon 4081), potato (4113), pepper (4072) and *N. tabacum* (4097). TODO: access date.
- AlphaFold Protein Structure Database: predicted models. TODO: database version and access date.
- Pfam PF00931.30 HMM (152 positions), reused from my earlier NLR project.

## Methods
Scripts are in `scripts/` and run in numbered order (environment: `environment.yml`).

1. `01_fetch_ids.py`: UniProt query by Pfam PF00931 and organism.
2. `02_download_structures.py`: AlphaFold DB models. Only proteins of at least 300 aa were requested (to skip likely fragments). 2,597 proteins requested; the first run gave 1,595 models and 1,002 had none; 1,599 models were used for QC after a retry.
3. `03_plddt_qc.py`: mean pLDDT per full-length model.
4. `04a_fetch_fasta.py`, `04_trim_nbarc.py`: `hmmsearch` (E < 1e-5) to find the NB-ARC core; hits within 60 residues were merged and the best block kept; structures were cut to that region. 1,566 of 1,599 proteins had a hit.
   `04b_plddt_nbarc.py`, `04c_filter.py`: kept cores of at least 120 residues with mean pLDDT of at least 70. The 1,166 proteins left are the analysis set (potato 362, pepper 361, tobacco 241, tomato 202).
5. `05_foldseek.sh`: all-vs-all Foldseek search (TM-align mode, exhaustive search). TODO: Foldseek version.
6. `06_cluster.py`: similarity = mean of the two length-normalised TM-scores (qtmscore, ttmscore); pairs with no alignment set to 0; average-linkage clustering cut at TM 0.5, 0.7, 0.8 and 0.9 (all four fixed in advance, because 0.5 turned out to be uninformative for a conserved core).
7. `07_seq_vs_struct.py`: TM-score against identity inside the structural alignment.
8. `08a`-`08d`: sequence tree for H3. IDs from my earlier project's tree (RefSeq) could not be mapped well to UniProt (only 247 of 1,038 leaves matched by sequence), so a new tree was built from the 1,166 NB-ARC cores (MAFFT, FastTree with the LG model). Patristic distance was correlated with 1 - TM, and structure clusters at TM >= 0.9 were compared with sequence groups cut from the tree (adjusted Rand index against a shuffled-label baseline).

## Results
Numbers below are from the runs in this repository.

- **Confidence.** Full-length mean pLDDT was 75.2 (328 of 1,599 models below 70). On the NB-ARC core it was 81.3 (147 of 1,566 below 70), so the core is more reliably predicted than the full protein.
- **H1.** 98.5% of protein pairs had TM >= 0.5, 95.6% >= 0.7, 76.3% >= 0.8 and 26.4% >= 0.9 (median TM 0.85). At 0.5 the set formed one cluster of 1,157 of 1,166 proteins, so only the 0.8 to 0.9 range is informative. At 0.9 the set splits into 109 clusters (largest 556, 134, 133). Species are mixed within the large clusters, not separated. This supports a conserved NB-ARC core fold in confidently predicted models.
- **Sequence vs structure.** Median identity inside the structural alignment was 0.28; 55.9% of pairs had identity below 0.30 and TM >= 0.5 (35.4% with TM >= 0.8). Identity and TM are still correlated (Spearman 0.74).
- **H3.** Structural distance (1 - TM) was strongly correlated with patristic distance on a FastTree built from the 1,166 NB-ARC cores (Spearman 0.71 over 674,626 aligned pairs); mean TM fell from 0.92 among the closest relatives to 0.77 among the most distant. Structure clusters at TM >= 0.9 (109) agreed only weakly with 109 sequence groups cut from the tree (adjusted Rand index 0.09 vs about 0 for shuffled labels), but both partitions are highly unbalanced, so this measure is unreliable here. Overall, structure largely follows sequence relatedness in this set, so H3 is not clearly supported. Because AlphaFold predictions are derived from sequence, the two measures are not independent.

Figures: `results/figures/fig1_tm_clustermap.png`, `fig2_seq_vs_struct.png`, `fig3_tree_vs_structure.png`. Tables: `results/tables/`.

## Limitations
- Predicted single-chain structures only. NLRs are autoinhibited and form complexes when active, which a prediction does not capture. Nothing here says anything about function, activation or resistance.
- The set is selected: every protein has an NB-ARC Pfam hit and a confidently predicted domain (length and pLDDT filters). The NB-ARC core is expected to be conserved, so H1 is a relatively easy test. All proteins are already recognisable as family members by profile search, so "sequence-divergent" means low pairwise identity, not undetectable homology.
- The analysed region is the Pfam NB-ARC core (median about 150 residues), not the full NB-ARC-ARC region. N-terminal and LRR regions were not analysed (H2 untested).
- Identity is taken from Foldseek's structural alignment, a rough proxy for sequence identity.
- 1,002 of 2,597 requested proteins had no AlphaFold model; proteins shorter than 300 aa were not requested. 93 core sequences are exact duplicates of others. About 9,500 of the ~1.36 million pairs had no alignment and were set to TM = 0 in the matrix (excluded in the H3 analysis).
- One structure tool, fixed thresholds (decided before the analysis, not tuned to the results), and a fast tree (FastTree) on a short domain.
- The old sequence tree covered *S. pennellii* and *N. attenuata* instead of *N. tabacum*, so it was not reused.

## How to reproduce

conda env create -f environment.yml
conda activate nlrstruct
Not tracked: `data/structures_*`, `foldseek/*.tsv`, `tmp/`.

## References
- Barrio-Hernandez I et al. 2023. Clustering predicted structures at the scale of the known protein universe. Nature 622:637-645. doi:10.1038/s41586-023-06510-w
- Chen J et al. 2026. Structure-guided discovery of novel protein functions in plants. Plant Cell. In press.
- Mbaluto CM. 2026. Beyond sequences: structure-guided discovery of novel protein functions in plants. Plant Cell 38:koag009. doi:10.1093/plcell/koag009
- Yu M, Wu J, Zhao C, Qiu J-L. 2025. Exploring plant protein functions through structure-based clustering. Trends Plant Sci 30:1111-1118. doi:10.1016/j.tplants.2025.03.014
- Haley OC et al. 2025. Why do some predicted protein structures fold poorly? Benchmarking AlphaFold, ESMFold, and Boltz in maize. bioRxiv. doi:10.1101/2025.07.05.663230
- van Kempen M et al. 2024. Fast and accurate protein structure search with Foldseek. Nat Biotechnol 42:243-246. doi:10.1038/s41587-023-01773-0
