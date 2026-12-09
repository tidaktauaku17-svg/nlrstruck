# NLR structure comparison in Solanaceae

## Question
Do NLR immune receptors from Solanaceae share a fold even when their sequences differ, and does structure group them differently from sequence?

Hypotheses (set before analysis):
- **H1:** the NB-ARC domain is structurally conserved across Solanaceae, even at low sequence identity.
- **H2:** the N-terminal and LRR regions carry most of the structural diversity (tested only on regions with confident predictions; see Results).
- **H3:** structure clusters group NLRs differently from a sequence tree.

## Scope and gap
Predicted structures only, public data only, no wet lab. Related work clusters predicted structures across the whole tree of life (Barrio-Hernandez et al. 2023) or across many plant species (Chen et al. 2026, Plant Cell, in press; see the overview by Mbaluto 2026 and Yu et al. 2025). Plant structure predictions are also less well benchmarked than others (Haley et al. 2025, bioRxiv preprint). The closest work I found uses AlphaFold 3 on Solanaceae and other NLRs to model oligomeric CC-NB-ARC assemblies (a dataset of 637 NRC-clade proteins from the Sainsbury Laboratory, Zenodo, 2026) and to classify sensor and helper NLRs from predicted-structure confidence scores (Toghani et al. 2025). To my knowledge, I did not find a study that does a family-wide, single-chain Foldseek comparison of the NB-ARC core across Solanaceae and compares it with a sequence tree. My search (two web searches, December 2026) was not exhaustive.

## Data sources
- UniProtKB: proteins annotated with Pfam PF00931 (NB-ARC) for tomato (taxon 4081), potato (4113), pepper (4072) and *N. tabacum* (4097). Accessed 2026-12-08.
- AlphaFold Protein Structure Database: predicted models. Model version v6, accessed 2026-12-08.
- Pfam PF00931.30 HMM (152 positions), reused from my earlier NLR project.

## Methods
Scripts are in `scripts/` and run in numbered order (environment: `environment.yml`).

1. `01_fetch_ids.py`: UniProt query by Pfam PF00931 and organism.
2. `02_download_structures.py`: AlphaFold DB models. Only proteins of at least 300 aa were requested (to skip likely fragments). 2,597 proteins requested; the first run gave 1,595 models and 1,002 had none; 1,599 models were used for QC after a retry.
3. `03_plddt_qc.py`: mean pLDDT per full-length model.
4. `04a_fetch_fasta.py`, `04_trim_nbarc.py`: `hmmsearch` (E < 1e-5) to find the NB-ARC core; hits within 60 residues were merged and the best block kept; structures were cut to that region. 1,566 of 1,599 proteins had a hit.
   `04b_plddt_nbarc.py`, `04c_filter.py`: kept cores of at least 120 residues with mean pLDDT of at least 70. The 1,166 proteins left are the analysis set (potato 362, pepper 361, tobacco 241, tomato 202).
5. `05_foldseek.sh`: all-vs-all Foldseek search (TM-align mode, exhaustive search). Foldseek version 11.b853a93.
6. `06_cluster.py`: similarity = mean of the two length-normalised TM-scores (qtmscore, ttmscore); pairs with no alignment set to 0; average-linkage clustering cut at TM 0.5, 0.7, 0.8 and 0.9 (all four fixed in advance, because 0.5 turned out to be uninformative for a conserved core).
7. `07_seq_vs_struct.py`: TM-score against identity inside the structural alignment.
8. `08a`-`08d`: sequence tree for H3. IDs from my earlier project's tree (RefSeq) could not be mapped well to UniProt (only 247 of 1,038 leaves matched by sequence), so a new tree was built from the 1,166 NB-ARC cores (MAFFT, FastTree with the LG model). Patristic distance was correlated with 1 - TM, and structure clusters at TM >= 0.9 were compared with sequence groups cut from the tree (adjusted Rand index against a shuffled-label baseline, and over a fixed grid of 5, 10, 20, 50, 109 and 200 sequence groups in `08e_h3_sensitivity.py`).
9. `09_region_qc.py`, `10_extract_regions.py`, `11_region_compare.py`: for H2, each full-length model was split relative to the NB-ARC core into an N-terminal region (before the core) and an ARC/LRR region (after the core). Regions of at least 80 residues (N-terminal) or 150 residues (ARC/LRR) with mean pLDDT of at least 70 were kept (310 and 916 of 1,166 proteins), and each was compared all-vs-all with Foldseek as in step 5. The ARC/LRR run used a random sample of 200 of the 916 proteins (seed 0), because the full set was estimated at about 18 hours. For each region, the median TM and the share of pairs with TM >= 0.8 were compared with the NB-ARC core for the same pairs, restricted to pairs whose region lengths differ by at most 20%.

## Results
Numbers below are from the runs in this repository.

- **Confidence.** Full-length mean pLDDT was 75.2 (328 of 1,599 models below 70). On the NB-ARC core it was 81.3 (147 of 1,566 below 70), so the core is more reliably predicted than the full protein.
- **H1.** 98.5% of protein pairs had TM >= 0.5, 95.6% >= 0.7, 76.3% >= 0.8 and 26.4% >= 0.9 (median TM 0.85). At 0.5 the set formed one cluster of 1,157 of 1,166 proteins, so only the 0.8 to 0.9 range is informative. At 0.9 the set splits into 109 clusters (largest 556, 134, 133). Species are mixed within the large clusters, not separated. This supports a conserved NB-ARC core fold in confidently predicted models.
- **Sequence vs structure.** Median identity inside the structural alignment was 0.28; 55.9% of pairs had identity below 0.30 and TM >= 0.5 (35.4% with TM >= 0.8). Identity and TM are still correlated (Spearman 0.74).
- **H3.** Structural distance (1 - TM) was strongly correlated with patristic distance on a FastTree built from the 1,166 NB-ARC cores (Spearman 0.71 over 674,626 aligned pairs); mean TM fell from 0.92 among the closest relatives to 0.77 among the most distant. Structure clusters at TM >= 0.9 (109 clusters) matched sequence groups cut from the tree well at coarse resolution (adjusted Rand index 0.37 at 5 groups, 0.66 at 10, 0.65 at 20) and poorly at fine resolution (0.18 at 50, 0.09 at 109, 0.05 at 200). The structure clusters are lopsided (largest 556, 134, 133; 71 singletons) while the sequence groups are more even (largest 86 at k = 109), so the fine-scale mismatch mostly reflects granularity. Clusters at TM >= 0.7 and 0.8 are dominated by one giant cluster, so their ARI (about 0.00 to 0.03) is uninformative. Overall, structure largely follows sequence relatedness at the clade level in this set, so H3 is not supported. Because AlphaFold predictions are derived from sequence, the two measures are not independent.
- **H2.** For length-matched pairs, the N-terminal regions (310 proteins, 21,751 pairs) had median TM 0.70 and 35.5% of pairs at TM >= 0.8, against 0.89 and 82.6% for the NB-ARC core of the same pairs. The ARC/LRR regions (200 proteins, 8,208 pairs) had median TM 0.74 and 36.3%, against 0.88 and 87.7% for the core. Both regions are therefore less structurally uniform than the core, which is consistent with H2. The N-terminal TM distribution is bimodal (about 48% of pairs at TM <= 0.4 and 19% at >= 0.8), which suggests a mixture of different fold types, but the types were not identified.

### Figures

<p align="center">
  <img src="results/figures/fig1_tm_clustermap.png" width="600" alt="Clustermap of NB-ARC core TM-scores">
</p>

**Figure 1.** Pairwise TM-score matrix of the 1,166 NB-ARC cores, clustered by average linkage. Row colours show species. Most of the matrix is high (median TM 0.85).

<p align="center">
  <img src="results/figures/fig2_seq_vs_struct.png" width="450" alt="TM-score against sequence identity">
</p>

**Figure 2.** TM-score against sequence identity inside the structural alignment, for all protein pairs (colour: number of pairs, log scale). Dashed lines mark TM = 0.5 and identity = 0.30.

<p align="center">
  <img src="results/figures/fig3_tree_vs_structure.png" width="450" alt="Structural distance against tree distance">
</p>

**Figure 3.** Structural distance (1 - TM) against patristic distance on the NB-ARC core tree, for aligned protein pairs (Spearman 0.71).

Tables are in `results/tables/`.

## Limitations
- Predicted single-chain structures only. NLRs are autoinhibited and form complexes when active, which a prediction does not capture. Nothing here says anything about function, activation or resistance.
- The set is selected: every protein has an NB-ARC Pfam hit and a confidently predicted domain (length and pLDDT filters). The NB-ARC core is expected to be conserved, so H1 is a relatively easy test. All proteins are already recognisable as family members by profile search, so "sequence-divergent" means low pairwise identity, not undetectable homology.
- The analysed region is the Pfam NB-ARC core (median about 150 residues), not the full NB-ARC-ARC region. N-terminal and ARC/LRR regions were analysed separately for H2 (see below).
- Identity is taken from Foldseek's structural alignment, a rough proxy for sequence identity.
- 1,002 of 2,597 requested proteins had no AlphaFold model; proteins shorter than 300 aa were not requested. 93 core sequences are exact duplicates of others. About 9,500 of the ~1.36 million pairs had no alignment and were set to TM = 0 in the matrix (excluded in the H3 analysis).
- H2 caveats: the regions compared are not like for like with the core (a compact domain of about 150 residues against a multi-part region of about 560 residues), and TM-align scores multi-part regions lower when the parts are oriented differently, so a lower TM is not proof of greater divergence. The ARC/LRR region contains ARC subdomains as well as the LRR, so the LRR cannot be isolated. Only regions with pLDDT >= 70 were analysed (27% of proteins for the N-terminus), which probably understates diversity. N-terminal regions of CNL, TNL and RNL proteins are different domain types, which alone can lower TM. The ARC/LRR result is from a random sample of 200 proteins (tomato under-represented, 26).
- Toghani et al. 2025 report, in their own setting, that structure-based classification of sensor and helper NLRs was more robust than sequence-based classification. That used AlphaFold 3 confidence scores on a curated set, so it is not directly comparable to the TM-score comparison here, where structure largely followed sequence.
- One structure tool, fixed thresholds (decided before the analysis, not tuned to the results), and a fast tree (FastTree) on a short domain.
- The old sequence tree covered *S. pennellii* and *N. attenuata* instead of *N. tabacum*, so it was not reused.

## How to reproduce

```
conda env create -f environment.yml
conda activate nlrstruct
# then run scripts in numeric order
```
Not tracked: `data/structures_*`, `foldseek/*.tsv`, `tmp/`.

## References
- Barrio-Hernandez I et al. 2023. Clustering predicted structures at the scale of the known protein universe. Nature 622:637-645. doi:10.1038/s41586-023-06510-w
- Chen J et al. 2026. Structure-guided discovery of novel protein functions in plants. Plant Cell. In press.
- Mbaluto CM. 2026. Beyond sequences: structure-guided discovery of novel protein functions in plants. Plant Cell 38:koag009. doi:10.1093/plcell/koag009
- Yu M, Wu J, Zhao C, Qiu J-L. 2025. Exploring plant protein functions through structure-based clustering. Trends Plant Sci 30:1111-1118. doi:10.1016/j.tplants.2025.03.014
- Toghani A et al. 2025. Can AI modeling of protein structures distinguish between sensor and helper NLR immune receptors? New Phytol 248:17-23. doi:10.1111/nph.70391
- Sainsbury Laboratory. 2026. AlphaFold 3 hexameric resistosome models for 637 NRC-clade NLR proteins from Solanaceae. Zenodo dataset, record 19860918.
- Haley OC et al. 2025. Why do some predicted protein structures fold poorly? Benchmarking AlphaFold, ESMFold, and Boltz in maize. bioRxiv. doi:10.1101/2025.07.05.663230
- van Kempen M et al. 2024. Fast and accurate protein structure search with Foldseek. Nat Biotechnol 42:243-246. doi:10.1038/s41587-023-01773-0
