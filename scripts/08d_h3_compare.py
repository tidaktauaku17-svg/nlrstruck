import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo
from scipy.stats import spearmanr
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

sys.setrecursionlimit(100000)
rng = np.random.default_rng(0)

tree = Phylo.read("results/nbarc_cores_fasttree.nwk", "newick")
leaves = [t.name for t in tree.get_terminals()]
idx = {n: i for i, n in enumerate(leaves)}
n = len(leaves)
P = np.zeros((n, n), dtype=np.float32)

def rec(clade):
    bl = clade.branch_length or 0.0
    if clade.is_terminal():
        return np.array([idx[clade.name]]), np.array([bl])
    parts = [rec(c) for c in clade.clades]
    for i in range(len(parts)):
        for j in range(i + 1, len(parts)):
            ia, da = parts[i]; ib, db = parts[j]
            block = da[:, None] + db[None, :]
            P[np.ix_(ia, ib)] = block
            P[np.ix_(ib, ia)] = block.T
    ids_all = np.concatenate([p[0] for p in parts])
    d_all = np.concatenate([p[1] for p in parts]) + bl
    return ids_all, d_all

rec(tree.root)

M = pd.read_csv("results/tables/tm_matrix.csv", index_col=0)
ids = list(M.index)
assert set(ids) == set(leaves), "tree leaves and TM matrix IDs differ"
order = [idx[a] for a in ids]
P = P[np.ix_(order, order)]

iu = np.triu_indices(len(ids), 1)
pdist = P[iu]
tm = M.values[iu]
ok = tm > 0
print("pairs used:", int(ok.sum()), "of", len(tm), "(excluded unaligned pairs with TM = 0)")

rho = spearmanr(pdist[ok], 1 - tm[ok])[0]
print("Spearman (tree distance vs 1-TM):", round(rho, 3))

q = pd.qcut(pd.Series(pdist[ok]), 10, duplicates="drop")
print("\nmean TM by tree-distance decile (low = close relatives):")
print(pd.Series(tm[ok]).groupby(q, observed=True).agg(["mean", "median"]).round(3))

fig, ax = plt.subplots(figsize=(6, 5))
hb = ax.hexbin(pdist[ok], 1 - tm[ok], gridsize=60, bins="log", cmap="viridis")
fig.colorbar(hb, label="log10(pairs)")
ax.set_xlabel("Tree (patristic) distance, NB-ARC core")
ax.set_ylabel("Structural distance (1 - TM)")
fig.savefig("results/figures/fig3_tree_vs_structure.png", dpi=300, bbox_inches="tight")

def ari(a, b):
    ct = pd.crosstab(np.asarray(a), np.asarray(b)).values
    comb = lambda x: x * (x - 1) / 2
    sij, sa, sb, nn = comb(ct).sum(), comb(ct.sum(1)).sum(), comb(ct.sum(0)).sum(), ct.sum()
    exp = sa * sb / comb(nn)
    return (sij - exp) / ((sa + sb) / 2 - exp)

sc = pd.read_csv("results/tables/structure_clusters.csv").set_index("accession").loc[ids]
struct = sc["cluster_tm0.9"].values
k = len(set(struct))
Z = linkage(squareform(P, checks=False), method="average")
seqg = fcluster(Z, k, criterion="maxclust")
obs = ari(struct, seqg)
null = [ari(rng.permutation(struct), seqg) for _ in range(100)]
print(f"\nstructure clusters (TM>=0.9): {k}; sequence groups: {len(set(seqg))}")
print(f"ARI observed: {obs:.3f} | shuffled-label baseline: {np.mean(null):.3f} +/- {np.std(null):.3f}")

ct = pd.crosstab(struct, seqg)
print("\nstructure clusters: share of members falling in their most common sequence group")
share = (ct.max(axis=1) / ct.sum(axis=1))
print(share.describe().round(2))
pd.DataFrame({"accession": ids, "struct_cluster_tm0.9": struct, "seq_group": seqg}).to_csv(
    "results/tables/h3_struct_vs_seq_groups.csv", index=False)
