import sys
import numpy as np, pandas as pd
from Bio import Phylo
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

sys.setrecursionlimit(100000)
tree = Phylo.read("results/nbarc_cores_fasttree.nwk", "newick")
leaves = [t.name for t in tree.get_terminals()]
idx = {n: i for i, n in enumerate(leaves)}
n = len(leaves)
P = np.zeros((n, n), dtype=np.float32)

def rec(c):
    bl = c.branch_length or 0.0
    if c.is_terminal():
        return np.array([idx[c.name]]), np.array([bl])
    parts = [rec(x) for x in c.clades]
    for i in range(len(parts)):
        for j in range(i + 1, len(parts)):
            ia, da = parts[i]; ib, db = parts[j]
            b = da[:, None] + db[None, :]
            P[np.ix_(ia, ib)] = b; P[np.ix_(ib, ia)] = b.T
    return np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts]) + bl
rec(tree.root)

sc = pd.read_csv("results/tables/structure_clusters.csv").set_index("accession")
ids = [a for a in sc.index if a in idx]
order = [idx[a] for a in ids]
P = P[np.ix_(order, order)]
Z = linkage(squareform(P, checks=False), method="average")

def ari(a, b):
    ct = pd.crosstab(np.asarray(a), np.asarray(b)).values
    c2 = lambda x: x * (x - 1) / 2
    sij, sa, sb, nn = c2(ct).sum(), c2(ct.sum(1)).sum(), c2(ct.sum(0)).sum(), ct.sum()
    e = sa * sb / c2(nn)
    return (sij - e) / ((sa + sb) / 2 - e)

print("ARI by number of sequence groups (k):")
rows = []
for k in (5, 10, 20, 50, 109, 200):
    g = fcluster(Z, k, criterion="maxclust")
    rows.append({"k": k, **{f"ARI_tm{t}": round(ari(sc.loc[ids, f"cluster_tm{t}"], g), 3) for t in (0.7, 0.8, 0.9)}})
print(pd.DataFrame(rows).to_string(index=False))

g = fcluster(Z, 109, criterion="maxclust")
s9 = sc.loc[ids, "cluster_tm0.9"].values
print("\nTop 5 structure clusters (TM>=0.9): size, sequence groups spanned, share in largest group")
for c in pd.Series(s9).value_counts().head(5).index:
    m = g[s9 == c]
    vc = pd.Series(m).value_counts()
    print(f"  cluster {c}: {len(m)} members, {len(vc)} seq groups, top group share {vc.iloc[0]/len(m):.2f}")
