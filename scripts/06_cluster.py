import re
import pandas as pd, numpy as np, seaborn as sns
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

THRESHOLDS = (0.5, 0.7, 0.8, 0.9)   # TM-score cutoffs, fixed in advance

cols = ["query","target","alntmscore","qtmscore","ttmscore","lddt","fident","evalue","alnlen"]
d = pd.read_csv("foldseek/nbarc_allvsall.tsv", sep="\t", names=cols)

def acc(x):
    m = re.match(r"([A-Z0-9]+?)_nbarc", str(x))
    return m.group(1) if m else str(x)
d["query"] = d["query"].map(acc)
d["target"] = d["target"].map(acc)

d["tm"] = (d["qtmscore"] + d["ttmscore"]) / 2
d = d.groupby(["query", "target"], as_index=False)["tm"].max()

M = d.pivot(index="query", columns="target", values="tm")
ids = sorted(set(M.index) | set(M.columns))
M = M.reindex(index=ids, columns=ids).fillna(0.0)
A = ((M + M.T) / 2).to_numpy(copy=True)
np.fill_diagonal(A, 1.0)
M = pd.DataFrame(A, index=ids, columns=ids)
M.to_csv("results/tables/tm_matrix.csv")
print("matrix:", M.shape)

off = M.values[np.triu_indices_from(M.values, k=1)]
for t in THRESHOLDS:
    print(f"pairs with TM >= {t}: {(off >= t).mean() * 100:.1f} %")
print(pd.Series(off).describe().round(2))

Z = linkage(squareform(1 - M.values, checks=False), method="average")

meta = pd.read_csv("results/tables/final_set.csv")[["accession", "species"]]
out = pd.DataFrame({"accession": ids}).merge(meta, on="accession", how="left")
for t in THRESHOLDS:
    out[f"cluster_tm{t}"] = fcluster(Z, t=1 - t, criterion="distance")
out.to_csv("results/tables/structure_clusters.csv", index=False)

for t in THRESHOLDS:
    sizes = out[f"cluster_tm{t}"].value_counts()
    print(f"\nTM >= {t}: {len(sizes)} clusters; largest sizes: {sizes.head(5).tolist()}; singletons: {(sizes == 1).sum()}")

top = out["cluster_tm0.8"].value_counts().head(10).index
sub = out[out["cluster_tm0.8"].isin(top)]
print("\nTop 10 clusters at TM >= 0.8, by species:")
print(pd.crosstab(sub["cluster_tm0.8"], sub["species"]))

cat = out.set_index("accession").loc[ids, "species"].astype("category")
pal = dict(zip(cat.cat.categories, sns.color_palette("Set2", len(cat.cat.categories))))
g = sns.clustermap(M, row_linkage=Z, col_linkage=Z, row_colors=cat.map(pal).values,
                   cmap="viridis", figsize=(10, 10), xticklabels=False, yticklabels=False)
from matplotlib.patches import Patch
g.fig.legend(handles=[Patch(color=pal[k], label=k) for k in pal], title="Species",
             loc="lower left", bbox_to_anchor=(0.02, 0.02), frameon=False)
g.savefig("results/figures/fig1_tm_clustermap.png", dpi=300)
