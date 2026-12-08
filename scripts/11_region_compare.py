import sys, re
import numpy as np, pandas as pd

tag = sys.argv[1]                       # nterm or post
meta = pd.read_csv(f"results/tables/{tag}_set.csv").set_index("accession")
lencol = f"{tag}_len"

cols = ["query","target","alntmscore","qtmscore","ttmscore","lddt","fident","evalue","alnlen"]
d = pd.read_csv(f"foldseek/{tag}_allvsall.tsv", sep="\t", names=cols)
acc = lambda x: re.match(r"([A-Z0-9]+?)_" + tag, str(x)).group(1)
d["query"], d["target"] = d["query"].map(acc), d["target"].map(acc)
d["tm"] = (d["qtmscore"] + d["ttmscore"]) / 2
d = d.groupby(["query", "target"], as_index=False)["tm"].max()

ids = sorted(meta.index)
R = d.pivot(index="query", columns="target", values="tm").reindex(index=ids, columns=ids).fillna(0.0).to_numpy()
R = (R + R.T) / 2
C = pd.read_csv("results/tables/tm_matrix.csv", index_col=0).loc[ids, ids].to_numpy()

iu = np.triu_indices(len(ids), 1)
L = meta.loc[ids, lencol].to_numpy().astype(float)
ratio = np.minimum(L[iu[0]], L[iu[1]]) / np.maximum(L[iu[0]], L[iu[1]])
m = ratio >= 0.8
r, c = R[iu][m], C[iu][m]

print(f"region: {tag} | proteins: {len(ids)} | all pairs: {len(ratio)} | length-matched pairs: {int(m.sum())}")
for name, x in ((f"{tag} region", r), ("NB-ARC core (same pairs)", c)):
    print(f"{name:28s} median TM {np.median(x):.2f} | TM>=0.8: {(x >= 0.8).mean()*100:.1f} % | unaligned: {(x == 0).mean()*100:.1f} %")
