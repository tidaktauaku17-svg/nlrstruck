import re
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.stats import spearmanr

cols = ["query","target","alntmscore","qtmscore","ttmscore","lddt","fident","evalue","alnlen"]
d = pd.read_csv("foldseek/nbarc_allvsall.tsv", sep="\t", names=cols)

def acc(x):
    m = re.match(r"([A-Z0-9]+?)_nbarc", str(x))
    return m.group(1) if m else str(x)
d["query"] = d["query"].map(acc)
d["target"] = d["target"].map(acc)
d = d[d["query"] != d["target"]].copy()
d["tm"] = (d["qtmscore"] + d["ttmscore"]) / 2

d["a"] = np.where(d["query"] < d["target"], d["query"], d["target"])
d["b"] = np.where(d["query"] < d["target"], d["target"], d["query"])
p = d.groupby(["a", "b"], as_index=False).agg(tm=("tm", "mean"), fident=("fident", "mean"))
print("unordered pairs:", len(p))
print("Spearman (identity vs TM):", round(spearmanr(p["fident"], p["tm"])[0], 2))

fig, ax = plt.subplots(figsize=(6, 5))
hb = ax.hexbin(p["fident"], p["tm"], gridsize=60, bins="log", cmap="viridis")
fig.colorbar(hb, label="log10(pairs)")
ax.axhline(0.5, ls="--", c="w"); ax.axvline(0.3, ls="--", c="w")
ax.set_xlabel("Sequence identity within structural alignment")
ax.set_ylabel("TM-score")
fig.savefig("results/figures/fig2_seq_vs_struct.png", dpi=300, bbox_inches="tight")

for t in (0.5, 0.8):
    sel = p[(p["fident"] < 0.30) & (p["tm"] >= t)]
    print(f"identity < 0.30 and TM >= {t}: {len(sel)} pairs ({len(sel)/len(p)*100:.1f} %)")
p[(p["fident"] < 0.30) & (p["tm"] >= 0.8)].to_csv("results/tables/seq_divergent_struct_similar.csv", index=False)
print("identity quantiles:\n", p["fident"].describe().round(2))
