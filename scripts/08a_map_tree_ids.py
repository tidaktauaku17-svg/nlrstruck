import re, time, requests, io, pandas as pd
from Bio import Phylo

TREE = "/home/m_s_i/nlr-project/results/nbarc_fast.nwk"
tree = Phylo.read(TREE, "newick")
pat = re.compile(r"^([A-Za-z]+)_((?:XP|NP|WP)_\d+)(?:\.\d+)?_(.+)$")

rows, bad = [], []
for t in tree.get_terminals():
    m = pat.match(t.name)
    if m:
        rows.append({"leaf": t.name, "tree_species": m.group(1), "refseq": m.group(2), "nlr_class": m.group(3)})
    else:
        bad.append(t.name)
leaves = pd.DataFrame(rows)
print("leaves:", len(rows) + len(bad), "| parsed:", len(rows), "| unparsed:", len(bad), bad[:3])
print(leaves["tree_species"].value_counts().to_string())

ids = sorted(leaves["refseq"].unique())
r = requests.post("https://rest.uniprot.org/idmapping/run",
                  data={"from": "RefSeq_Protein", "to": "UniProtKB", "ids": ",".join(ids)}, timeout=120)
r.raise_for_status()
job = r.json()["jobId"]
while True:
    s = requests.get(f"https://rest.uniprot.org/idmapping/status/{job}", timeout=120).json()
    if s.get("jobStatus") == "RUNNING":
        time.sleep(3); continue
    break
res = requests.get(f"https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job}",
                   params={"format": "tsv", "fields": "accession"}, timeout=300)
res.raise_for_status()
mp = pd.read_csv(io.StringIO(res.text), sep="\t")
mp.columns = ["refseq", "accession"]
print("RefSeq IDs submitted:", len(ids), "| mapped:", mp["refseq"].nunique())

m = leaves.merge(mp, on="refseq", how="left")
final = pd.read_csv("results/tables/final_set.csv")[["accession"]]
m["in_structure_set"] = m["accession"].isin(final["accession"])
m.to_csv("results/tables/tree_id_map.csv", index=False)

hit = m[m["in_structure_set"]].drop_duplicates("leaf")
print("\ntree leaves also in structure set:", len(hit), "of", leaves["leaf"].nunique())
print(hit["tree_species"].value_counts().to_string())
print("\nclass composition of overlap:")
print(hit["nlr_class"].value_counts().to_string())
