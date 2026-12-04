import re, sys, pandas as pd
from Bio import SeqIO

old_fa = sys.argv[1]
final = set(pd.read_csv("results/tables/final_set.csv")["accession"])

ours = {}
for r in SeqIO.parse("data/raw/nlr.fasta", "fasta"):
    a = r.id.split("|")[1]
    if a in final:
        ours[a] = str(r.seq).replace("*", "")

tree_map = pd.read_csv("results/tables/tree_id_map.csv").drop_duplicates("leaf")
by_ref = {row.refseq: row for row in tree_map.itertuples()}

rows = []
for r in SeqIO.parse(old_fa, "fasta"):
    m = re.search(r"((?:XP|NP|WP)_\d+)", r.id + " " + r.description)
    if not m or m.group(1) not in by_ref:
        continue
    s = str(r.seq).replace("*", "")
    exact = [a for a, q in ours.items() if q == s]
    sub = exact or [a for a, q in ours.items() if len(s) >= 80 and (s in q or q in s)]
    rows.append({"leaf": by_ref[m.group(1)].leaf,
                 "tree_species": by_ref[m.group(1)].tree_species,
                 "nlr_class": by_ref[m.group(1)].nlr_class,
                 "accession": sub[0] if sub else None,
                 "n_candidates": len(sub),
                 "match": "exact" if exact else ("contained" if sub else "none")})
out = pd.DataFrame(rows)
out.to_csv("results/tables/tree_seq_map.csv", index=False)
print("old sequences with a tree leaf:", len(out), "of", len(tree_map))
print(out["match"].value_counts().to_string())
print("\nmatched, by tree species:")
print(out[out["match"] != "none"]["tree_species"].value_counts().to_string())
print("\nambiguous (>1 candidate):", (out["n_candidates"] > 1).sum())
