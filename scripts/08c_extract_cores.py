import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

b = pd.read_csv("results/tables/nbarc_boundaries.csv").set_index("accession")
final = pd.read_csv("results/tables/final_set.csv")["accession"]
seqs = {r.id.split("|")[1]: r for r in SeqIO.parse("data/raw/nlr.fasta", "fasta")}

recs = []
for a in final:
    s, e = int(b.loc[a, "start"]), int(b.loc[a, "end"])
    recs.append(SeqRecord(seqs[a].seq[s-1:e], id=a, description=""))
SeqIO.write(recs, "data/raw/nbarc_cores.faa", "fasta")
print("cores written:", len(recs))
