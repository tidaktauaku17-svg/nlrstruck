import requests, pathlib
from Bio import SeqIO
import io

have = {p.stem for p in pathlib.Path("data/structures_full").glob("*.pdb")}
taxids = [4081, 4113, 4072, 4097]
recs = []
for t in taxids:
    r = requests.get("https://rest.uniprot.org/uniprotkb/stream",
        params={"query": f"(organism_id:{t}) AND (xref:pfam-PF00931)", "format": "fasta"},
        timeout=120)
    r.raise_for_status()
    for rec in SeqIO.parse(io.StringIO(r.text), "fasta"):
        if rec.id.split("|")[1] in have:
            recs.append(rec)
SeqIO.write(recs, "data/raw/nlr.fasta", "fasta")
print("sequences written:", len(recs))
