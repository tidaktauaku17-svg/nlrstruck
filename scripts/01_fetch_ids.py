import requests, pandas as pd, io

# Taxonomy IDs: verify each on UniProt Taxonomy before running
species = {
    "Solanum lycopersicum": 4081,   # tomato
    "Solanum tuberosum": 4113,      # potato
    "Capsicum annuum": 4072,        # pepper
    "Nicotiana tabacum": 4097,      # tobacco
}

rows = []
for name, taxid in species.items():
    q = f"(organism_id:{taxid}) AND (xref:pfam-PF00931)"
    url = "https://rest.uniprot.org/uniprotkb/stream"
    params = {"query": q, "format": "tsv",
              "fields": "accession,id,organism_name,length,protein_name"}
    r = requests.get(url, params=params, timeout=120)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text), sep="\t")
    df["species"] = name
    rows.append(df)
    print(name, len(df))

all_df = pd.concat(rows, ignore_index=True)
all_df.to_csv("data/raw/uniprot_nbarc.tsv", sep="\t", index=False)
all_df[["Entry"]].to_csv("data/ids/accessions.txt", index=False, header=False)
print("total:", len(all_df))
