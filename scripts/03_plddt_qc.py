import glob, pathlib, pandas as pd
from Bio.PDB import PDBParser

parser = PDBParser(QUIET=True)
rows = []
for f in glob.glob("data/structures_full/*.pdb"):
    s = parser.get_structure("x", f)
    vals = [a.get_bfactor() for a in s.get_atoms() if a.get_id() == "CA"]
    if not vals:
        continue
    rows.append({"accession": pathlib.Path(f).stem,
                 "n_residues": len(vals),
                 "mean_plddt": sum(vals) / len(vals)})
df = pd.DataFrame(rows)

meta = pd.read_csv("data/raw/uniprot_nbarc.tsv", sep="\t")[["Entry", "species"]]
df = df.merge(meta, left_on="accession", right_on="Entry", how="left").drop(columns="Entry")
df.to_csv("results/tables/plddt_full_length.csv", index=False)

print(df["mean_plddt"].describe())
print("\nBelow 70:", (df["mean_plddt"] < 70).sum(), "of", len(df))
print("\nMean pLDDT by species:")
print(df.groupby("species")["mean_plddt"].agg(["count", "mean"]).round(1))
