import glob, pathlib, pandas as pd
from Bio.PDB import PDBParser

parser = PDBParser(QUIET=True)
rows = []
for f in glob.glob("data/structures_nbarc/*_nbarc.pdb"):
    s = parser.get_structure("x", f)
    vals = [a.get_bfactor() for a in s.get_atoms() if a.get_id() == "CA"]
    if vals:
        rows.append({"accession": pathlib.Path(f).stem.replace("_nbarc", ""),
                     "n_res_nbarc": len(vals),
                     "plddt_nbarc": sum(vals) / len(vals)})
df = pd.DataFrame(rows)
full = pd.read_csv("results/tables/plddt_full_length.csv")[["accession", "species", "mean_plddt"]]
df = df.merge(full, on="accession", how="left")
df.to_csv("results/tables/plddt_nbarc.csv", index=False)

print(df["plddt_nbarc"].describe().round(1))
print("\nNB-ARC pLDDT below 70:", (df["plddt_nbarc"] < 70).sum(), "of", len(df))
for t in (80, 100, 120):
    print(f"domain length < {t}:", (df["n_res_nbarc"] < t).sum())
print("\nBy species:")
print(df.groupby("species")["plddt_nbarc"].agg(["count", "mean"]).round(1))
