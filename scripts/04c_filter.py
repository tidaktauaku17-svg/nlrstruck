import pandas as pd, shutil, pathlib

MIN_LEN, MIN_PLDDT = 120, 70
df = pd.read_csv("results/tables/plddt_nbarc.csv")
print("start:", len(df))
a = df[df["n_res_nbarc"] >= MIN_LEN]
print(f"after length >= {MIN_LEN}:", len(a))
b = a[a["plddt_nbarc"] >= MIN_PLDDT]
print(f"after NB-ARC pLDDT >= {MIN_PLDDT}:", len(b))
print("\nFinal set by species:")
print(b["species"].value_counts())

b.to_csv("results/tables/final_set.csv", index=False)
out = pathlib.Path("data/structures_nbarc_filtered")
out.mkdir(exist_ok=True)
for old in out.glob("*.pdb"):
    old.unlink()
for acc in b["accession"]:
    shutil.copy(f"data/structures_nbarc/{acc}_nbarc.pdb", out / f"{acc}_nbarc.pdb")
print("copied:", len(list(out.glob("*.pdb"))))
