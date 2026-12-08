import pandas as pd

b = pd.read_csv("results/tables/nbarc_boundaries.csv").set_index("accession")
final = pd.read_csv("results/tables/final_set.csv")[["accession", "species"]]

rows = []
for acc, sp in zip(final["accession"], final["species"]):
    s, e = int(b.loc[acc, "start"]), int(b.loc[acc, "end"])
    nt, ct, total = [], [], 0
    for line in open(f"data/structures_full/{acc}.pdb"):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            r, p = int(line[22:26]), float(line[60:66])
            total += 1
            if r < s: nt.append(p)
            elif r > e: ct.append(p)
    rows.append({"accession": acc, "species": sp, "total": total,
                 "nterm_len": len(nt), "nterm_plddt": sum(nt)/len(nt) if nt else None,
                 "post_len": len(ct), "post_plddt": sum(ct)/len(ct) if ct else None})
df = pd.DataFrame(rows)
df.to_csv("results/tables/region_qc.csv", index=False)

print(df[["nterm_len", "nterm_plddt", "post_len", "post_plddt"]].describe().round(1))
for name in ("nterm", "post"):
    for L in (80, 150):
        ok = (df[f"{name}_len"] >= L) & (df[f"{name}_plddt"] >= 70)
        print(f"{name}: length >= {L} and pLDDT >= 70:", int(ok.sum()), "of", len(df))
