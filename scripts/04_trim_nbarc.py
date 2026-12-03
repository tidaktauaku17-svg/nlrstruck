import pandas as pd
from Bio.PDB import PDBParser, PDBIO, Select

# Parse hmmsearch --domtblout (space separated, '#' comment lines)
rows = []
for line in open("data/raw/nbarc.domtbl"):
    if line.startswith("#"):
        continue
    p = line.split()
    # target name = p[0]; env from/to = p[19], p[20]
    acc = p[0].split("|")[1] if "|" in p[0] else p[0]
    rows.append({"accession": acc, "start": int(p[19]), "end": int(p[20]),
                 "i_evalue": float(p[12])})
d = pd.DataFrame(rows)
d = d[d["i_evalue"] < 1e-5].sort_values(["accession", "start"])
GAP = 60   # merge hits closer than this many residues
merged = []
for acc, g in d.groupby("accession"):
    blocks = []
    for r in g.itertuples():
        if blocks and r.start - blocks[-1]["end"] <= GAP:
            blocks[-1]["end"] = max(blocks[-1]["end"], r.end)
            blocks[-1]["i_evalue"] = min(blocks[-1]["i_evalue"], r.i_evalue)
        else:
            blocks.append({"accession": acc, "start": r.start,
                           "end": r.end, "i_evalue": r.i_evalue})
    merged.append(min(blocks, key=lambda x: x["i_evalue"]))
d = pd.DataFrame(merged)
d["span"] = d["end"] - d["start"] + 1
print(d["span"].describe())
d.to_csv("results/tables/nbarc_boundaries.csv", index=False)

class Region(Select):
    def __init__(self, s, e): self.s, self.e = s, e
    def accept_residue(self, res):
        return self.s <= res.get_id()[1] <= self.e

parser, io = PDBParser(QUIET=True), PDBIO()
for _, r in d.iterrows():
    try:
        st = parser.get_structure("x", f"data/structures_full/{r.accession}.pdb")
    except FileNotFoundError:
        continue
    io.set_structure(st)
    io.save(f"data/structures_nbarc/{r.accession}_nbarc.pdb", Region(r.start, r.end))
print("trimmed:", len(d))
