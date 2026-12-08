import pandas as pd, pathlib
from Bio.PDB import PDBParser, PDBIO, Select

b = pd.read_csv("results/tables/nbarc_boundaries.csv").set_index("accession")
q = pd.read_csv("results/tables/region_qc.csv")

nt = q[(q.nterm_len >= 80) & (q.nterm_plddt >= 70)]
post = q[(q.post_len >= 150) & (q.post_plddt >= 70)]
print("N-terminal set:", len(nt), "| ARC/LRR set:", len(post))
nt[["accession", "species", "nterm_len", "nterm_plddt"]].to_csv("results/tables/nterm_set.csv", index=False)
post[["accession", "species", "post_len", "post_plddt"]].to_csv("results/tables/post_set.csv", index=False)

class Rng(Select):
    def __init__(self, lo, hi): self.lo, self.hi = lo, hi
    def accept_residue(self, r): return self.lo <= r.get_id()[1] <= self.hi

parser, io = PDBParser(QUIET=True), PDBIO()
for tag, df in (("nterm", nt), ("post", post)):
    out = pathlib.Path(f"data/structures_{tag}")
    out.mkdir(exist_ok=True)
    for old in out.glob("*.pdb"):
        old.unlink()
    for acc in df["accession"]:
        s, e = int(b.loc[acc, "start"]), int(b.loc[acc, "end"])
        st = parser.get_structure("x", f"data/structures_full/{acc}.pdb")
        io.set_structure(st)
        lo, hi = (1, s - 1) if tag == "nterm" else (e + 1, 10**6)
        io.save(str(out / f"{acc}_{tag}.pdb"), Rng(lo, hi))
    print(tag, "files:", len(list(out.glob("*.pdb"))))
