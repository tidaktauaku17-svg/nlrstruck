import requests, pathlib, pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed

MIN_LEN = 300      # skip likely fragments; set to 0 to download everything
WORKERS = 8        # parallel downloads; keep this modest to be polite to the server

out = pathlib.Path("data/structures_full")
out.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv("data/raw/uniprot_nbarc.tsv", sep="\t")
accs = meta.loc[meta["Length"] >= MIN_LEN, "Entry"].tolist()
print("proteins to fetch:", len(accs), "of", len(meta))

def fetch(acc):
    dest = out / f"{acc}.pdb"
    if dest.exists():
        return acc, True
    try:
        r = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=30)
        if r.status_code != 200:
            return acc, False
        pdb_url = r.json()[0]["pdbUrl"]
        dest.write_bytes(requests.get(pdb_url, timeout=60).content)
        return acc, True
    except Exception:
        return acc, False

missing, done = [], 0
with ThreadPoolExecutor(max_workers=WORKERS) as ex:
    for fut in as_completed([ex.submit(fetch, a) for a in accs]):
        acc, ok = fut.result()
        done += 1
        if not ok:
            missing.append(acc)
        if done % 100 == 0:
            print(done, "/", len(accs))

open("data/ids/missing_structures.txt", "w").write("\n".join(missing))
print("downloaded:", len(list(out.glob("*.pdb"))), "missing:", len(missing))
