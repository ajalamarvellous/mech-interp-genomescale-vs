#!/usr/bin/env python3
"""Count how many mols.lmdb smi match the canonicalized decoy map."""
import json, sys
import lmdb
from rdkit import Chem

for target in sys.argv[1:]:
    mols_lmdb = f"/scratch/bundle/dude/data/protein/DUD-E/raw/all/{target}/mols.lmdb"
    act = f"/scratch/bundle/dude/data/protein/DUD-E/raw/all/{target}/actives_final.ism"
    dec = f"/scratch/bundle/dude/data/protein/DUD-E/raw/all/{target}/decoys_final.ism"
    import subprocess
    # build canonical map
    dm = {}
    for path, label in [(act, 0), (dec, 1)]:
        for line in open(path):
            parts = line.split()
            if not parts:
                continue
            m = Chem.MolFromSmiles(parts[0])
            if m:
                dm[Chem.MolToSmiles(m)] = label
    env = lmdb.open(mols_lmdb, subdir=False, readonly=True, lock=False)
    txn = env.begin()
    n = matched = 0
    for _, v in txn.cursor().iternext():
        import pickle
        e = pickle.loads(v)
        smi = e.get("smi", "")
        n += 1
        if smi in dm:
            matched += 1
    env.close()
    print(f"{target}: {n} entries, {matched} matched decoy map "
          f"({len(dm)} unique map keys)")
    if n > 0:
        print(f"  sample lmdb smi: {[pickle.loads(v).get('smi','') for _,v in list(txn.cursor().iternext()) and [] or []]}" if False else "")