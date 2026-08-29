#!/usr/bin/env python3
"""Build {canonical_smiles: 0|1} decoy map from DUD-E .ism files.
Canonicalizes both actives and decoys with RDKit so the map matches
the canonical smi stored in mols.lmdb entries."""
import json, sys
from rdkit import Chem

out = {}
for path, label in [(sys.argv[1], 0), (sys.argv[2], 1)]:  # actives=0, decoys=1
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            m = Chem.MolFromSmiles(parts[0])
            if m is None:
                continue
            out[Chem.MolToSmiles(m)] = label
json.dump(out, open(sys.argv[3], "w"))
print(f"decoy map: {sum(1 for v in out.values() if v==0)} actives, "
      f"{sum(1 for v in out.values() if v==1)} decoys -> {sys.argv[3]}")