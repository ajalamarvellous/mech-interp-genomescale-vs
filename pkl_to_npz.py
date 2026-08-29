#!/usr/bin/env python3
"""Convert DrugCLIP emb cache pkl([reps, names]) -> npz + names.json."""
import pickle, numpy as np, json, sys
pkl_path, out_npz = sys.argv[1], sys.argv[2]
reps, names = pickle.load(open(pkl_path, "rb"))
reps = np.asarray(reps, dtype=np.float32)
json.dump(list(names), open(out_npz.replace(".npz", "_names.json"), "w"))
np.savez(out_npz, z=reps, z_mol=reps)
print(f"{pkl_path}: z{reps.shape} -> {out_npz}; n_names={len(names)}; first3={names[:3]}")
