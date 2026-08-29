#!/usr/bin/env python3
"""Build a DrugCLIP-format mols.lmdb (+ labels CSV) from raw PDBBind combine_set complexes.
Each entry: {atoms, coordinates, smi, pocket_atoms, pocket_coordinates} + geometric contact labels.
Usage: build_pdbbind_lmdb.py COMBINE_DIR OUT_LMDB OUT_CSV [max_complexes]
"""
import json, os, pickle, sys
import numpy as np
import lmdb
from rdkit import Chem

POLAR = {"N", "O", "P", "S"}

def parse_pdb_coords(path):
    """Return (coords, symbols) from ATOM records of a PDB file."""
    coords, syms = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                if line[76:78].strip() and line[76:78].strip().isalpha():
                    pass  # altloc ignore
                try:
                    x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                except ValueError:
                    continue
                coords.append((x, y, z))
                el = line[76:78].strip() or line[12:16].strip()
                syms.append(el)
    return np.asarray(coords, dtype=np.float32), syms

def contact_stats(lig_xy, pkt_xy, lig_sym, pkt_sym, cutoff=4.5):
    from scipy.spatial.distance import cdist
    if len(lig_xy) == 0 or len(pkt_xy) == 0:
        return 0, 0, float("nan"), 0
    hit = cdist(lig_xy, pkt_xy) < cutoff
    total = int(hit.sum())
    lig_polar = np.array([s in POLAR for s in lig_sym])
    pkt_polar = np.array([s in POLAR for s in pkt_sym])
    any_polar = np.outer(lig_polar, np.ones(len(pkt_sym), bool)) | np.outer(np.ones(len(lig_sym), bool), pkt_polar)
    polar = int((hit & any_polar).sum())
    hydro = int((hit & np.outer(~lig_polar, ~pkt_polar)).sum())
    frac = hydro / total if total else float("nan")
    return total, polar, frac, len(lig_xy)

def main():
    combine_dir, out_lmdb, out_csv, max_cx = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    from rdkit.Chem.Scaffolds import MurckoScaffold
    subdirs = sorted([d for d in os.listdir(combine_dir)
                      if os.path.isdir(os.path.join(combine_dir, d))])
    print(f"{len(subdirs)} complex dirs; max {max_cx}", flush=True)
    env = lmdb.open(out_lmdb, subdir=False, lock=False, map_size=1 << 36)
    rows = []
    written = 0
    with env.begin(write=True) as txn:
        for d in subdirs:
            if written >= max_cx:
                break
            dp = os.path.join(combine_dir, d)
            lig_sdf = os.path.join(dp, f"{d}_ligand.sdf")
            pocket = os.path.join(dp, f"{d}_pocket6A.pdb")
            if not os.path.exists(pocket):
                pocket = os.path.join(dp, f"{d}_pocket.pdb")
            if not os.path.exists(lig_sdf) or not os.path.exists(pocket):
                continue
            suppl = Chem.SDMolSupplier(lig_sdf, removeHs=True, sanitize=False)
            mol = None
            for m in suppl:
                if m is not None and m.GetNumConformers() > 0:
                    mol = m; break
            if mol is None or mol.GetNumAtoms() < 4 or mol.GetNumAtoms() > 120:
                continue
            try:
                Chem.SanitizeMol(mol)
            except Exception:
                continue
            xyz = mol.GetConformer().GetPositions().astype(np.float32)
            syms = [a.GetSymbol() for a in mol.GetAtoms()]
            pxy, psym = parse_pdb_coords(pocket)
            t, p, hf, nlig = contact_stats(xyz, pxy, syms, psym)
            if t == 0:
                continue  # no contacts -> likely ligand/pocket mismatch; skip
            smi = Chem.MolToSmiles(mol)
            entry = {
                "atoms": syms,
                "coordinates": [xyz],
                "smi": smi,
                "pocket_atoms": psym,
                "pocket_coordinates": [pxy],
            }
            txn.put(str(written).encode(), pickle.dumps(entry))
            try:
                scaf = MurckoScaffold.MurckoScaffoldSmiles(smiles=smi, includeChirity=False)
            except Exception:
                scaf = ""
            rows.append({"mol_key": written, "smi": smi, "pdb": d,
                         "contact_pairs": t, "polar_pairs": p, "hydro_frac": hf,
                         "n_atoms": nlig, "scaffold": scaf})
            written += 1
            if written % 500 == 0:
                print(f"... {written}", flush=True)
    env.close()
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    print(f"wrote {written} complexes -> {out_lmdb}; labels -> {out_csv}")

if __name__ == "__main__":
    main()