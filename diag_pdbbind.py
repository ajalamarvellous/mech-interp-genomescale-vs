#!/usr/bin/env python3
"""Diagnose why few PDBBind complexes pass the builder."""
import os, sys
from rdkit import Chem

combine = sys.argv[1]
subdirs = sorted(os.listdir(combine))
print(f"total dirs: {len(subdirs)}")
stats = {"no_sdf": 0, "no_conf": 0, "no_pocket": 0, "no_contacts": 0, "ok": 0, "too_big": 0}
examples = {}
for d in subdirs[:2000]:
    dp = os.path.join(combine, d)
    lig = os.path.join(dp, f"{d}_ligand.sdf")
    pkt = os.path.join(dp, f"{d}_pocket6A.pdb")
    if not os.path.exists(lig):
        stats["no_sdf"] += 1; continue
    suppl = Chem.SDMolSupplier(lig, removeHs=True, sanitize=False)
    m = None
    for mm in suppl:
        if mm is not None and mm.GetNumConformers() > 0:
            m = mm; break
    if m is None:
        stats["no_conf"] += 1; examples.setdefault("no_conf", d); continue
    if m.GetNumAtoms() > 120 or m.GetNumAtoms() < 4:
        stats["too_big"] += 1; continue
    if not os.path.exists(pkt):
        stats["no_pocket"] += 1; examples.setdefault("no_pocket", d); continue
    stats["ok"] += 1
print(stats)
print("examples:", examples)
# show one no_conf and one no_pocket detail
for key in ("no_conf", "no_pocket"):
    if key in examples:
        d = examples[key]
        dp = os.path.join(combine, d)
        print(f"-- {key}: {d}")
        print("  sdf exists:", os.path.exists(os.path.join(dp, f"{d}_ligand.sdf")))
        print("  pocket6A exists:", os.path.exists(os.path.join(dp, f"{d}_pocket6A.pdb")))
        for fn in os.listdir(dp):
            print("   ", fn)