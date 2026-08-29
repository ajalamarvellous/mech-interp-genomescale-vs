#!/usr/bin/env python3
"""
ICBINB-BIO pilot core v2.

Subcommands:
  labels           -- geometric/artifact labels from a DrugCLIP mols.lmdb -> CSV
  probes           -- linear probes + control tasks (embeddings.npz + labels) -> JSON
  chirality-prep   -- build custom lmdb of enantiomer/rotated pairs -> lmdb + manifest
  chirality-analyze-- embedding pkl cache + manifest -> JSON

Embeddings are produced OUTSIDE this script by DrugCLIP's own retrieval.py CLI,
which caches pickle([reps, names]) per lmdb. Adapter converts pkl -> npz.
"""
import argparse, json, os, pickle, sys
import numpy as np
import pandas as pd

POLAR = {"N", "O", "P", "S"}

def quiet_read_lmdb(path):
    import lmdb
    env = lmdb.open(path, subdir=False, readonly=True, lock=False,
                    readahead=False, meminit=False, max_readers=256)
    out = [pickle.loads(v) for _, v in env.begin().cursor().iternext()]
    env.close()
    return out

def as_coords(x):
    a = np.asarray(x, dtype=np.float32)
    return a[0] if a.ndim == 3 else a

def contact_stats(lig_xy, pkt_xy, lig_sym, pkt_sym, cutoff=4.5):
    from scipy.spatial.distance import cdist
    hit = cdist(lig_xy, pkt_xy) < cutoff
    total_pairs = int(hit.sum())
    lig_polar = np.array([s in POLAR for s in lig_sym])
    pkt_polar = np.array([s in POLAR for s in pkt_sym])
    any_polar = np.outer(lig_polar, np.ones(len(pkt_sym), bool)) | \
                np.outer(np.ones(len(lig_sym), bool), pkt_polar)
    polar_pairs = int((hit & any_polar).sum())
    hydro_pairs = int((hit & np.outer(~lig_polar, ~pkt_polar)).sum())
    frac = hydro_pairs / total_pairs if total_pairs else float("nan")
    return total_pairs, polar_pairs, frac

# ---------------------------------------------------------------- labels ----
def cmd_labels(args):
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    mols = quiet_read_lmdb(args.mols_lmdb)
    print(f"entries: {len(mols)}; keys of first: {list(mols[0].keys())}", flush=True)
    rows = []
    for i, e in enumerate(mols):
        smi = e.get("smi") or ""
        sym = [str(a) for a in e.get("atoms", [])]
        xy = as_coords(e.get("coordinates"))
        rec = dict(mol_key=i, smi=smi, n_atoms=len(sym))
        if "pocket" in e:
            rec["pdbid"] = e.get("pocket")
        if e.get("pocket_coordinates") is not None:
            psym = [str(a) for a in e.get("pocket_atoms", [])]
            pxy = as_coords(e.get("pocket_coordinates"))
            t, p, hf = contact_stats(xy, pxy, sym, psym)
            rec.update(contact_pairs=t, polar_pairs=p, hydro_frac=hf,
                       n_pocket_atoms=len(psym))
        m = Chem.MolFromSmiles(smi)
        rec["smiles_ok"] = m is not None
        try:
            rec["scaffold"] = MurckoScaffold.MurckoScaffoldSmiles(smiles=smi, includeChirity=False) if m else ""
        except Exception:
            rec["scaffold"] = ""
        # count ASSIGNED stereocenters only (R/S tags); excludes unassigned/meso
        n_stereo = 0
        if m is not None:
            try:
                centers = Chem.FindMolChiralCenters(m, includeUnassigned=False,
                                                    useLegacyImplementation=False)
                n_stereo = sum(1 for _, tag in centers if tag in ("R", "S"))
            except Exception:
                n_stereo = 0
        rec["n_stereo"] = n_stereo
        rows.append(rec)
        if i >= args.max_rows - 1:
            break
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    df.to_csv(args.out, index=False)
    print(f"wrote {args.out}: {df.shape}")
    for c in ["contact_pairs", "polar_pairs", "hydro_frac"]:
        if c in df:
            print(c, df[c].describe().to_dict())

# ---------------------------------------------------------------- probes ----
def _fit_probe(X, y, grouped=None):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.model_selection import StratifiedKFold, GroupKFold
    from sklearn.metrics import roc_auc_score, accuracy_score
    res = {"aurocs": [], "accs": [], "ctrl_aurocs": [], "ctrl_accs": []}
    splitter = (GroupKFold(n_splits=5) if grouped is not None
                else StratifiedKFold(n_splits=5, shuffle=True, random_state=0))
    rng = np.random.default_rng(0)
    for tr, te in splitter.split(X, y, groups=grouped):
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, C=1.0))
        clf.fit(X[tr], y[tr])
        p = clf.predict_proba(X[te])[:, 1]
        res["aurocs"].append(roc_auc_score(y[te], p))
        res["accs"].append(accuracy_score(y[te], p > 0.5))
        y_shuf = rng.permutation(y)
        cc = make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, C=1.0))
        cc.fit(X[tr], y_shuf[tr])
        pc = cc.predict_proba(X[te])[:, 1]
        res["ctrl_aurocs"].append(roc_auc_score(y_shuf[te], pc))
        res["ctrl_accs"].append(accuracy_score(y_shuf[te], pc > 0.5))
    out = {}
    for k, v in res.items():
        out[k.replace("aurocs", "auroc_mean").replace("accs", "acc_mean")] = float(np.mean(v))
        out[k.replace("aurocs", "auroc_sd").replace("accs", "acc_sd")] = float(np.std(v))
    return out

def cmd_probes(args):
    df = pd.read_csv(args.labels)
    z = np.load(args.emb)["z_mol"]
    assert len(z) == len(df), f"emb rows {len(z)} != label rows {len(df)}"
    tasks = {}
    if args.decoy_map and os.path.exists(args.decoy_map):
        from rdkit import Chem
        dm = json.load(open(args.decoy_map))          # {canonical_smi: 0/1}
        def canon(smi):
            try:
                m = Chem.MolFromSmiles(smi)
                return Chem.MolToSmiles(m) if m else smi
            except Exception:
                return smi
        df["is_decoy"] = df["smi"].map(lambda s: dm.get(canon(s), None))
        tasks["decoy_vs_active"] = df["is_decoy"]
    if "polar_pairs" in df and df["polar_pairs"].notna().sum() > 100:
        tasks["high_vs_low_polar"] = (df["polar_pairs"] > df["polar_pairs"].median()).astype(int)
        tasks["high_vs_low_total_contacts"] = (df["contact_pairs"] > df["contact_pairs"].median()).astype(int)
    out = {}
    for name, ycol in tasks.items():
        mask = ycol.notna().values
        X, yy = z[mask], ycol[mask].astype(int).values
        if len(np.unique(yy)) < 2 or mask.sum() < 50:
            continue
        r = _fit_probe(X, yy)
        if "scaffold" in df:
            g = df.loc[mask, "scaffold"].fillna("NA").values
            if len(np.unique(g)) > 5:
                rg = _fit_probe(X, yy, grouped=g)
                r["grouped_auroc_mean"] = rg["auroc_mean"]
                r["grouped_ctrl_auroc_mean"] = rg["ctrl_auroc_mean"]
        r["n"] = int(mask.sum()); r["pos_frac"] = float(yy.mean())
        out[name] = r
        print(name, json.dumps(r), flush=True)
    json.dump(out, open(args.out, "w"), indent=2)
    print(f"wrote {args.out}")

# ---------------------------------------------------- chirality: prep ----
def cmd_chirality_prep(args):
    """Build lmdb with entries: E{i}_R (conf), E{i}_S (mirror), E{i}_Q (proper rotation).
    Encoder sees only atoms+coords, so the mirror IS the enantiomer geometrically."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    import lmdb as lmdb_mod
    df = pd.read_csv(args.labels)
    rng = np.random.default_rng(0)
    idx = rng.permutation(len(df))
    env = lmdb_mod.open(args.out_lmdb, subdir=False, lock=False, map_size=1 << 33)
    manifest = []
    written = 0
    with env.begin(write=True) as txn:
        for j in idx:
            if written >= args.max_pairs:
                break
            r = df.iloc[j]
            if not r.get("smiles_ok"):
                continue
            if int(r.get("n_stereo") or 0) < args.min_stereo:
                continue
            m = Chem.MolFromSmiles(r["smi"])
            if m is None or m.GetNumAtoms() > 60 or m.GetNumAtoms() < 6:
                continue
            mh = Chem.AddHs(m)
            ps = AllChem.ETKDGv3(); ps.randomSeed = int(rng.integers(1 << 30))
            if AllChem.EmbedMolecule(mh, ps) != 0:
                continue
            try:
                AllChem.MMFFOptimizeMoleculeConfs(mh, numThreads=1)
            except Exception:
                pass
            mh = Chem.RemoveHs(mh)
            xyz = mh.GetConformer().GetPositions().astype(np.float32)
            syms = [a.GetSymbol() for a in mh.GetAtoms()]
            entry = {
                "atoms": syms,
                "coordinates": [xyz.tolist()],     # match train-lmdb schema (list of confs)
                "smi": f"E{written}",
                "mol": None,
            }
            for suffix, mat in (("R", xyz),
                                ("S", xyz * np.array([-1, 1, 1], dtype=np.float32)),
                                ("Q", xyz * np.array([1, -1, -1], dtype=np.float32))):
                e2 = dict(entry); e2["smi"] = f"E{written}{suffix}"
                e2["coordinates"] = [mat]
                txn.put(e2["smi"].encode(), pickle.dumps(e2))
            manifest.append(dict(pair=f"E{written}", smi=r["smi"]))
            written += 1
    env.close()
    json.dump(manifest, open(args.manifest, "w"))
    print(f"wrote {written} triplets (R/S/Q) to {args.out_lmdb}; manifest {args.manifest}")

# ------------------------------------------------- chirality: analyze ----
def cmd_chirality_analyze(args):
    reps, names = pickle.load(open(args.emb_pkl, "rb"))
    reps = np.asarray(reps); names = list(names)
    lut = {n: i for i, n in enumerate(names)}
    man = json.load(open(args.manifest))
    d_enant, d_rot, tags = [], [], []
    Z = {}
    for rec in man:
        p = rec["pair"]
        try:
            zR, zS, zQ = reps[lut[p + "R"]], reps[lut[p + "S"]], reps[lut[p + "Q"]]
        except KeyError:
            continue
        d_enant.append(float(np.linalg.norm(zR - zS)))
        d_rot.append(float(np.linalg.norm(zR - zQ)))
        Z[p] = zR
        tags.append(p)
    P = np.stack([Z[t] for t in tags])
    ii, jj = np.triu_indices(len(P), k=1)
    d_rand = np.linalg.norm(P[ii] - P[jj], axis=1)
    # bootstrap CI on the ratio
    rng = np.random.default_rng(1)
    ratios = []
    de = np.array(d_enant)
    for _ in range(2000):
        s1 = rng.choice(de, len(de)); s2 = rng.choice(d_rand, len(d_rand))
        ratios.append(np.median(s1) / np.median(s2))
    res = {
        "n_triplets": len(d_enant),
        "d_enantiomer_median": float(np.median(de)),
        "d_enantiomer_iqr": [float(np.percentile(de, 25)), float(np.percentile(de, 75))],
        "d_same_mol_rotated_median": float(np.median(d_rot)),
        "d_random_pair_median": float(np.median(d_rand)),
        "ratio_enant_over_random_median": float(np.median(ratios)),
        "ratio_ci95": [float(np.percentile(ratios, 2.5)), float(np.percentile(ratios, 97.5))],
    }
    json.dump(res, open(args.out, "w"), indent=2)
    print(json.dumps(res, indent=2))

# -------------------------------------------------------------------- main --
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    L = sub.add_parser("labels"); L.add_argument("--mols-lmdb", required=True)
    L.add_argument("--out", default="/scratch/work/labels.csv")
    L.add_argument("--max-rows", type=int, default=100000)
    P = sub.add_parser("probes"); P.add_argument("--emb", required=True)
    P.add_argument("--labels", required=True)
    P.add_argument("--decoy-map", default="")
    P.add_argument("--out", default="/scratch/work/probe_results.json")
    CP = sub.add_parser("chirality-prep"); CP.add_argument("--labels", required=True)
    CP.add_argument("--out-lmdb", default="/scratch/work/chiral.lmdb")
    CP.add_argument("--manifest", default="/scratch/work/chiral_manifest.json")
    CP.add_argument("--max-pairs", type=int, default=300)
    CP.add_argument("--min-stereo", type=int, default=1)
    CA = sub.add_parser("chirality-analyze"); CA.add_argument("--emb-pkl", required=True)
    CA.add_argument("--manifest", required=True)
    CA.add_argument("--out", default="/scratch/work/chirality.json")
    args = ap.parse_args()
    {"labels": cmd_labels, "probes": cmd_probes,
     "chirality-prep": cmd_chirality_prep,
     "chirality-analyze": cmd_chirality_analyze}[args.cmd](args)
