#!/usr/bin/env bash
# Full smoke run on the retrieval example: embed -> labels -> probes -> chirality.
set -u
export PATH="$HOME/.local/bin:$PATH"
cd /scratch
W=/scratch/work; mkdir -p $W
M=/scratch/marks.txt
echo "MARK smoke_start $(date -Iseconds)" >> $M

echo "== 1. EMBED retrieval example =="
bash ~/icbinb-pilot/embed_cli.sh /scratch/bundle/retrieval/mols.lmdb /scratch/bundle/retrieval/pocket.lmdb /scratch/emb_smoke 2>&1 | tail -6

echo "== 2. CONVERT pkl -> npz =="
python3 ~/icbinb-pilot/pkl_to_npz.py /scratch/emb_smoke/mols.lmdb.pkl $W/z_mol_smoke.npz || exit 1
python3 ~/icbinb-pilot/pkl_to_npz.py /scratch/emb_smoke/pocket.lmdb.pkl $W/z_pkt_smoke.npz || true

echo "== 3. LABELS from mols.lmdb =="
python3 ~/icbinb-pilot/pilot_core.py labels --mols-lmdb /scratch/bundle/retrieval/mols.lmdb --out $W/labels_smoke.csv --max-rows 200000 2>&1 | tail -8

echo "== 4. PROBES (scaffold tasks only if no pocket fields) =="
python3 ~/icbinb-pilot/pilot_core.py probes --emb $W/z_mol_smoke.npz --labels $W/labels_smoke.csv --out $W/probe_smoke.json 2>&1 | tail -10

echo "== 5. CHIRALITY prep =="
python3 ~/icbinb-pilot/pilot_core.py chirality-prep --labels $W/labels_smoke.csv --out-lmdb $W/chiral.lmdb --manifest $W/chiral_manifest.json --max-pairs 300 2>&1 | tail -3

echo "== 6. CHIRALITY embed (mol side only; reuse pocket file) =="
bash ~/icbinb-pilot/embed_cli.sh $W/chiral.lmdb /scratch/bundle/retrieval/pocket.lmdb /scratch/emb_chiral 2>&1 | tail -4

echo "== 7. CHIRALITY analyze =="
python3 ~/icbinb-pilot/pilot_core.py chirality-analyze --emb-pkl /scratch/emb_chiral/chiral.lmdb.pkl --manifest $W/chiral_manifest.json --out $W/chirality.json 2>&1 | tail -20

echo "MARK smoke_done $(date -Iseconds)" >> $M
echo "== SMOKE COMPLETE =="
