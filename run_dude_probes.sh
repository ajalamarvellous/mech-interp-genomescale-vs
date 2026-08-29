#!/usr/bin/env bash
# Real probe experiment: DUD-E targets (decoy_vs_active) + PDBBind (contact physics).
set -u
export PATH="$HOME/.local/bin:$PATH"
cd /scratch
W=/scratch/work; mkdir -p $W
M=/scratch/marks.txt
echo "MARK dude_probes_start $(date -Iseconds)" >> $M

DUDE_ALL=/scratch/bundle/dude/data/protein/DUD-E/raw/all
echo "== DUD-E targets with mols.lmdb =="
TARGETS=$(find "$DUDE_ALL" -maxdepth 2 -name "mols.lmdb" 2>/dev/null | head -3)
echo "targets: $TARGETS"
[ -z "$TARGETS" ] && { echo "NO DUD-E TARGETS FOUND"; exit 1; }

for MOLLMDB in $TARGETS; do
  TDIR=$(dirname "$MOLLMDB")
  TNAME=$(basename "$TDIR")
  echo "===== TARGET $TNAME ====="
  python3 -c "
import lmdb
env = lmdb.open('$MOLLMDB', subdir=False, readonly=True, lock=False)
print('entries:', env.stat()['entries'])"
  ACT=$(find "$TDIR" -maxdepth 1 -name "actives_final.ism" | head -1)
  DEC=$(find "$TDIR" -maxdepth 1 -name "decoys_final.ism" | head -1)
  PKT=$(find "$TDIR" -maxdepth 1 -name "pocket.lmdb" | head -1)
  echo "actives=$ACT decoys=$DEC pocket=$PKT"
  bash ~/icbinb-pilot/embed_cli.sh "$MOLLMDB" "$PKT" "/scratch/emb_$TNAME" 2>&1 | grep -v "^fused" | tail -3
  python3 ~/icbinb-pilot/pkl_to_npz.py "/scratch/emb_$TNAME/$(basename $MOLLMDB).pkl" "$W/z_$TNAME.npz"
  python3 ~/icbinb-pilot/pilot_core.py labels --mols-lmdb "$MOLLMDB" --out "$W/labels_$TNAME.csv" --max-rows 200000 2>&1 | tail -3
  if [ -n "$ACT" ] && [ -n "$DEC" ]; then
    python3 ~/icbinb-pilot/make_decoy_map.py "$ACT" "$DEC" "$W/decoymap_$TNAME.json"
    python3 ~/icbinb-pilot/pilot_core.py probes --emb "$W/z_$TNAME.npz" --labels "$W/labels_$TNAME.csv" --decoy-map "$W/decoymap_$TNAME.json" --out "$W/probes_$TNAME.json" 2>&1 | tail -6
  else
    python3 ~/icbinb-pilot/pilot_core.py probes --emb "$W/z_$TNAME.npz" --labels "$W/labels_$TNAME.csv" --out "$W/probes_$TNAME.json" 2>&1 | tail -6
  fi
done

echo "== PDBBind combineset =="
PB=/scratch/bundle/pdbbind
if [ ! -d "$PB" ]; then
  mkdir -p "$PB"
  python3 - <<'EOF'
import zipfile
with zipfile.ZipFile('/scratch/bundle/pdbbind_2020_combineset.zip') as z:
    names = z.namelist()
    print('zip entries:', len(names))
    for n in names[:15]: print(n)
    z.extractall('/scratch/bundle/pdbbind')
print('PDBBIND_UNZIP_OK')
EOF
fi
echo "--- pdbbind lmdb search ---"
find $PB -name "*.lmdb" 2>/dev/null | head -5
PBLMDB=$(find $PB -name "*.lmdb" 2>/dev/null | head -1)
echo "pdbbind lmdb: $PBLMDB"
if [ -n "$PBLMDB" ]; then
  python3 - <<EOF
import pickle, lmdb
env = lmdb.open('$PBLMDB', subdir=False, readonly=True, lock=False)
print('entries:', env.stat()['entries'])
k, v = next(env.begin().cursor().iternext())
e = pickle.loads(v)
print('keys:', list(e.keys()))
EOF
  python3 ~/icbinb-pilot/subset_lmdb.py "$PBLMDB" "$W/pdbbind40k.lmdb" 40000
  bash ~/icbinb-pilot/embed_cli.sh "$W/pdbbind40k.lmdb" "/scratch/bundle/retrieval/pocket.lmdb" "/scratch/emb_pdbbind" 2>&1 | grep -v "^fused" | tail -3
  python3 ~/icbinb-pilot/pkl_to_npz.py "/scratch/emb_pdbbind/pdbbind40k.lmdb.pkl" "$W/z_pdbbind.npz"
  python3 ~/icbinb-pilot/pilot_core.py labels --mols-lmdb "$W/pdbbind40k.lmdb" --out "$W/labels_pdbbind.csv" --max-rows 40000 2>&1 | tail -5
  python3 ~/icbinb-pilot/pilot_core.py probes --emb "$W/z_pdbbind.npz" --labels "$W/labels_pdbbind.csv" --out "$W/probes_pdbbind.json" 2>&1 | tail -8
else
  echo "NO PDBBind LMDB FOUND"
  find $PB -maxdepth 2 | head -20
fi

echo "MARK dude_probes_done $(date -Iseconds)" >> $M
echo "== DUDE+PDBBIND PROBES COMPLETE =="

echo "== CHIRAL-ONLY rerun (min_stereo=1) =="
# Use the first DUD-E target's labels (drug-like actives+decoys with stereocenters)
FIRST_LABELS=$(ls $W/labels_*.csv 2>/dev/null | grep -v smoke | head -1)
echo "labels source: $FIRST_LABELS"
if [ -n "$FIRST_LABELS" ]; then
  rm -f $W/chiral_stereo.lmdb
  python3 ~/icbinb-pilot/pilot_core.py chirality-prep --labels "$FIRST_LABELS" \
    --out-lmdb $W/chiral_stereo.lmdb --manifest $W/chiral_stereo_manifest.json \
    --max-pairs 300 --min-stereo 1 2>&1 | tail -2
  bash ~/icbinb-pilot/embed_cli.sh $W/chiral_stereo.lmdb /scratch/bundle/retrieval/pocket.lmdb /scratch/emb_chiral_stereo 2>&1 | grep -v "^fused" | tail -3
  python3 ~/icbinb-pilot/pilot_core.py chirality-analyze --emb-pkl /scratch/emb_chiral_stereo/chiral_stereo.lmdb.pkl \
    --manifest $W/chiral_stereo_manifest.json --out $W/chirality_stereo.json 2>&1 | tail -10
else
  echo "no labels csv found"
fi
echo "MARK stereo_chirality_done $(date -Iseconds)" >> $M