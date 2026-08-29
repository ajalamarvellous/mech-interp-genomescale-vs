#!/usr/bin/env bash
# Master run: DUD-E decoy probes + PDBBind contact probes + chiral-only rerun.
set -u
export PATH="$HOME/.local/bin:$PATH"
cd /scratch
W=/scratch/work; mkdir -p $W
M=/scratch/marks.txt
echo "MARK master_start $(date -Iseconds)" >> $M

DUDE_ALL=/scratch/bundle/dude/data/protein/DUD-E/raw/all
echo "== DUD-E targets =="
TARGETS=$(find "$DUDE_ALL" -maxdepth 2 -name "mols.lmdb" 2>/dev/null | head -3)
echo "targets: $TARGETS"

for MOLLMDB in $TARGETS; do
  TDIR=$(dirname "$MOLLMDB"); TNAME=$(basename "$TDIR")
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
  fi
done

echo "== PDBBind contact probes =="
PBC=/scratch/bundle/pdbbind/combine_set
ls "$PBC" | wc -l
python3 ~/icbinb-pilot/build_pdbbind_lmdb.py "$PBC" "$W/pdbbind.lmdb" "$W/labels_pdbbind.csv" 10000 2>&1 | tail -4
echo "--- embed pdbbind mols ---"
bash ~/icbinb-pilot/embed_cli.sh "$W/pdbbind.lmdb" /scratch/bundle/retrieval/pocket.lmdb "/scratch/emb_pdbbind" 2>&1 | grep -v "^fused" | tail -3
python3 ~/icbinb-pilot/pkl_to_npz.py "/scratch/emb_pdbbind/pdbbind.lmdb.pkl" "$W/z_pdbbind.npz"
echo "--- probes (contact physics tasks) ---"
python3 ~/icbinb-pilot/pilot_core.py probes --emb "$W/z_pdbbind.npz" --labels "$W/labels_pdbbind.csv" --out "$W/probes_pdbbind.json" 2>&1 | tail -8

echo "== CHIRAL-only rerun (min_stereo>=1) =="
FIRST_LABELS=$(ls $W/labels_*.csv 2>/dev/null | grep -v pdbbind | grep -v smoke | head -1)
echo "labels source: $FIRST_LABELS"
if [ -n "$FIRST_LABELS" ]; then
  rm -f $W/chiral_stereo.lmdb
  python3 ~/icbinb-pilot/pilot_core.py chirality-prep --labels "$FIRST_LABELS" \
    --out-lmdb $W/chiral_stereo.lmdb --manifest $W/chiral_stereo_manifest.json \
    --max-pairs 300 --min-stereo 1 2>&1 | tail -2
  bash ~/icbinb-pilot/embed_cli.sh $W/chiral_stereo.lmdb /scratch/bundle/retrieval/pocket.lmdb /scratch/emb_chiral_stereo 2>&1 | grep -v "^fused" | tail -3
  python3 ~/icbinb-pilot/pilot_core.py chirality-analyze --emb-pkl /scratch/emb_chiral_stereo/chiral_stereo.lmdb.pkl \
    --manifest $W/chiral_stereo_manifest.json --out $W/chirality_stereo.json 2>&1 | tail -10
fi

echo "== COLLECT RESULTS =="
ls -la $W/*.json
echo "MARK master_done $(date -Iseconds)" >> $M
echo "== MASTER RUN COMPLETE =="