#!/usr/bin/env bash
# Embed any mols.lmdb (+optional pocket.lmdb) through DrugCLIP's own retrieval CLI.
# Usage: embed_cli.sh MOL_LMDB POCKET_LMDB EMB_DIR
set -u
export PATH="$HOME/.local/bin:$PATH"
MOL="$1"; PKT="$2"; EMB="$3"
cd /scratch/DrugCLIP
mkdir -p "$EMB"
python3 ./unimol/retrieval.py --user-dir ./unimol /scratch/DrugCLIP/data \
  --results-path /tmp/rc \
  --num-workers 8 --ddp-backend=c10d --batch-size 8 \
  --task drugclip --loss in_batch_softmax --arch drugclip \
  --max-pocket-atoms 256 \
  --fp16 --fp16-init-scale 4 --fp16-scale-window 256 --seed 1 \
  --path /scratch/bundle/checkpoint_best.pt \
  --mol-path "$MOL" \
  --pocket-path "$PKT" \
  --emb-dir "$EMB"
echo "MARK embed_done $EMB $(date -Iseconds)" >> /scratch/marks.txt
ls -la "$EMB"
