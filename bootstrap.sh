#!/usr/bin/env bash
# Bootstrap: install env deps + download DrugCLIP bundle (fresh node setup).
set -u
cd /scratch
M=/scratch/marks.txt
echo "MARK boot_start $(date -Iseconds)" >> $M

echo "== ENV =="
nvidia-smi -L || true
python3 -V

PIP() { pip install --no-input --break-system-packages "$@" > /tmp/pip.log 2>&1 && echo "pip_ok: $1" >> $M || { echo "pip_FAIL: $1" >> $M; tail -5 /tmp/pip.log; }; }

echo "== TORCH =="
PIP torch --index-url https://download.pytorch.org/whl/cu124
python3 -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available())" || true

echo "== UNI-CORE =="
git clone --depth 1 https://github.com/dptech-corp/Uni-Core.git /scratch/Uni-Core 2>/dev/null && \
  pip install --no-input --break-system-packages --no-deps /scratch/Uni-Core > /tmp/pip_uc.log 2>&1 && echo "unicore install ok" >> $M || echo "unicore FAIL" >> $M
# loop to install missing imports
for i in 1 2 3 4 5; do
  python3 -c "import unicore" 2>/tmp/imp_err.txt && { echo "unicore import ok" >> $M; break; }
  MOD=$(grep -m1 "No module named" /tmp/imp_err.txt | sed "s/.*named '\([^']*\)'.*/\1/")
  [ -z "$MOD" ] && break
  BASE=$(echo "$MOD" | cut -d. -f1)
  PIP "$BASE"
done

echo "== DEPS =="
for d in rdkit lmdb selfies biopandas pandas scikit-learn tqdm gdown matplotlib einops ipython scipy; do PIP "$d"; done

echo "== CLONE DrugCLIP =="
git clone --depth 1 https://github.com/bowen-gao/DrugCLIP /scratch/DrugCLIP 2>/dev/null && echo "drugclip clone ok" >> $M || echo "drugclip clone FAIL" >> $M

echo "== DRIVE BUNDLE =="
mkdir -p /scratch/bundle
python3 -m gdown --folder "https://drive.google.com/drive/folders/1zW1MGpgunynFxTKXC2Q4RgWxZmg6CInV" -O /scratch/bundle > /tmp/gdown.log 2>&1 \
  && echo "MARK gdown_folder=ok" >> $M || { echo "MARK gdown_folder=FAIL" >> $M; tail -20 /tmp/gdown.log; }
find /scratch/bundle -maxdepth 2 | head -30
du -sh /scratch/bundle 2>/dev/null

echo "== UNZIP dude + pdbbind =="
mkdir -p /scratch/bundle/dude
python3 -c "
import zipfile
with zipfile.ZipFile('/scratch/bundle/dude.zip') as z:
    z.extractall('/scratch/bundle/dude')
print('DUDE_UNZIP_OK')" >> /scratch/marks.txt
mkdir -p /scratch/bundle/pdbbind
python3 -c "
import zipfile
with zipfile.ZipFile('/scratch/bundle/pdbbind_2020_combineset.zip') as z:
    z.extractall('/scratch/bundle/pdbbind')
print('PDBBIND_UNZIP_OK')" >> /scratch/marks.txt

echo "MARK boot_done $(date -Iseconds)" >> $M
echo "== BOOTSTRAP COMPLETE =="