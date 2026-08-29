#!/usr/bin/env python3
"""Print all probe result JSONs compactly."""
import json, glob, os
for p in sorted(glob.glob("/scratch/work/probes_*.json")):
    print(f"===== {os.path.basename(p)} =====")
    try:
        d = json.load(open(p))
        for task, r in d.items():
            print(f"  {task}: n={r.get('n')} pos_frac={r.get('pos_frac')} "
                  f"auroc={r.get('auroc_mean')} ctrl={r.get('ctrl_auroc_mean')} "
                  f"sel={round(r.get('auroc_mean',0)-r.get('ctrl_auroc_mean',0),4)} "
                  f"grp={r.get('grouped_auroc_mean')} grp_ctrl={r.get('grouped_ctrl_auroc_mean')}")
    except Exception as e:
        print("  ERR:", e)