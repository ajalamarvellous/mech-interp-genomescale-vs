#!/usr/bin/env python3
"""Write the first N entries of an lmdb into a new lmdb (same schema)."""
import pickle, sys
import lmdb

src, dst, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
env_in = lmdb.open(src, subdir=False, readonly=True, lock=False, readahead=False)
env_out = lmdb.open(dst, subdir=False, lock=False, map_size=1 << 35)
txn_in = env_in.begin()
written = 0
with env_out.begin(write=True) as txn_out:
    for k, v in txn_in.cursor().iternext():
        if written >= n:
            break
        txn_out.put(k, v)
        written += 1
print(f"wrote {written} entries -> {dst}")