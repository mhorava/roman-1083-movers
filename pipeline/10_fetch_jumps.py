"""Fetch jump_indices (+ timing metadata) from every L2 cal file of a program (selected passes) via range reads.
Usage: 10_fetch_jumps.py PID outdir [pass list]"""
import sys, os, json, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit import bucket, l2fast
pid, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
L = bucket.list_level(pid, "L2", "cal")
if len(sys.argv) > 3:
    L = L[L.pass_.isin(sys.argv[3].split(","))]
fs = bucket.fs()
def one(k):
    out = os.path.join(outdir, os.path.basename(k).replace("_cal.asdf", "_jumps.npz"))
    if os.path.exists(out): return out
    for attempt in range(3):
        try:
            a, m = l2fast.read_arrays(fs, k, ("jump_indices",))
            np.savez_compressed(out, ji=a["jump_indices"], meta=json.dumps(m))
            return out
        except Exception as e:
            err = e
    print("FAIL", k, err); return None
with ThreadPoolExecutor(24) as ex:
    res = list(ex.map(one, L.key))
print(len(L), "files,", sum(r is not None for r in res), "ok")
