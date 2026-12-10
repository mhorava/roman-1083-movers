"""List and download the L4 per-exposure source catalogs of a program, and build an exposure metadata table.
Usage: 00_fetch_catalogs.py PID      (writes $RMA_WORK/<PID>_cat/, <PID>_cat_list.csv, <PID>_meta.parquet)
PID 1083: 4,320 catalogs, ~11 GB (all passes; the analysis uses passes 001-003). PID 1086: ~3.3 GB."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w
import time, pandas as pd
from romankit import bucket, catalogs
pid = sys.argv[1]
L = bucket.list_level(pid, "L4", "cat").sort_values("key").reset_index(drop=True)
L.to_csv(w(f"{pid}_cat_list.csv"), index=False)
print(len(L), "catalogs,", round(L["size"].sum() / 1e9, 2), "GB")
t = time.time()
paths = bucket.download(L.key, w(f"{pid}_cat"), threads=16)
print("downloaded in", round(time.time() - t), "s")
M = catalogs.read_meta_many(paths)
P = L.drop(columns=["key", "size", "program", "plan", "kind", "ext"])
P["path"] = paths
M = M.drop(columns=[c for c in P.columns if c in M.columns and c != "path"]).merge(P, on="path")   # file-name fields win (lower-case filter, 2-digit sca)
M.to_parquet(w(f"{pid}_meta.parquet"))
print(M.groupby(["pass_", "filter"]).size())
