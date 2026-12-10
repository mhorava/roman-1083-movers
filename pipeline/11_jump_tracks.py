"""Run the jump-flag moving-object linker on every fetched jumps file. Writes one parquet of tracks.
Usage: 11_jump_tracks.py jumps_dir out.parquet [null_fraction]"""
import sys, os, glob, json, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit import jumps, bucket
jd, out = sys.argv[1], sys.argv[2]
nullfrac = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
files = sorted(glob.glob(os.path.join(jd, "*_jumps.npz")))
rng = np.random.default_rng(0); do_null = set(np.array(files)[rng.random(len(files)) < nullfrac])
cols = ["x0", "y0", "vx", "vy", "n_res", "rms", "npix", "tmin", "tmax"]
def one(f):
    z = np.load(f); m = json.loads(str(z["meta"]))
    ev = jumps.events(z["ji"]); jt = jumps.jump_times(m["read_pattern"], m["frame_time"])
    rows = []
    for kind, E in [("real", ev)] + ([("null", jumps.scramble_resultants(ev, 1))] if f in do_null else []):
        tr = jumps.link_fast(E, jt)
        d = pd.DataFrame(tr, columns=cols); d["kind"] = kind
        rows.append(d)
    d = pd.concat(rows); p = bucket.parse_exposure_name(os.path.basename(f).replace("_jumps.npz", "_cal.asdf"))
    d["file"] = os.path.basename(f); d["start_time"] = m["start_time"]; d["sca"] = int(p["sca"])
    d["exposure_key"] = p["exposure_key"]; d["filter"] = p["filter"]; d["null_done"] = f in do_null
    return d
if __name__ == "__main__":
    with Pool(4) as pool:
        parts = pool.map(one, files, chunksize=4)
    D = pd.concat(parts, ignore_index=True); D.to_parquet(out)
    D["rate"] = np.hypot(D.vx, D.vy) * 0.11 * 3600
    print(len(files), "files;", D.groupby(["kind", "n_res"]).size())
