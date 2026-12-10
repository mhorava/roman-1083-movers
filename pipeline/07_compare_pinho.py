"""Compare our frozen blind object lists with Pinho's ROMAN-1083E catalog by shared detections."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
F = sys.argv[1] if len(sys.argv) > 1 else WORK
P = pd.read_parquet(os.path.join(PINHO, "data.parquet")); PE = pd.read_parquet(os.path.join(PINHO, "epoch_detections.parquet"))
runs = []
for tag in ["K_final", "Kslow_final"]:
    T = pd.read_csv(f"{F}/{tag}_objects_matched.csv"); D = pd.read_parquet(f"{F}/{tag}_detections.parquet")
    T["uid"] = tag + ":" + T.obj.astype(str); D["uid"] = tag + ":" + D.obj.astype(str)
    runs.append((T, D))
T = pd.concat([r[0] for r in runs], ignore_index=True); D = pd.concat([r[1] for r in runs], ignore_index=True)
# merge duplicates between the two runs (>=30% shared detections) keeping the larger
D["dkey"] = D.mjd.round(6).astype(str) + "_" + D.ra.round(5).astype(str) + "_" + D.dec.round(5).astype(str)
sets = D.groupby("uid").dkey.apply(set)
T = T.sort_values(["n"], ascending=False).reset_index(drop=True)
taken, keep = set(), []
for _, r in T.iterrows():
    s = sets[r.uid]
    if len(s & taken) > 0.3 * len(s): continue
    keep.append(r.uid); taken |= s
T = T[T.uid.isin(keep)].reset_index(drop=True); D = D[D.uid.isin(keep)]
print("our merged objects:", len(T), T.quality.value_counts().to_dict())

# detection-level match: same epoch (mjd within 2 s) and within 0.5"
D["mjdr"] = D.mjd.round(5); PE["mjdr"] = PE.mjd_mid.round(5)
pairs = []
for m, g in PE.groupby("mjdr"):
    h = D[np.abs(D.mjd - g.mjd_mid.iloc[0]) < 2 / 86400]
    if not len(h): continue
    c = np.cos(np.radians(g.dec_cal.mean()))
    tr = cKDTree(np.c_[h.ra.values * c, h.dec.values] * 3600)
    d, j = tr.query(np.c_[g.ra_cal.values * c, g.dec_cal.values] * 3600, distance_upper_bound=0.5)
    ok = np.isfinite(d)
    pairs.append(pd.DataFrame({"pid": g.roman_obj_id.values[ok], "uid": h.uid.values[j[ok]], "sep": d[ok]}))
pairs = pd.concat(pairs)
cnt = pairs.groupby(["pid", "uid"]).size().rename("shared").reset_index()
best_p = cnt.sort_values("shared", ascending=False).drop_duplicates("pid")
P = P.merge(best_p, left_on="roman_obj_id", right_on="pid", how="left")
P["frac_shared"] = P.shared / P.n_det
P["in_ours"] = P.frac_shared >= 0.3
T = T.merge(cnt.sort_values("shared", ascending=False).drop_duplicates("uid")[["uid", "pid", "shared"]], on="uid", how="left")
T["in_pinho"] = (T.shared / T.n) >= 0.3
print("\nPinho objects recovered by us (>=30% of his detections shared):")
print(P.groupby(["catalog_status", "dyn_class"]).in_ours.agg(["sum", "count"]))
print("\nOur objects also in Pinho:")
print(T.groupby(["quality", "matched"]).in_pinho.agg(["sum", "count"]))
print("\nmedian detection separation (arcsec) on shared detections:", pairs.sep.median())
T.to_csv(w("compare_ours.csv"), index=False); P.to_csv(w("compare_pinho.csv"), index=False)
