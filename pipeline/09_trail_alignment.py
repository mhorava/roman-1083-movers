"""Selection-independent pixel check: does the stacked trail point along the direction of motion?
Stamps are centred on the predicted positions, so stack SNR alone is biased for objects found from those very
detections; the trail orientation is not. Motion direction comes from the pixel positions in the input list
(same detector, ordered in time); trail orientation from the second moments of the median difference stack.
Usage: 09_trail_alignment.py verify_input.csv verify_prefix meta.parquet   (writes <prefix>_alignment.csv)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w
import numpy as np, pandas as pd
inp, pre, metaf = sys.argv[1:4]
L = pd.read_csv(inp); Z = np.load(pre + "_stacks.npz"); meta = pd.read_parquet(metaf)
meta["l2"] = meta.path.str.split("/").str[-1].str.replace("_cat.parquet", "")
L["l2"] = L.l2key.str.split("/").str[-1].str.replace("_cal.asdf", "")
L = L.merge(meta[["l2", "mjd_mid", "sca", "exptime"]], on="l2", how="left")
H = 15; yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
rows = []
for lab, g in L.groupby("label", sort=False):
    if lab not in Z.files: continue
    s = g.groupby("sca").filter(lambda q: len(q) >= 2)
    if not len(s): continue
    s = s[s.sca == s.sca.value_counts().idxmax()].sort_values("mjd_mid")
    dt = (s.mjd_mid.iloc[-1] - s.mjd_mid.iloc[0]) * 86400
    vx, vy = (s.x.iloc[-1] - s.x.iloc[0]) / dt, (s.y.iloc[-1] - s.y.iloc[0]) / dt     # px/s
    trail_px = np.hypot(vx, vy) * s.exptime.median()
    st = Z[lab]; m = (np.hypot(xx, yy) <= 6) & np.isfinite(st)
    wgt = np.clip(np.where(m, st, 0) - np.nanmedian(st[~m]), 0, None)
    sx, sy = (wgt * xx).sum() / wgt.sum(), (wgt * yy).sum() / wgt.sum()
    qxx = (wgt * (xx - sx) ** 2).sum() / wgt.sum(); qyy = (wgt * (yy - sy) ** 2).sum() / wgt.sum(); qxy = (wgt * (xx - sx) * (yy - sy)).sum() / wgt.sum()
    pa_trail = 0.5 * np.degrees(np.arctan2(2 * qxy, qxx - qyy)); pa_mot = np.degrees(np.arctan2(vy, vx))
    dpa = (pa_trail - pa_mot + 90) % 180 - 90
    ell = np.sqrt((qxx - qyy) ** 2 + 4 * qxy ** 2) / (qxx + qyy)
    rows.append(dict(label=lab, trail_px=trail_px, ellip=ell, dpa=dpa, aligned=(trail_px >= 6) and abs(dpa) < 20))
A = pd.DataFrame(rows); A.to_csv(pre + "_alignment.csv", index=False)
pd.set_option("display.width", 200); print(A.round(2).to_string())
