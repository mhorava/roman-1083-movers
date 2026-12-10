"""Match linked objects to known objects (Horizons Roman-centric ephemerides) and list known objects in the
footprint that were not recovered. Usage: 06_match_known.py final_prefix horizons_eph.csv meta.parquet passes out_prefix"""
import sys, numpy as np, pandas as pd
from matplotlib.path import Path
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
fp, ephf, metaf, passes, out = sys.argv[1:6]
T = pd.read_csv(fp + "_objects.csv"); D = pd.read_parquet(fp + "_detections.parquet")
H = pd.read_csv(ephf)
H.columns = [c.strip() for c in H.columns]
rac = [c for c in H.columns if c.startswith("R.A.")][0]; dec = [c for c in H.columns if c.startswith("DEC_")][0]
H["ra"] = H[rac].astype(float); H["de"] = H[dec].astype(float)
for c in ["APmag", "RA_3sigma", "DEC_3sigma", "delta", "r", "dRA*cosD", "d(DEC)/dt"]:
    H[c] = pd.to_numeric(H[c], errors="coerce")
meta = pd.read_parquet(metaf); meta = meta[meta.pass_.isin(passes.split(","))]

def interp(h, mjd):
    """piecewise-quadratic interpolation in time using the 3 nearest epochs"""
    h = h.sort_values("mjd"); t = h.mjd.values
    ra = np.unwrap(np.radians(h.ra.values)); de = h.de.values
    outra, outde = [], []
    for m in np.atleast_1d(mjd):
        k = np.argsort(np.abs(t - m))[:3]
        outra.append(np.polyval(np.polyfit(t[k] - m, ra[k], 2), 0)); outde.append(np.polyval(np.polyfit(t[k] - m, de[k], 2), 0))
    return np.degrees(outra) % 360, np.array(outde)

def sep_as(r1, d1, r2, d2):
    r1, d1, r2, d2 = map(np.radians, (r1, d1, r2, d2))
    return np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(r1-r2), -1, 1))) * 3600

known = {k: g for k, g in H.groupby("horizons_command")}
# 1. match each of our objects
rows = []
for _, ob in T.iterrows():
    d = D[D.obj == ob.obj].sort_values("mjd")
    sub = d.iloc[np.linspace(0, len(d) - 1, min(len(d), 9)).round().astype(int)]
    best = (None, np.inf, None)
    for k, h in known.items():
        r, de = interp(h, sub.mjd.values)
        s = np.median(sep_as(sub.ra.values, sub.dec.values, r, de))
        if s < best[1]: best = (k, s, h)
    k, s, h = best
    u = float(np.hypot(h.RA_3sigma.median(), h.DEC_3sigma.median())) if h is not None else np.nan
    rows.append(dict(obj=ob.obj, known=k, sep_med_as=s, known_3sig_as=u, known_V=float(h.APmag.median()) if h is not None else np.nan,
                     known_r=float(h.r.median()) if h is not None else np.nan, known_delta=float(h.delta.median()) if h is not None else np.nan))
M = pd.DataFrame(rows)
M["matched"] = M.sep_med_as < np.maximum(3.0, 1.0 * M.known_3sig_as.fillna(0))
T = T.merge(M, on="obj"); T.to_csv(out + "_objects_matched.csv", index=False)

# 2. which known objects fell on a detector during the passes, and were they recovered?
polys = []
for _, r in meta.iterrows():
    v = np.array(r.s_region.split()[2:], float).reshape(-1, 2)
    polys.append((r.mjd_mid, Path(v)))
krows = []
for k, h in known.items():
    on = 0
    for t, P in polys:
        ra, de = interp(h, [t])
        if P.contains_point((ra[0], de[0])): on += 1
    krows.append(dict(known=k, n_exposures_on_chip=on, V=float(h.APmag.median()), r=float(h.r.median()),
                      delta=float(h.delta.median()), unc_3sig_as=float(np.hypot(h.RA_3sigma.median(), h.DEC_3sigma.median())),
                      rate_as_hr=float(np.hypot(h["dRA*cosD"].median(), h["d(DEC)/dt"].median()))))
K = pd.DataFrame(krows)
mk = T[T.matched].groupby("known").obj.apply(list)
mkd = {k: ",".join(map(str, v)) for k, v in mk.items()}
K["recovered_obj"] = K.known.map(lambda k: mkd.get(k))
K.to_csv(out + "_known_in_field.csv", index=False)
onchip = K[K.n_exposures_on_chip > 0]
print("our objects:", len(T), "matched to known:", T.matched.sum(), "(secure:", (T.matched & (T.quality == 'secure')).sum(), ")")
print("known objects on chip in >=1 exposure:", len(onchip), " recovered:", onchip.recovered_obj.notna().sum())
print(onchip.sort_values("V")[["known", "n_exposures_on_chip", "V", "r", "unc_3sig_as", "rate_as_hr", "recovered_obj"]].to_string())
print(T.groupby(["quality", "matched"]).size())
