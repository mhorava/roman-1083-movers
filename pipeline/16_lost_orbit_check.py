"""Compare candidate new objects with known objects whose orbits are poorly determined.
SkyBoT's default query drops objects with positional uncertainty > 120"; data/known/out_1083K_nofilter was run
with --skybot-filter 0. For every object present only in the unfiltered run, test each candidate:
inside the Horizons 3-sigma RA and Dec window at the candidate's mid epoch, and sky motion within 3"/h.
Candidates: the catalog-linked objects not in Pinho's list (names from 17's naming map) and unmatched jump objects.
Usage: 16_lost_orbit_check.py   (writes $RMA_WORK/lost_orbit_matches.csv)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w, KNOWN
import numpy as np, pandas as pd
from names import NEW_CATALOG_OBJECTS
H = pd.read_csv(os.path.join(KNOWN, "out_1083K_nofilter", "horizons_eph.csv")); H.columns = [x.strip() for x in H.columns]
old = set(pd.read_csv(os.path.join(KNOWN, "out_1083K", "horizons_eph.csv")).horizons_command)
H = H[~H.horizons_command.isin(old)]
for c in ["R.A.___(ICRF)", "DEC____(ICRF)", "RA_3sigma", "DEC_3sigma", "dRA*cosD", "d(DEC)/dt", "APmag"]:
    H[c] = pd.to_numeric(H[c], errors="coerce")
cands = []
for nm, uid in NEW_CATALOG_OBJECTS.items():
    t, i = uid.split(":"); g = pd.read_parquet(w(f"{t}_detections.parquet")); g = g[g.obj == int(i)]
    cands.append((nm, g.mjd.values, g.ra.values, g.dec.values))
P = pd.read_csv(w("K_jump_pobjects.csv")); D = pd.read_csv(w("K_jump_objects_dets.csv"))
for _, r in P[P.known.isna() & (P.n_exp >= 5)].iterrows():
    g = D[D.pobj == r.pobj]; cands.append((f"jump:{r.pobj}", g.mjd.values, g.ra.values, g.dec.values))
rows = []
for nm, m, ra, de in cands:
    k = np.argmin(np.abs(m - np.median(m))); cd = np.cos(np.radians(de[k]))
    vo = (np.polyfit(m * 24, ra * cd * 3600, 1)[0], np.polyfit(m * 24, de * 3600, 1)[0])
    for s, h in H.groupby("horizons_command"):
        h = h.sort_values("mjd")
        dra = (ra[k] - np.interp(m[k], h.mjd, h["R.A.___(ICRF)"])) * cd * 3600
        dde = (de[k] - np.interp(m[k], h.mjd, h["DEC____(ICRF)"])) * 3600
        sr, sd = h.RA_3sigma.median(), h.DEC_3sigma.median()
        dv = np.hypot(vo[0] - h["dRA*cosD"].median(), vo[1] - h["d(DEC)/dt"].median())
        if abs(dra) < sr and abs(dde) < sd and dv < 3:
            rows.append(dict(candidate=nm, object=s.strip("';").replace("DES=", ""), dra_as=dra, ddec_as=dde,
                             ra_3sig_as=sr, dec_3sig_as=sd, dv_ashr=dv, V_pred=h.APmag.median()))
R = pd.DataFrame(rows, columns=["candidate", "object", "dra_as", "ddec_as", "ra_3sig_as", "dec_3sig_as", "dv_ashr", "V_pred"])
R.to_csv(w("lost_orbit_matches.csv"), index=False)
pd.set_option("display.width", 200); print(R.round(1).to_string())
