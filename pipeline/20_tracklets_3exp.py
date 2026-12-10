"""3-exposure tracklets for visits with 3 back-to-back exposures (e.g. Program 1086 tiles).
Per visit: orphans = detections with no counterpart within RSTAT in the visit's other exposures;
tracklet = orphan pair (first,last exposure) whose time-interpolated midpoint has an orphan in the middle
exposure within TOL. Null: same, but with the middle exposure displaced (predicted at a wrong time), so chance alignments are counted.
Usage: 20_tracklets_3exp.py det.parquet meta.parquet out_prefix"""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit.geometry import gnomonic
RSTAT, TOL, VMIN, VMAX = 0.12, 0.15, 2.0, 150.0
det = pd.read_parquet(sys.argv[1]); meta = pd.read_parquet(sys.argv[2]); out = sys.argv[3]
emap = meta.groupby("exposure_key").agg(visit=("visit_id", "first"), mjd=("mjd_mid", "mean"))
# 01 script numbered exposures by time order: rebuild mapping exp-index -> visit
ek = meta.groupby("exposure_key").mjd_mid.mean().sort_values(); e2v = dict(zip(range(len(ek)), emap.loc[ek.index, "visit"]))
det["visit"] = det.exp.map(e2v)
rows = {"real": [], "null": []}
for v, g in det.groupby("visit"):
    ra0, dec0 = g.ra.median(), g.dec.median()
    g = g.copy(); g["x"], g["y"] = gnomonic(g.ra.values, g.dec.values, ra0, dec0)
    exps = sorted(g.exp.unique())
    if len(exps) != 3: continue
    t = {e: g[g.exp == e].mjd.iloc[0] * 24 for e in exps}
    P = {e: g[g.exp == e] for e in exps}; Tr = {e: cKDTree(P[e][["x", "y"]].values) for e in exps}
    orph = {}
    for e in exps:
        X = P[e][["x", "y"]].values; st = np.zeros(len(X), bool)
        for f in exps:
            if f == e: continue
            d, _ = Tr[f].query(X, distance_upper_bound=RSTAT); st |= np.isfinite(d)
        orph[e] = P[e][~st]
    e1, e2, e3 = exps
    A = orph[e1]; C = orph[e3]; B = orph[e2]
    if len(A) == 0 or len(B) == 0 or len(C) == 0: continue
    dt13 = t[e3] - t[e1]
    tc = cKDTree(C[["x", "y"]].values); tb_real = cKDTree(B[["x", "y"]].values)
    tb_null = cKDTree(B[["x", "y"]].values + np.array([7.3, -6.1]))   # null: middle exposure displaced
    lists = tc.query_ball_point(A[["x", "y"]].values, r=VMAX * dt13)
    for kind, tmid, tb in [("real", t[e2], tb_real), ("null", t[e2], tb_null)]:
        f = (tmid - t[e1]) / dt13
        for i, lst in enumerate(lists):
            if not lst: continue
            a = A.iloc[i]; cc = C.iloc[lst]
            v = (cc[["x", "y"]].values - [a.x, a.y]) / dt13
            sp = np.hypot(*v.T); okv = sp >= VMIN
            if not okv.any(): continue
            pred = np.array([a.x, a.y]) + (cc[["x", "y"]].values - [a.x, a.y]) * f
            d, j = tb.query(pred[okv], distance_upper_bound=TOL)
            for k in np.flatnonzero(np.isfinite(d)):
                c = cc[okv].iloc[k]; b = B.iloc[j[k]]
                fl = np.array([a.psf_flux, b.psf_flux, c.psf_flux])
                rows[kind].append(dict(visit=v, speed=float(sp[okv][k]), vx=float(v[okv][k][0]), vy=float(v[okv][k][1]),
                                       resid=float(d[k]), ra1=a.ra, dec1=a.dec, ra2=b.ra, dec2=b.dec, ra3=c.ra, dec3=c.dec,
                                       mjd1=a.mjd, mjd2=b.mjd, mjd3=c.mjd, sca=int(a.sca),
                                       kron=np.nanmedian([a.kron_abmag, b.kron_abmag, c.kron_abmag]),
                                       sig_min=float(min(a.det_significance, b.det_significance, c.det_significance)),
                                       flux_ratio=float(np.nanmax(fl) / np.nanmin(fl)) if np.all(fl > 0) else np.inf))
R = pd.DataFrame(rows["real"]); N = pd.DataFrame(rows["null"])
for X in (R, N):
    if len(X): X["visit"] = X.visit.astype(str)
R.to_parquet(out + "_tracklets.parquet"); N.to_parquet(out + "_null.parquet")
print("real", len(R), "null", len(N))
for cut in [5, 6, 7, 8, 10]:
    r = R[(R.sig_min >= cut) & (R.flux_ratio < 3)]; n = N[(N.sig_min >= cut) & (N.flux_ratio < 3)]
    print(f"sig_min>={cut}: real {len(r)}  null {len(n)}")
