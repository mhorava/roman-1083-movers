"""Chain confirmed jump tracks into objects, convert to sky via a local affine fit to the L4 catalog of the same
exposure/SCA, and compare with known objects (Horizons), our catalog-linked objects and Pinho's."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
import sys, numpy as np, pandas as pd, networkx as nx, pyarrow.parquet as pq
from scipy.spatial import cKDTree
J = pd.read_parquet(w("K_jumptracks_conf.parquet"))
MINRATE = 30.0
c = J[J.confirmed & (J.rate >= MINRATE) & (J.n_res >= 6)].copy()
# drop the SCA07 right-edge artifact region
c = c[~((c.sca == 7) & (c.x0 > 4000))]
G = nx.Graph(); G.add_nodes_from(c.index)
for (p, s), g in c.groupby(["pass_", "sca"]):
    ts = np.sort(g.t0.unique())
    for i in range(len(ts) - 1):
        a = g[g.t0 == ts[i]]; b = g[g.t0 == ts[i + 1]]; dt = ts[i + 1] - ts[i]
        for ia, ra in a.iterrows():
            d = np.hypot(b.x0 - (ra.x0 + ra.vx * dt), b.y0 - (ra.y0 + ra.vy * dt))
            for ib in b.index[d < 10 + 0.05 * np.hypot(ra.vx, ra.vy) * dt]: G.add_edge(ia, ib)
meta = pd.read_parquet(w("1083_meta.parquet"))
meta["file"] = meta.path.str.split("/").str[-1].str.replace("_cat.parquet", "_jumps.npz")
mp = meta.set_index("file")
rows = []
for oid, cc in enumerate(nx.connected_components(G)):
    g = c.loc[list(cc)].sort_values("t0")
    if len(g) < 3: continue
    for _, r in g.iterrows():
        m = mp.loc[r.file]
        cat = pq.read_table(m.path, columns=["x_psf", "y_psf", "ra", "dec"]).to_pandas().dropna()
        xm, ym = r.x0 + r.vx * 147.05, r.y0 + r.vy * 147.05
        tr = cKDTree(cat[["x_psf", "y_psf"]].values); _, j = tr.query([xm, ym], k=40)
        s = cat.iloc[j]; A = np.c_[np.ones(len(s)), s.x_psf - xm, s.y_psf - ym]
        cra, *_ = np.linalg.lstsq(A, s.ra.values, rcond=None); cde, *_ = np.linalg.lstsq(A, s.dec.values, rcond=None)
        rows.append(dict(obj=oid, file=r.file, mjd=m.mjd_mid, filter=m["filter"], sca=r.sca, x=xm, y=ym, ra=cra[0], dec=cde[0],
                         rate=r.rate, n_res=r.n_res, npix=r.npix))
D = pd.DataFrame(rows); D.to_csv(w("K_jump_objects_dets.csv"), index=False)
# known
H = pd.read_csv(os.path.join(KNOWN, "out_1083K", "horizons_eph.csv")); H.columns = [x.strip() for x in H.columns]
H["ra"] = H["R.A.___(ICRF)"].astype(float); H["de"] = H["DEC____(ICRF)"].astype(float)
ep = np.sort(H.mjd.unique())
pra = H.pivot_table(index="horizons_command", columns="mjd", values="ra"); pde = H.pivot_table(index="horizons_command", columns="mjd", values="de")
V = pd.to_numeric(H.groupby("horizons_command").APmag.median(), errors="coerce")
def known_at(m):
    k = np.argsort(np.abs(ep - m))[:3]
    ra = np.array([np.polyval(np.polyfit(ep[k] - m, pra[ep[k]].values[i], 2), 0) for i in range(len(pra))])
    de = np.array([np.polyval(np.polyfit(ep[k] - m, pde[ep[k]].values[i], 2), 0) for i in range(len(pde))])
    return ra, de
out = []
F = WORK
OD = pd.concat([pd.read_parquet(f"{F}/{t}_detections.parquet").assign(uid=lambda d, t=t: t + ":" + d.obj.astype(str)) for t in ["K_final", "Kslow_final"]])
PE = pd.read_parquet(os.path.join(PINHO, "epoch_detections.parquet"))
for oid, g in D.groupby("obj"):
    r0 = g.iloc[len(g) // 2]
    ra, de = known_at(r0.mjd); s = np.hypot((ra - r0.ra) * np.cos(np.radians(r0.dec)), de - r0.dec) * 3600; j = np.argmin(s)
    od = OD[np.abs(OD.mjd - r0.mjd) < 2 / 86400]; so = np.hypot((od.ra - r0.ra) * np.cos(np.radians(r0.dec)), od.dec - r0.dec) * 3600
    pe = PE[np.abs(PE.mjd_mid - r0.mjd) < 2 / 86400]; sp = np.hypot((pe.ra_cal - r0.ra) * np.cos(np.radians(r0.dec)), pe.dec_cal - r0.dec) * 3600
    out.append(dict(obj=oid, n_exp=len(g), rate=g.rate.median(), mjd_mid=r0.mjd, ra_mid=r0.ra, dec_mid=r0.dec, sca=r0.sca,
                    known=pra.index[j], known_sep=s[j], known_V=V.get(pra.index[j]),
                    ours=od.uid.values[np.argmin(so)] if len(od) else None, ours_sep=so.min() if len(od) else np.nan,
                    pinho=pe.roman_obj_id.values[np.argmin(sp)] if len(pe) else None, pinho_sep=sp.min() if len(pe) else np.nan))
O = pd.DataFrame(out).sort_values("n_exp", ascending=False); O.to_csv(w("K_jump_objects.csv"), index=False)
pd.set_option("display.width", 250); print(O.round(2).to_string())

# per-chain sky motion and nearest known object over the chain (input to 14)
res = []
for oid, g in D.groupby("obj"):
    g = g.sort_values("mjd"); t = (g.mjd - g.mjd.mean()) * 24; cdl = np.cos(np.radians(g.dec.mean()))
    pr = np.polyfit(t, g.ra * cdl * 3600, 1); pdc = np.polyfit(t, g.dec * 3600, 1)
    rms = np.hypot(g.ra * cdl * 3600 - np.polyval(pr, t), g.dec * 3600 - np.polyval(pdc, t)).std() if len(g) > 2 else np.nan
    seps = []
    for m, ra_, de_ in g[["mjd", "ra", "dec"]].values[::max(1, len(g) // 5)]:
        a, b = known_at(m); s = np.hypot((a - ra_) * cdl, b - de_) * 3600; seps.append((s.min(), pra.index[np.argmin(s)]))
    s0 = min(seps)
    res.append(dict(obj=oid, n=len(g), sca=int(g.sca.iloc[0]), t0=g.mjd.min(), arc_h=(g.mjd.max() - g.mjd.min()) * 24,
                    vra=pr[0], vde=pdc[0], rate=np.hypot(pr[0], pdc[0]), pa=np.degrees(np.arctan2(pr[0], pdc[0])) % 360, rms=rms,
                    ksep=s0[0], known=s0[1], ra=g.ra.mean(), dec=g.dec.mean(), npix=g.npix.median()))
pd.DataFrame(res).to_csv(w("K_jump_objects_sky.csv"), index=False)
