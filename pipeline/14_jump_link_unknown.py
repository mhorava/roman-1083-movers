"""Link jump-flag chains (from 13) into physical objects across SCAs/passes; flag which match known objects,
and test each against our catalog and Pinho's detections at every epoch."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
import numpy as np, pandas as pd, networkx as nx
D = pd.read_csv(w("K_jump_objects_dets.csv")); S = pd.read_csv(w("K_jump_objects_sky.csv")).set_index("obj")
cd = np.cos(np.radians(-19.86))
fits = {}
for oid, g in D.groupby("obj"):
    t = g.mjd.values * 24
    fits[oid] = (np.polyfit(t, g.ra.values * cd * 3600, 1), np.polyfit(t, g.dec.values * 3600, 1), t.min(), t.max())
G = nx.Graph(); G.add_nodes_from(fits)
ids = list(fits)
for i, a in enumerate(ids):
    for b in ids[i + 1:]:
        pa, pb = fits[a], fits[b]
        dv = np.hypot(pa[0][0] - pb[0][0], pa[1][0] - pb[1][0])
        if dv > 2.0: continue
        tm = 0.5 * (pa[2] + pb[3]) if pa[2] > pb[3] else 0.5 * (pb[2] + pa[3]) if pb[2] > pa[3] else 0.5 * (max(pa[2], pb[2]) + min(pa[3], pb[3]))
        dt = max(pa[2], pb[2]) - min(pa[3], pb[3])
        sep = np.hypot(np.polyval(pa[0], tm) - np.polyval(pb[0], tm), np.polyval(pa[1], tm) - np.polyval(pb[1], tm))
        if sep < 3 + 0.6 * max(dt, 0): G.add_edge(a, b)
F = WORK
OD = pd.concat([pd.read_parquet(f"{F}/{t}_detections.parquet").assign(uid=lambda d, t=t: t + ":" + d.obj.astype(str)) for t in ["K_final", "Kslow_final"]])
PE = pd.read_parquet(os.path.join(PINHO, "epoch_detections.parquet"))
rows = []; D["pobj"] = -1
for k, cc in enumerate(sorted(nx.connected_components(G), key=lambda c: -sum(S.loc[list(c), "n"]))):
    cc = sorted(cc); g = D[D.obj.isin(cc)].sort_values("mjd"); D.loc[g.index, "pobj"] = k
    t = (g.mjd.values - g.mjd.mean()) * 24
    q = [np.polyfit(t, g.ra.values * cd * 3600, 2), np.polyfit(t, g.dec.values * 3600, 2)]
    res = np.hypot(g.ra.values * cd * 3600 - np.polyval(q[0], t), g.dec.values * 3600 - np.polyval(q[1], t))
    no = npn = 0
    for _, r in g.iterrows():
        o = OD[np.abs(OD.mjd - r.mjd) < 2 / 86400]; p = PE[np.abs(PE.mjd_mid - r.mjd) < 2 / 86400]
        no += (np.hypot((o.ra - r.ra) * cd, o.dec - r.dec) * 3600 < 1.0).any()
        npn += (np.hypot((p.ra_cal - r.ra) * cd, p.dec_cal - r.dec) * 3600 < 1.0).any()
    ks = S.loc[cc].sort_values("ksep").iloc[0]
    rows.append(dict(pobj=k, chains=",".join(map(str, cc)), n_exp=len(g), passes=",".join(sorted(set(g.file.str[8:11]))),
                     scas=",".join(map(str, sorted(set(g.sca)))), arc_h=(g.mjd.max() - g.mjd.min()) * 24,
                     vra=q[0][1], vde=q[1][1], rate=np.hypot(q[0][1], q[1][1]), pa=np.degrees(np.arctan2(q[0][1], q[1][1])) % 360,
                     rms=res.std(), known=ks.known if ks.ksep < 1 else "", known_sep=ks.ksep,
                     frac_in_ours=no / len(g), frac_in_pinho=npn / len(g), ra=g.ra.mean(), dec=g.dec.mean(), mjd=g.mjd.mean()))
P = pd.DataFrame(rows); P.to_csv(w("K_jump_pobjects.csv"), index=False); D.to_csv(w("K_jump_objects_dets.csv"), index=False)
pd.set_option("display.width", 250); print(P.drop(columns=["ra", "dec", "mjd"]).round(3).to_string())
