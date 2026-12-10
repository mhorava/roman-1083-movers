"""Link per-pass tracklets across passes and regrow full-arc tracks over all exposures.
Usage: 04_link_passes.py orphans.parquet prefix_pass1,prefix_pass2,... out_prefix [min_speed]"""
import sys, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit.geometry import gnomonic
import networkx as nx

orph_path, prefixes, out = sys.argv[1], sys.argv[2].split(","), sys.argv[3]
VMINLINK = float(sys.argv[4]) if len(sys.argv) > 4 else 0.8
DV_MAX = 1.5          # arcsec/hr velocity mismatch allowed between passes
c = json.load(open(orph_path + ".center.json"))
o = pd.read_parquet(orph_path).reset_index(drop=True)
if len(sys.argv) > 5 and sys.argv[5] == "scramble":   # must match the seeds used per pass in 03 (pass number)
    from romankit.nulltest import scramble_exposures
    o = pd.concat([scramble_exposures(g, int(p)) for p, g in o.groupby("pass_", observed=True)]).sort_index()
T0 = o.mjd.mean()
o["x"], o["y"] = gnomonic(o.ra.values, o.dec.values, c["ra0"], c["dec0"])
o["t"] = (o.mjd - T0) * 24
X = o[["x", "y"]].values; t = o.t.values
exps = np.sort(o.exp.unique()); texp = o.groupby("exp").t.first().reindex(exps).values
E = {e: np.flatnonzero(o.exp.values == e) for e in exps}
TR = {e: cKDTree(X[E[e]]) for e in exps}

rows = []
for p in prefixes:
    tr = pd.read_parquet(p + "_tracks.parquet"); td = pd.read_parquet(p + "_trackdets.parquet")
    pmean = (td.mjd - td.t / 24).mean()   # pass mean mjd (t is hours from pass mean)
    dt0 = (pmean - T0) * 24
    for _, r in tr.iterrows():
        d = td.loc[r.det_idx]
        rows.append(dict(src=p, pass_=r.pass_, n=r.n, rms=r.rms, vx=r.vx, vy=r.vy, speed=r.speed,
                         tref=dt0, xref=r.x0, yref=r.y0,
                         dets=list(zip(d.exp.values.tolist(), d.x.values.round(4).tolist(), d.y.values.round(4).tolist()))))
T = pd.DataFrame(rows)
T = T[T.speed > VMINLINK].reset_index(drop=True)
print("tracklets used for linking", len(T), T.groupby("pass_").size().to_dict())

G = nx.Graph(); G.add_nodes_from(T.index)
passes = sorted(T.pass_.unique())
for i, a in enumerate(passes):
    for b in passes[i + 1:]:
        A = T[T.pass_ == a]; B = T[T.pass_ == b]
        dt = B.tref.iloc[0] - A.tref.iloc[0]
        tree = cKDTree(np.c_[B.vx, B.vy])
        for ia, ra in A.iterrows():
            cand = tree.query_ball_point([ra.vx, ra.vy], r=DV_MAX)
            for jb in cand:
                rb = B.iloc[jb]
                vm = np.array([(ra.vx + rb.vx) / 2, (ra.vy + rb.vy) / 2])
                pred = np.array([ra.xref, ra.yref]) + vm * dt
                if np.hypot(*(pred - [rb.xref, rb.yref])) < 1.0 + 0.15 * abs(dt):
                    G.add_edge(ia, B.index[jb])
comps = [sorted(cc) for cc in nx.connected_components(G) if len(cc) > 1]
print("multi-pass components", len(comps))

def robust_fit(tt, xx, deg=2, clip=0.3):
    m = np.ones(len(tt), bool)
    for _ in range(4):
        d = min(deg, max(1, m.sum() - 3))
        cf = [np.polyfit(tt[m], xx[m, k], d) for k in (0, 1)]
        res = np.hypot(xx[:, 0] - np.polyval(cf[0], tt), xx[:, 1] - np.polyval(cf[1], tt))
        m2 = res < max(clip, 3 * np.median(res[m]) * 1.4826)
        if (m2 == m).all(): break
        m = m2
    return cf, res, m

_pa = o.pass_.astype(str).values
exp_pass = o.groupby("exp").pass_.first().reindex(exps).astype(str).values
def regrow(cf, tol=0.3, only_passes=None):
    idx = []
    pp = np.c_[np.polyval(cf[0], texp), np.polyval(cf[1], texp)]
    for k, e in enumerate(exps):
        if only_passes is not None and exp_pass[k] not in only_passes: continue
        d, j = TR[e].query(pp[k], k=1, distance_upper_bound=tol)
        if np.isfinite(d): idx.append(E[e][j])
    return np.array(idx, int)

objs = []
def finalize(members, kind):
    tt, xx = [], []
    for m in members:
        for e, x, y in T.loc[m, "dets"]:
            tt.append(texp[np.searchsorted(exps, e)]); xx.append((x, y))
    # convert per-pass coords: per-pass x,y were in the same tangent plane (same center json)
    tt = np.array(tt); xx = np.array(xx)
    own = None if kind == "multipass" else {str(T.loc[members[0], "pass_"])}
    cf, res, m = robust_fit(tt, xx, deg=2 if kind == "multipass" else 1)
    for _ in range(2):
        idx = regrow(cf, only_passes=own)
        if len(idx) < 6: return None
        cf, res, m = robust_fit(t[idx], X[idx], deg=2 if (kind == "multipass" or len(idx) >= 15) else 1)
        idx = idx[m]
    if len(idx) < 6: return None
    res = np.hypot(X[idx, 0] - np.polyval(cf[0], t[idx]), X[idx, 1] - np.polyval(cf[1], t[idx]))
    return dict(kind=kind, members=members, det_idx=idx.tolist(), n=len(idx), rms=float(np.sqrt(np.mean(res**2))),
                passes=sorted(set(_pa[idx].tolist())),
                arc_h=float(t[idx].max() - t[idx].min()),
                vx=float(np.polyval(np.polyder(cf[0]), 0)), vy=float(np.polyval(np.polyder(cf[1]), 0)),
                ax=float(2 * cf[0][0]) if len(cf[0]) == 3 else 0.0, ay=float(2 * cf[1][0]) if len(cf[1]) == 3 else 0.0,
                cfx=cf[0].tolist(), cfy=cf[1].tolist())

for cc in comps:
    r = finalize(cc, "multipass")
    if r: objs.append(r)
linked = {m for cc in comps for m in cc}
for i in T.index:
    if i not in linked:
        r = finalize([i], "single")
        if r: objs.append(r)
ob = pd.DataFrame(objs)
ob["speed"] = np.hypot(ob.vx, ob.vy)
# dedupe overlapping detection sets
ob = ob.sort_values(["n", "rms"], ascending=[False, True]).reset_index(drop=True)
taken, keep = set(), []
for i, r in ob.iterrows():
    s = set(r.det_idx)
    if len(s & taken) > 0.3 * len(s): continue
    keep.append(i); taken |= s
ob = ob.loc[keep].reset_index(drop=True)
ob["npass"] = ob.passes.map(len)
_pa = o.pass_.astype(str).values; _up = sorted(set(_pa))
ob["n_per_pass"] = [[int((_pa[r] == p).sum()) for p in _up] for r in ob.det_idx]
ob = ob[ob.speed > VMINLINK].reset_index(drop=True)
ob.to_parquet(out + "_objects.parquet")
o.loc[sorted(taken)].to_parquet(out + "_objdets.parquet")
json.dump({"T0_mjd": T0, **c}, open(out + "_frame.json", "w"))
print(ob.groupby("npass").size())
print(ob[ob.npass >= 2][["n", "rms", "speed", "arc_h"]].describe().to_string())
