"""Link orphan detections into linear/quadratic tracklets within one pass (back-to-back exposures).
Method: seed pairs (exposure i, i+DSEED) within VMAX -> (p0 at tref, v) -> 4D grid-hash clustering ->
grow each cluster by predict/match/refit over all exposures in the pass.
Usage: 03_link_pass.py orphans.parquet pass out_prefix"""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from collections import defaultdict
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit.geometry import gnomonic
import json

VMAX = 100.0      # arcsec/hr (faster -> trails > 8", separate trail search)
SEED_SIG = 6.0    # seed pairs use only detections above this significance; growth uses all
VMIN = float(__import__("os").environ.get("VMIN", 0.5))  # arcsec/hr: slower is indistinguishable from static over a pass
DSEED = (3,)    # exposure separations for seed pairs
CELL_P, CELL_V = 1.5, 1.0   # grid-hash cell sizes (arcsec, arcsec/hr)
MIN_PAIRS = 3
TOL0, TOL = 1.5, 0.35       # initial and final match tolerances (arcsec)
MIN_DET = 6

orph_path, pas, out = sys.argv[1], sys.argv[2], sys.argv[3]
o = pd.read_parquet(orph_path)
c = json.load(open(orph_path + ".center.json"))
o = o[o.pass_ == pas].copy()
# centroid positions (robust for trailed sources); PSF positions kept for later astrometry
o["x"], o["y"] = gnomonic(o.ra.values, o.dec.values, c["ra0"], c["dec0"])
o["t"] = (o.mjd - o.mjd.mean()) * 24.0   # hours from pass mean
if len(sys.argv) > 4 and sys.argv[4] == "scramble":
    from romankit.nulltest import scramble_exposures
    o = scramble_exposures(o, int(sys.argv[5]) if len(sys.argv) > 5 else 0)
    o["t"] = (o.mjd - o.mjd.mean()) * 24.0
o = o.reset_index(drop=True)
exps = np.sort(o.exp.unique()); texp = o.groupby("exp").t.first().reindex(exps).values
E = {e: np.flatnonzero(o.exp.values == e) for e in exps}
T = {e: cKDTree(o[["x", "y"]].values[E[e]]) for e in exps}
X = o[["x", "y"]].values; t = o.t.values; sig = o.det_significance.values
print(f"pass {pas}: {len(o)} orphans, {len(exps)} exposures, span {texp[-1]-texp[0]:.2f} h")

# 1. seed pairs
P0, V, I, J = [], [], [], []
for ds in DSEED:
    for k in range(len(exps) - ds):
        ei, ej = exps[k], exps[k + ds]
        dt = texp[k + ds] - texp[k]
        si = E[ei][sig[E[ei]] >= SEED_SIG]; sj = E[ej][sig[E[ej]] >= SEED_SIG]
        tj = cKDTree(X[sj])
        lists = tj.query_ball_point(X[si], r=VMAX * dt, workers=4)
        ii = np.repeat(si, [len(l) for l in lists])
        jj = sj[np.concatenate([np.asarray(l, int) for l in lists])] if len(ii) else np.array([], int)
        v = (X[jj] - X[ii]) / dt
        sp = np.hypot(*v.T)
        m = sp > VMIN
        ii, jj, v = ii[m], jj[m], v[m]
        p0 = X[ii] - v * t[ii][:, None]
        P0.append(p0); V.append(v); I.append(ii); J.append(jj)
P0, V, I, J = map(np.concatenate, (P0, V, I, J))
print("seed pairs", len(I))

# 2. grid-hash clustering in (p0, v); count with 16 half-cell-shifted grids is overkill: use one grid + neighbors
key4 = np.c_[np.floor(P0 / CELL_P), np.floor(V / CELL_V)].astype(np.int64)
OFF = 1 << 20
def pack(k):
    k = k + OFF // 2
    return ((k[:, 0] * OFF + k[:, 1]) * 1024 + k[:, 2] + 512) * 1024 + k[:, 3] + 512
assert np.abs(key4[:, 2:]).max() < 500
pk = pack(key4)
order = np.argsort(pk, kind="stable"); spk = pk[order]
ucell, start, own = np.unique(spk, return_index=True, return_counts=True)
ucell4 = key4[order][start]
offs = np.array(np.meshgrid(*[[-1, 0, 1]] * 4)).reshape(4, -1).T
nsum = np.zeros(len(ucell), np.int64)
for off in offs:
    q = pack(ucell4 + off); pos = np.searchsorted(ucell, q); pos[pos >= len(ucell)] = 0
    hit = ucell[pos] == q; nsum[hit] += own[pos[hit]]
# local maxima-ish: keep cells whose neighborhood has enough pairs; dedupe later
cand = np.flatnonzero(nsum >= MIN_PAIRS)
print("cells", len(ucell), "candidate cells", len(cand))
def members_of(c4):
    out = []
    for off in offs:
        q = pack((c4 + off)[None])[0]; p = np.searchsorted(ucell, q)
        if p < len(ucell) and ucell[p] == q:
            out.append(order[start[p]:start[p] + own[p]])
    return np.concatenate(out) if out else np.array([], int)
cand_cells = ucell4[cand]

def fit(tt, xx, deg):
    deg = min(deg, len(tt) - 2) if len(tt) > 2 else 1
    return [np.polyfit(tt, xx[:, d], deg) for d in (0, 1)]

def pred(cf, tt):
    return np.c_[np.polyval(cf[0], tt), np.polyval(cf[1], tt)]

tracks, used_seed = [], set()
for cc in cand_cells:
    members = members_of(cc)
    if len(members) == 0: continue
    if any(m in used_seed for m in members[:3]): continue
    p0 = np.median(P0[members], 0); v = np.median(V[members], 0)
    cf = [np.array([v[0], p0[0]]), np.array([v[1], p0[1]])]
    sel = None
    for it, tol in enumerate([TOL0, 0.8, TOL, TOL]):
        pp = pred(cf, texp)
        idx, res = [], []
        for k, e in enumerate(exps):
            d, j = T[e].query(pp[k], k=1, distance_upper_bound=tol)
            if np.isfinite(d):
                idx.append(E[e][j]); res.append(d)
        if len(idx) < MIN_DET: sel = None; break
        idx = np.array(idx)
        deg = 2 if (len(idx) >= 12 and it >= 2) else 1
        cf = fit(t[idx], X[idx], deg)
        sel = idx
    if sel is None: continue
    used_seed.update(members.tolist())
    r = X[sel] - pred(cf, t[sel])
    rms = float(np.sqrt(np.mean(np.sum(r**2, 1))))
    vel = [cf[0][-2], cf[1][-2]]
    tracks.append(dict(pass_=pas, n=len(sel), rms=rms, vx=vel[0], vy=vel[1], speed=float(np.hypot(*vel)),
                       x0=cf[0][-1], y0=cf[1][-1], span=float(t[sel].max() - t[sel].min()),
                       det_idx=o.index.values[sel].tolist(), key=tuple(sorted(sel.tolist()))))
tr = pd.DataFrame(tracks)
if len(tr):
    # dedupe: tracks sharing >50% detections -> keep the longest / lowest rms
    tr = tr.sort_values(["n", "rms"], ascending=[False, True]).reset_index(drop=True)
    taken, keep = set(), []
    for i, r in tr.iterrows():
        s = set(r.key)
        if len(s & taken) > 0.3 * len(s): continue
        keep.append(i); taken |= s
    tr = tr.loc[keep].drop(columns="key").reset_index(drop=True)
# save detections used, with original columns
det = o.loc[sorted({d for l in tr.det_idx for d in l})] if len(tr) else o.iloc[:0]
tr.to_parquet(out + "_tracks.parquet"); det.to_parquet(out + "_trackdets.parquet")
print("tracks", len(tr)); 
if len(tr): print(tr[["n", "rms", "speed", "span"]].describe().to_string())
