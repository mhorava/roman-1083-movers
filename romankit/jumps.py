"""Moving-object detection from romancal jump flags (jump_indices = [resultant, y, x] per flagged jump).

A source moving across the detector during an up-the-ramp exposure raises the count rate of each pixel it
enters, so the pipeline flags a 'jump' in those pixels; the resultant index of the jump advances along the
track. Cosmic rays flag all their pixels in a single resultant; stars and hot pixels repeat at a fixed pixel.
We (1) drop pixels flagged in >2 resultants, (2) group flagged pixels into per-resultant events,
(3) link events across resultants into straight tracks with constant velocity."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

PIX_AS = 0.11


def events(ji, max_rep=2):
    r, y, x = ji[:, 0].astype(int), ji[:, 1].astype(int), ji[:, 2].astype(int)
    pid = y * 4096 + x
    u, inv, cnt = np.unique(pid, return_inverse=True, return_counts=True)
    keep = cnt[inv] <= max_rep
    r, y, x = r[keep], y[keep], x[keep]
    ev = []
    for k in np.unique(r):
        m = r == k
        P = np.c_[x[m], y[m]]
        if len(P) == 0: continue
        pairs = cKDTree(P).query_pairs(1.5, output_type="ndarray")
        n = len(P)
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)) if len(pairs) else coo_matrix((n, n))
        nc, lab = connected_components(g, directed=False)
        cx = np.bincount(lab, P[:, 0]) / np.bincount(lab); cy = np.bincount(lab, P[:, 1]) / np.bincount(lab)
        npx = np.bincount(lab)
        ev.append(np.c_[np.full(nc, k), cx, cy, npx])
    return np.vstack(ev) if ev else np.zeros((0, 4))


def jump_times(read_pattern, frame_time):
    """time (s from exposure start) assigned to a jump flagged at resultant k: midpoint of resultants k-1 and k."""
    t = np.array([np.mean(rr) * frame_time for rr in read_pattern])
    jt = np.r_[t[0], 0.5 * (t[1:] + t[:-1])]
    return jt


def link(ev, jt, vmin_pxs=0.01, vmax_pxs=5.0, tol=3.0, min_res=5, max_npix=400, max_rms=1.5):
    """Return list of tracks: dict(x0,y0 at t=0, vx, vy px/s, n_res, members)."""
    ev = ev[ev[:, 3] <= max_npix]
    if len(ev) == 0: return []
    res = ev[:, 0].astype(int); T = jt[res]; P = ev[:, 1:3]
    ks = np.unique(res)
    trees = {k: (np.flatnonzero(res == k), cKDTree(P[res == k])) for k in ks}
    tracks, used = [], np.zeros(len(ev), bool)
    for a_i, ka in enumerate(ks):
        for kb in ks[a_i + 1:a_i + 3]:
            ia, _ = trees[ka]; ib, tb = trees[kb]
            dt = jt[kb] - jt[ka]
            if dt <= 0: continue
            lists = tb.query_ball_point(P[ia], r=vmax_pxs * dt + tol)
            for a, lst in zip(ia, lists):
                if used[a]: continue
                for bl in lst:
                    b = ib[bl]
                    if used[b]: continue
                    v = (P[b] - P[a]) / dt
                    if np.hypot(*v) < vmin_pxs: continue
                    mem = [a, b]
                    for kc in ks:
                        if kc in (ka, kb): continue
                        ic, tc = trees[kc]
                        pr = P[a] + v * (jt[kc] - jt[ka])
                        d, j = tc.query(pr, distance_upper_bound=tol)
                        if np.isfinite(d): mem.append(ic[j])
                    if len(set(res[mem])) < min_res: continue
                    mem = np.array(mem)
                    A = np.c_[np.ones(len(mem)), T[mem]]
                    cx, *_ = np.linalg.lstsq(A, P[mem, 0], rcond=None); cy, *_ = np.linalg.lstsq(A, P[mem, 1], rcond=None)
                    resid = np.hypot(P[mem, 0] - A @ cx, P[mem, 1] - A @ cy)
                    if np.hypot(cx[1], cy[1]) < vmin_pxs or np.sqrt(np.mean(resid**2)) > max_rms: continue
                    tracks.append(dict(x0=cx[0], y0=cy[0], vx=cx[1], vy=cy[1], n_res=len(set(res[mem])), n_ev=len(mem),
                                       npix=int(ev[mem, 3].sum()), rms=float(np.sqrt(np.mean(resid**2))),
                                       tmin=float(T[mem].min()), tmax=float(T[mem].max())))
                    used[mem] = True
                    break
    return tracks


def link_fast(ev, jt, vmin_pxs=0.01, vmax_pxs=5.0, tol=2.5, min_res=5, min_npix=2, max_npix=400, max_rms=1.2,
              seed_gap=(1, 2)):
    """Vectorized linker. Seeds from event pairs in resultants (k, k+g); predicts into all resultants at once.
    Returns array rows: x0, y0, vx, vy (px/s, t=0 at exposure start), n_res, rms, npix_sum, tmin, tmax."""
    m = (ev[:, 3] >= min_npix) & (ev[:, 3] <= max_npix)
    ev = ev[m]
    if len(ev) < min_res: return np.zeros((0, 9))
    res = ev[:, 0].astype(int); P = ev[:, 1:3]; T = jt[res]
    ks = np.unique(res)
    idx = {k: np.flatnonzero(res == k) for k in ks}
    tree = {k: cKDTree(P[idx[k]]) for k in ks}
    A_all, B_all = [], []
    for ai, ka in enumerate(ks):
        for g in seed_gap:
            if ai + g >= len(ks): continue
            kb = ks[ai + g]; dt = jt[kb] - jt[ka]
            if dt <= 0: continue
            lists = tree[kb].query_ball_point(P[idx[ka]], r=vmax_pxs * dt)
            na = np.array([len(l) for l in lists])
            if na.sum() == 0: continue
            A_all.append(np.repeat(idx[ka], na)); B_all.append(idx[kb][np.concatenate([np.asarray(l, int) for l in lists if len(l)])])
    if not A_all: return np.zeros((0, 9))
    A = np.concatenate(A_all); B = np.concatenate(B_all)
    V = (P[B] - P[A]) / (T[B] - T[A])[:, None]
    ok = np.hypot(*V.T) >= vmin_pxs
    A, B, V = A[ok], B[ok], V[ok]
    nS = len(A)
    hits = np.full((nS, len(ks)), -1, int)
    for ci, kc in enumerate(ks):
        pr = P[A] + V * (jt[kc] - T[A])[:, None]
        d, j = tree[kc].query(pr, distance_upper_bound=tol)
        f = np.isfinite(d)
        hits[f, ci] = idx[kc][j[f]]
    nres = (hits >= 0).sum(1)
    good = np.flatnonzero(nres >= min_res)
    out, used = [], np.zeros(len(ev), bool)
    for s in good[np.argsort(-nres[good])]:
        mem = hits[s][hits[s] >= 0]
        if used[mem].mean() > 0.5: continue
        X = np.c_[np.ones(len(mem)), T[mem]]
        cx, *_ = np.linalg.lstsq(X, P[mem, 0], rcond=None); cy, *_ = np.linalg.lstsq(X, P[mem, 1], rcond=None)
        r = np.hypot(P[mem, 0] - X @ cx, P[mem, 1] - X @ cy)
        rms = float(np.sqrt(np.mean(r ** 2)))
        if rms > max_rms or np.hypot(cx[1], cy[1]) < vmin_pxs: continue
        used[mem] = True
        out.append([cx[0], cy[0], cx[1], cy[1], len(mem), rms, ev[mem, 3].sum(), T[mem].min(), T[mem].max()])
    return np.array(out) if out else np.zeros((0, 9))


def scramble_resultants(ev, seed=0):
    rng = np.random.default_rng(seed); E = ev.copy()
    ks = np.unique(E[:, 0]); perm = dict(zip(ks, rng.permutation(ks)))
    E[:, 0] = [perm[k] for k in E[:, 0]]
    return E
