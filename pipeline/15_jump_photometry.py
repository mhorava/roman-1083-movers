"""Trail photometry of jump-flag objects on L2 cal images (difference vs a same-pass, same-SCA exposure 4 steps away;
undithered, so same pixels). Calibrated per filter against the known asteroids in the same list (Horizons V)."""
import sys, os, json, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit import l2fast, bucket
D = pd.read_csv(w("K_jump_objects_dets.csv")); P = pd.read_csv(w("K_jump_pobjects.csv"))
J = pd.read_parquet(w("K_jumptracks_conf.parquet"))
J = J[J.confirmed]
D = D.merge(J[["file", "x0", "y0", "vx", "vy"]], on="file", how="left")
D = D[np.hypot(D.x0 + D.vx * 147.05 - D.x, D.y0 + D.vy * 147.05 - D.y) < 0.05].drop_duplicates(["obj", "file"])
files = sorted(os.listdir(w("1083_jumps")))
F = pd.DataFrame(dict(file=files)); F["pass_"] = F.file.str.slice(9, 12); F["sca"] = F.file.str.extract(r"_wfi(\d\d)_")[0].astype(int)
F["seq"] = F.file.str.slice(0, 26); F = F.sort_values("file")
F["i"] = F.groupby(["pass_", "sca"]).cumcount()
fi = F.set_index("file")
def ref_of(f):
    r = fi.loc[f]; g = F[(F.pass_ == r.pass_) & (F.sca == r.sca)]
    j = r.i + 4 if r.i + 4 < len(g) else r.i - 4
    return g[g.i == j].file.iloc[0]
key = lambda f: f"{bucket.BUCKET_ROOT}/1083/L2/" + f.replace("_jumps.npz", "_cal.asdf")
T = 294.0; HW = 4
def measure(args):
    f, fr, x0, y0, vx, vy = args
    fs = bucket.fs()
    ys = [y0, y0 + vy * T]; ylo = int(max(0, min(ys) - HW - 12)); yhi = int(min(4088, max(ys) + HW + 13))
    out = []
    for k in (key(f), key(fr)):
        l2fast.read_rows.__defaults__[0].clear()
        out.append(l2fast.read_rows(fs, k, "data", ylo, yhi).astype(np.float64))
    d = out[0] - out[1]
    yy, xx = np.mgrid[ylo:yhi, 0:4088]
    L = np.hypot(vx, vy) * T; ux, uy = vx * T / max(L, 1e-6), vy * T / max(L, 1e-6)
    s = (xx - x0) * ux + (yy - y0) * uy; w = -(xx - x0) * uy + (yy - y0) * ux
    inner = (s > -HW) & (s < L + HW) & (np.abs(w) < HW)
    outer = (s > -HW - 8) & (s < L + HW + 8) & (np.abs(w) < HW + 8) & ~inner
    ok = np.isfinite(d)
    bg = np.median(d[outer & ok]); sd = 1.4826 * np.median(np.abs(d[outer & ok] - bg))
    n = (inner & ok).sum(); flux = (d[inner & ok] - bg).sum()
    return flux, sd * np.sqrt(n), n
if __name__ == "__main__":
    tasks, meta = [], []
    for k, g in D.groupby("pobj"):
        g = g.sort_values("mjd"); sel = g.iloc[np.unique(np.linspace(0, len(g) - 1, min(len(g), 6)).astype(int))]
        for _, r in sel.iterrows():
            tasks.append((r.file, ref_of(r.file), r.x0, r.y0, r.vx, r.vy)); meta.append(dict(pobj=k, file=r.file, filter=r["filter"], mjd=r.mjd))
    with Pool(8) as p: res = p.map(measure, tasks)
    M = pd.DataFrame(meta); M[["flux", "err", "npx"]] = res
    M.to_csv(w("K_jump_phot_raw.csv"), index=False)
    # per-filter zero point from the known objects in the same list (Horizons V), then V-equivalent magnitudes
    H = pd.read_csv(os.path.join(KNOWN, "out_1083K", "horizons_eph.csv")); H.columns = [x.strip() for x in H.columns]
    V = pd.to_numeric(H.groupby("horizons_command").APmag.median(), errors="coerce")
    P["V"] = P.known.map(lambda k: V.get(k) if isinstance(k, str) and k else np.nan)
    M = M.merge(P[["pobj", "known", "V"]], on="pobj")
    M["snr"] = M.flux / M.err; M["m"] = -2.5 * np.log10(M.flux.clip(lower=1e-9))
    cal = M[M.V.notna() & (M.snr > 10)]
    zp = cal.assign(z=cal.V - cal.m).groupby("filter").z.agg(["median", "std", "size"]); print(zp)
    M["Veq"] = M.m + M["filter"].map(zp["median"])
    S = M.groupby("pobj").agg(known=("known", "first"), V=("V", "first"), Veq=("Veq", "median"), Vsd=("Veq", "std"),
                              snr=("snr", "median"), n=("snr", "size"))
    S.to_csv(w("K_jump_phot.csv")); print(S.round(2).to_string())
