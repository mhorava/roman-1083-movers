"""Confirm per-exposure jump tracks by requiring the same mover in an adjacent exposure (same SCA, same pass,
undithered => same pixel frame): predicted x0 + v*dt within TOL px and velocity within 25%.
Null: same test against tracks from the null (resultant-scrambled) set is not possible for all files, so we
also test against velocity-reversed predictions (a real mover never matches its reversed prediction)."""
import sys, numpy as np, pandas as pd
from astropy.time import Time
J = pd.read_parquet(sys.argv[1]); out = sys.argv[2]
J = J[J.kind == "real"].copy()
J["rate"] = np.hypot(J.vx, J.vy) * 0.11 * 3600
J["t0"] = (pd.to_datetime(J.start_time.astype(str)) - pd.Timestamp("2026-01-01")).dt.total_seconds()
J["pass_"] = J.exposure_key.str[7:10]
TOL = 6.0
res = []
for (p, s), g in J.groupby(["pass_", "sca"]):
    g = g.sort_values("t0")
    times = np.sort(g.t0.unique())
    by_t = {t: g[g.t0 == t] for t in times}
    for i, t in enumerate(times):
        a = by_t[t]
        for k, sign in [(i + 1, +1), (i - 1, -1)]:
            if k < 0 or k >= len(times): continue
            b = by_t[times[k]]; dt = times[k] - t
            for mode, vs in [("fwd", 1.0), ("rev", -1.0)]:
                px = a.x0.values[:, None] + vs * a.vx.values[:, None] * dt
                py = a.y0.values[:, None] + vs * a.vy.values[:, None] * dt
                d = np.hypot(b.x0.values[None, :] - px, b.y0.values[None, :] - py)
                dv = np.hypot(b.vx.values[None, :] - a.vx.values[:, None], b.vy.values[None, :] - a.vy.values[:, None]) / np.hypot(a.vx.values, a.vy.values)[:, None]
                ok = (d < TOL + 0.05 * np.hypot(a.vx.values, a.vy.values)[:, None] * abs(dt)) & (dv < 0.25)
                hit = ok.any(1)
                res.append(pd.DataFrame({"idx": a.index.values, "mode": mode, "hit": hit}))
R = pd.concat(res).groupby(["idx", "mode"]).hit.any().unstack(fill_value=False)
J["confirmed"] = R["fwd"].reindex(J.index, fill_value=False); J["rev_hit"] = R["rev"].reindex(J.index, fill_value=False)
J.to_parquet(out)
tab = J.assign(rb=pd.cut(J.rate, [0, 5, 10, 20, 40, 80, 200, 500, 2000]), nb=np.minimum(J.n_res, 9)).groupby(["rb", "nb"], observed=True).agg(n=("rate", "size"), conf=("confirmed", "sum"), rev=("rev_hit", "sum"))
print(tab.to_string())
