"""Flag static detections: a detection is static if a detection lies within R arcsec of it in >= NMIN of
NREF reference exposures that are at least DTMIN hours away. Writes orphans (non-static) parquet.
Usage: 02_static_filter.py det.parquet orphans.parquet"""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit.geometry import gnomonic
R, NMIN, DTMIN, NREF_PER_PASS = 0.15, 2, 0.75, 8
df = pd.read_parquet(sys.argv[1])
ra0, dec0 = float(np.median(df.ra_psf)), float(np.median(df.dec_psf))
df["xi"], df["eta"] = gnomonic(df.ra_psf.values, df.dec_psf.values, ra0, dec0)
exps = df.groupby("exp", observed=True).agg(mjd=("mjd", "first"), p=("pass_", "first")).reset_index()
refs = []
for p, g in exps.groupby("p", observed=True):
    g = g.sort_values("mjd"); idx = np.linspace(0, len(g) - 1, NREF_PER_PASS).round().astype(int)
    refs += list(g.exp.values[idx])
print("reference exposures", refs)
nmatch = np.zeros(len(df), np.int16); nref = np.zeros(len(df), np.int16)
mjd = df.mjd.values; P = np.c_[df.xi.values, df.eta.values]
for e in refs:
    sel = df.exp.values == e
    tree = cKDTree(P[sel]); te = mjd[sel][0]
    use = np.abs(mjd - te) * 24 > DTMIN
    d, _ = tree.query(P[use], k=1, distance_upper_bound=R, workers=4)
    nmatch[use] += np.isfinite(d); nref[use] += 1
df["nmatch"], df["nref"] = nmatch, nref
df["static"] = nmatch >= NMIN
print("static fraction", df.static.mean())
print(df.groupby("nmatch").size().head(10))
orph = df[~df.static].copy()
orph.attrs["ra0"], orph.attrs["dec0"] = ra0, dec0
orph.to_parquet(sys.argv[2])
pd.Series({"ra0": ra0, "dec0": dec0}).to_json(sys.argv[2] + ".center.json")
print("orphans", len(orph), "per exposure median", orph.groupby("exp").size().median())
print(orph.groupby("exp").size().describe())
