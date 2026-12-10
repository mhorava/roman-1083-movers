"""Load all L4 per-exposure detections for a set of exposures into one parquet.
Usage: python 01_load_detections.py <meta.parquet> <out.parquet> [pass list, comma sep]"""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
COLS = ["ra", "dec", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "x_psf", "y_psf",
        "psf_flux", "psf_flux_err", "psf_gof", "psf_flags", "kron_abmag", "segment_area",
        "semimajor", "semiminor", "orientation_sky", "fwhm", "ellipticity", "sharpness",
        "roundness1", "is_extended", "det_significance", "warning_flags", "image_flags", "nn_distance"]
meta = pd.read_parquet(sys.argv[1])
if len(sys.argv) > 3:
    meta = meta[meta.pass_.isin(sys.argv[3].split(","))]
meta = meta.reset_index(drop=True)
# exposure index: unique (visit_id, exposure) ordered by time
ek = meta.groupby("exposure_key").mjd_mid.mean().sort_values()
eidx = {k: i for i, k in enumerate(ek.index)}

def one(i):
    r = meta.iloc[i]
    t = pq.read_table(r.path, columns=COLS).to_pandas()
    bad = ~np.isfinite(t.ra_psf) | ~np.isfinite(t.dec_psf)
    t.loc[bad, "ra_psf"] = t.ra[bad]; t.loc[bad, "dec_psf"] = t.dec[bad]
    t["psf_ok"] = ~bad
    t["mjd"] = r.mjd_mid; t["exp"] = eidx[r.exposure_key]; t["sca"] = int(r.sca)
    t["filter"] = r["filter"]; t["pass_"] = r.pass_
    for c in t.columns:
        if t[c].dtype == np.float64 and c not in ("ra", "dec", "ra_psf", "dec_psf", "mjd"):
            t[c] = t[c].astype(np.float32)
    return t

with ThreadPoolExecutor(8) as ex:
    parts = list(ex.map(one, range(len(meta))))
df = pd.concat(parts, ignore_index=True)
df["filter"] = df["filter"].astype("category"); df["pass_"] = df["pass_"].astype("category")
df.to_parquet(sys.argv[2])
print(len(df), "detections from", len(meta), "catalogs,", len(eidx), "exposures")
print(df.groupby(["pass_", "filter"], observed=True).size())
