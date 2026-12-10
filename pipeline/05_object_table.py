"""Build the object table (one row per linked object) and per-detection table from 04 outputs.
Usage: 05_object_table.py link_prefix null_link_prefix out_prefix"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit.geometry import ecliptic, inverse_gnomonic
from romankit.catalogs import njy_to_abmag
from romankit.dynamics import rate_curve, classify_r
from astropy.coordinates import get_sun, GeocentricTrueEcliptic
from astropy.time import Time

lp, nlp, out = sys.argv[1:4]
ob = pd.read_parquet(lp + "_objects.parquet"); nul = pd.read_parquet(nlp + "_objects.parquet")
fr = json.load(open(lp + "_frame.json"))
o = pd.read_parquet(sys.argv[4] if len(sys.argv) > 4 else w("K_orph.parquet")).reset_index(drop=True)

# null-calibrated thresholds: secure if n exceeds the max n of any null object of the same type
nmax_multi = int(nul[nul.npass >= 2].n.max()) if (nul.npass >= 2).any() else 0
nmax_single = {p: int(nul[(nul.npass == 1) & (nul.passes.map(lambda x: x[0]) == p)].n.max()) for p in ["001", "002", "003"]}
print("null max n: multi", nmax_multi, "single", nmax_single)

l0, b0 = ecliptic(fr["ra0"], fr["dec0"]); l1, b1 = ecliptic(fr["ra0"], fr["dec0"] + 0.01)
# rotation: tangent (east, north) -> (ecl lon, ecl lat)
ang = np.arctan2((l1[0] - l0[0]) * np.cos(np.radians(b0[0])), b1[0] - b0[0])
sun = get_sun(Time(fr["T0_mjd"], format="mjd")).transform_to(GeocentricTrueEcliptic())
elong = float(np.degrees(np.arccos(np.cos(np.radians(b0[0])) * np.cos(np.radians(l0[0] - sun.lon.deg)))))
rg, vg = rate_curve(elong)

rows, dets = [], []
for i, r in ob.iterrows():
    secure = (r.npass >= 2 and r.n > nmax_multi) or (r.npass == 1 and r.n > nmax_single[r.passes[0]])
    cand = (not secure) and ((r.npass >= 2 and r.n >= 20) or (r.npass == 1 and r.n >= 0.8 * nmax_single[r.passes[0]]))
    if not (secure or cand): continue
    d = o.loc[r.det_idx].copy()
    d["obj"] = i
    d["abmag_psf"] = njy_to_abmag(d.psf_flux.where(d.psf_flux > 0))
    vx, vy = r.vx, r.vy
    vlon = vx * np.cos(ang) - vy * np.sin(ang); vlat = vx * np.sin(ang) + vy * np.cos(ang)
    # sign: xi is east (+RA) ~ +lon; check with rotation angle small near ecliptic
    sols = rg[np.where(np.diff(np.sign(vg - vlon)) != 0)[0]] if np.isfinite(vlon) else []
    mags = d.groupby("filter", observed=True).kron_abmag.median().to_dict()   # Kron: PSF fits fail on trailed movers
    tmid = d.mjd.median()
    xm = np.polyval(r.cfx, (tmid - fr["T0_mjd"]) * 24); ym = np.polyval(r.cfy, (tmid - fr["T0_mjd"]) * 24)
    ram, decm = inverse_gnomonic(xm, ym, fr["ra0"], fr["dec0"])
    rows.append(dict(obj=i, quality="secure" if secure else "candidate", n=r.n, npass=r.npass, n_per_pass=r.n_per_pass,
                     arc_h=r.arc_h, rms_mas=1000 * r.rms, speed=r.speed, v_lon=vlon, v_lat=vlat, ax=r.ax, ay=r.ay,
                     mjd_mid=tmid, ra_mid=float(ram), dec_mid=float(decm),
                     mag_f146=mags.get("f146"), mag_f106=mags.get("f106"), mag_f158=mags.get("f158"),
                     r_solutions=";".join(f"{s:.1f}" for s in sols),
                     dyn_class=classify_r(sols[0]) if len(sols) else ("fast/NEA-like" if vlon > vg.max() else "unknown")))
    dets.append(d[["obj", "exp", "mjd", "filter", "sca", "ra", "dec", "ra_psf", "dec_psf", "psf_flux", "psf_flux_err",
                   "abmag_psf", "kron_abmag", "det_significance", "fwhm", "ellipticity", "x_psf", "y_psf"]])
T = pd.DataFrame(rows); D = pd.concat(dets)
T.to_csv(out + "_objects.csv", index=False); D.to_parquet(out + "_detections.parquet")
print("elongation", round(elong, 1), "rotation deg", round(np.degrees(ang), 2))
print(T.groupby(["quality", "dyn_class"]).size())
