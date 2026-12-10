"""Known Solar System objects in a Roman field, seen from Roman itself.

Roman is ~1.5e6 km from Earth, so geocentric predictions are off by up to ~0.5 deg for main-belt asteroids.
Procedure:
 1. JPL Horizons: Roman (-211) geocentric state at each epoch.
 2. IMCCE SkyBoT: geocentric cone search (wide radius) at each epoch -> candidate list with geocentric
    RA/Dec and distance. Convert each to a Roman-centric direction by vector subtraction.
 3. Keep candidates predicted inside the field (+margin); query Horizons for each with CENTER='500@-211'
    at all epochs for precise astrometric RA/Dec, rates, V and 3-sigma uncertainty.
All network calls are read-only GETs with retries and on-disk caching so the run can be resumed.
"""
from __future__ import annotations
import io, json, os, time
import numpy as np, pandas as pd, requests

HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
SKYBOT = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
UA = {"User-Agent": "romankit-known/0.1 (research script)"}
KM_PER_AU = 149597870.7


def _get(url, params, tries=5, timeout=120):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=timeout)
            if r.status_code == 200:
                return r
            err = f"HTTP {r.status_code}: {r.text[:200]}"
        except Exception as e:  # network hiccup
            err = repr(e)
        time.sleep(2 * (k + 1))
    raise RuntimeError(f"GET failed {url}: {err}")


def roman_vectors(mjds) -> pd.DataFrame:
    """Geocentric ICRF position of Roman (km) at each MJD (UTC). The times are sent to Horizons as TDB.
    (Earlier versions sent the UTC values with TIME_TYPE='UT', which is equivalent; Horizons then labels its first
    column JDUT, which those versions stored as 'jd_tdb'.)"""
    from astropy.time import Time
    tl = " ".join(f"{t:.9f}" for t in Time(list(mjds), format="mjd", scale="utc").tdb.jd)
    p = dict(format="json", COMMAND="'-211'", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="VECTORS",
             CENTER="'500@399'", REF_PLANE="FRAME", REF_SYSTEM="ICRF", VEC_TABLE="1", OUT_UNITS="KM-S",
             CSV_FORMAT="YES", TLIST=tl, TIME_TYPE="TDB", VEC_LABELS="NO")
    txt = _get(HORIZONS, p).json()["result"]
    body = txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    rows = []
    for line in body:
        f = [x.strip() for x in line.split(",")]
        rows.append(dict(jd_tdb=float(f[0]), x=float(f[2]), y=float(f[3]), z=float(f[4])))
    df = pd.DataFrame(rows); df["mjd"] = list(mjds)
    return df


def skybot_cone(mjd, ra, dec, radius_deg, max_err_arcsec=120) -> pd.DataFrame:
    """max_err_arcsec: SkyBoT -filter (drop objects with positional uncertainty above this; 0 = no filter)."""
    p = {"-ep": f"{mjd + 2400000.5:.6f}", "-ra": ra, "-dec": dec, "-rd": radius_deg, "-mime": "text",
         "-output": "all", "-loc": "500", "-filter": str(max_err_arcsec), "-objFilter": "111", "-refsys": "EQJ2000",
         "-from": "romankit"}
    txt = _get(SKYBOT, p, timeout=600).text
    lines = [l for l in txt.splitlines() if l.strip()]
    hdr = next((l for l in lines if l.startswith("#") and "|" in l), None)
    if hdr is None:
        return pd.DataFrame()
    cols = [c.strip().lstrip("#").strip() for c in hdr.split("|")]
    data = [l for l in lines if not l.startswith("#")]
    df = pd.read_csv(io.StringIO("\n".join(data)), sep="|", header=None, names=cols, dtype=str)
    df = df.apply(lambda s: s.str.strip())
    df["mjd"] = mjd
    return df


def _sexa_to_deg(s, hours):
    s = str(s).replace(":", " ").split()
    sign = -1 if s[0].startswith("-") else 1
    d = abs(float(s[0])) + float(s[1]) / 60 + float(s[2]) / 3600
    return sign * d * (15 if hours else 1)


def roman_centric(df: pd.DataFrame, rvec: dict) -> pd.DataFrame:
    """Add Roman-centric RA/Dec from SkyBoT geocentric RA/Dec + distance (column 'Dg(ua)' or similar)."""
    racol = next(c for c in df.columns if c.lower().startswith("ra"))
    deccol = next(c for c in df.columns if c.lower().startswith("de"))
    dcol = next(c for c in df.columns if c.lower().startswith("dg"))
    ra = np.radians([_sexa_to_deg(v, True) if ":" in str(v) or " " in str(v) else float(v) * 15 for v in df[racol]])
    de = np.radians([_sexa_to_deg(v, False) if ":" in str(v) or " " in str(v) else float(v) for v in df[deccol]])
    D = df[dcol].astype(float).values * KM_PER_AU
    u = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)] * D[:, None]
    v = u - np.array([rvec["x"], rvec["y"], rvec["z"]])
    n = np.linalg.norm(v, axis=1)
    df = df.copy()
    df["ra_geo"], df["dec_geo"] = np.degrees(ra), np.degrees(de)
    df["ra_roman_approx"] = np.degrees(np.arctan2(v[:, 1], v[:, 0])) % 360
    df["dec_roman_approx"] = np.degrees(np.arcsin(v[:, 2] / n))
    return df


def horizons_command(num, name, cls):
    num = str(num).strip()
    if cls and str(cls).lower().startswith("comet"):
        return f"'DES={name};CAP;NOFRAG'"
    if num and num not in ("-", "nan", "None"):
        return f"'{num};'"
    return f"'DES={name};'"


def horizons_roman_eph(command, mjds) -> pd.DataFrame:
    tl = " ".join(f"{m + 2400000.5:.6f}" for m in mjds)
    p = dict(format="json", COMMAND=command, OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="OBSERVER",
             CENTER="'500@-211'", TLIST=tl, TIME_TYPE="UT", QUANTITIES="'1,3,9,19,20,36'", ANG_FORMAT="DEG",
             CSV_FORMAT="YES", EXTRA_PREC="YES", CAL_FORMAT="JD")
    res = _get(HORIZONS, p).json()
    txt = res.get("result", "")
    if "$$SOE" not in txt:
        raise RuntimeError(txt[:400])
    hdr = txt.split("$$SOE")[0].strip().splitlines()[-2]
    cols = [c.strip() for c in hdr.split(",")]
    body = txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    uniq = [c if c else f"_blank{i}" for i, c in enumerate(cols)]  # FIX: blank header names were duplicates
    df = pd.read_csv(io.StringIO("\n".join(body)), header=None, names=uniq + [f"_x{i}" for i in range(5)], dtype=str).iloc[:, :len(cols)]
    df = df.loc[:, [c for c in df.columns if not c.startswith("_blank")]]
    df["mjd"] = list(mjds)[:len(df)]
    return df
