"""Find known Solar System objects in a Roman field as seen from Roman (-211). Network: Horizons + SkyBoT.
Usage:
  python run_known_check.py --epochs epochs.csv --ra 303.135 --dec -19.861 --out OUTDIR \
      [--field-radius 0.45] [--cone 1.5] [--margin 0.15] [--workers 4] [--skybot-filter 120]
epochs.csv: one column 'mjd' (UT).
Outputs in OUTDIR (all resumable; delete a file to recompute it):
  roman_vectors.csv           Roman geocentric ICRF position (km) per epoch
  skybot_<i>.csv              raw SkyBoT geocentric cone results per epoch (+ Roman-centric approx RA/Dec)
  candidates.csv              unique objects predicted within field-radius+margin of the centre at any epoch
  horizons_eph.csv            precise Roman-centric astrometric ephemeris (Horizons, CENTER=500@-211) per object/epoch
  horizons_failures.csv       objects Horizons could not resolve, with the error text
  run_log.txt
"""
import argparse, os, sys, json, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from romankit import known

ap = argparse.ArgumentParser()
ap.add_argument("--epochs", required=True); ap.add_argument("--ra", type=float, required=True)
ap.add_argument("--dec", type=float, required=True); ap.add_argument("--out", required=True)
ap.add_argument("--field-radius", type=float, default=0.45); ap.add_argument("--cone", type=float, default=1.5)
ap.add_argument("--margin", type=float, default=0.15); ap.add_argument("--workers", type=int, default=4)
ap.add_argument("--skybot-filter", type=float, default=120, help="SkyBoT max positional error in arcsec; 0 = keep all")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
log = open(os.path.join(a.out, "run_log.txt"), "a")
def say(*x):
    s = time.strftime("%H:%M:%S ") + " ".join(map(str, x)); print(s); log.write(s + "\n"); log.flush()

mjds = pd.read_csv(a.epochs).mjd.astype(float).tolist()
say("epochs", mjds)
fv = os.path.join(a.out, "roman_vectors.csv")
if not os.path.exists(fv):
    known.roman_vectors(mjds).to_csv(fv, index=False)
rv = pd.read_csv(fv)
say("Roman geocentric distance (km):", np.linalg.norm(rv[["x", "y", "z"]].values, axis=1).round(0).tolist())

def sep(ra1, de1, ra2, de2):
    ra1, de1, ra2, de2 = map(np.radians, (ra1, de1, ra2, de2))
    return np.degrees(np.arccos(np.clip(np.sin(de1) * np.sin(de2) + np.cos(de1) * np.cos(de2) * np.cos(ra1 - ra2), -1, 1)))

allc = []
for i, m in enumerate(mjds):
    f = os.path.join(a.out, f"skybot_{i}.csv")
    if not os.path.exists(f):
        sb = known.skybot_cone(m, a.ra, a.dec, a.cone, max_err_arcsec=int(a.skybot_filter))
        if len(sb):
            sb = known.roman_centric(sb, rv.iloc[i].to_dict())
        sb.to_csv(f, index=False)
        say(f"SkyBoT epoch {i}: {len(sb)} objects in {a.cone} deg geocentric cone")
    sb = pd.read_csv(f, dtype=str)
    if len(sb):
        d = sep(sb.ra_roman_approx.astype(float), sb.dec_roman_approx.astype(float), a.ra, a.dec)
        sb["sep_from_centre"] = d
        allc.append(sb[d < a.field_radius + a.margin])
cand = pd.concat(allc) if allc else pd.DataFrame()
if len(cand):
    numc = next(c for c in cand.columns if c.lower().startswith("num"))
    namec = next(c for c in cand.columns if c.lower().startswith("name"))
    clsc = next((c for c in cand.columns if c.lower().startswith("class")), None)
    cand["_key"] = cand[numc].fillna("-").astype(str) + "|" + cand[namec].astype(str)
    cand = cand.sort_values("sep_from_centre").drop_duplicates("_key")
    cand["horizons_command"] = [known.horizons_command(n, nm, (c if clsc else "")) for n, nm, c in
                                zip(cand[numc].fillna("-"), cand[namec], cand[clsc] if clsc else [""] * len(cand))]
cand.to_csv(os.path.join(a.out, "candidates.csv"), index=False)
say("candidates within field+margin at some epoch:", len(cand))

fe = os.path.join(a.out, "horizons_eph.csv"); ff = os.path.join(a.out, "horizons_failures.csv")
done = set(pd.read_csv(fe).horizons_command) if os.path.exists(fe) else set()
todo = [c for c in cand.get("horizons_command", []) if c not in done]
say("Horizons queries to run:", len(todo))
def one(cmd):
    try:
        e = known.horizons_roman_eph(cmd, mjds); e.insert(0, "horizons_command", cmd); return e, None
    except Exception as ex:
        return None, dict(horizons_command=cmd, error=str(ex)[:400])
fails = []
with ThreadPoolExecutor(a.workers) as ex:
    for k, (e, err) in enumerate(ex.map(one, todo)):
        if e is not None:
            e.to_csv(fe, mode="a", header=not os.path.exists(fe), index=False)
        else:
            fails.append(err)
        if (k + 1) % 25 == 0: say(f"  {k+1}/{len(todo)}")
if fails:
    pd.DataFrame(fails).to_csv(ff, mode="a", header=not os.path.exists(ff), index=False)
say("done; failures:", len(fails))
