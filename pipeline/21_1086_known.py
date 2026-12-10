"""Match Program 1086 3-exposure tracklets (from 20) to known objects using the committed Roman-centric
Horizons ephemerides (data/known/out_1086). A tracklet is 'known' if its middle detection is < 3" from a prediction.
Usage: 21_1086_known.py tracklets.parquet out.parquet"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import KNOWN
import numpy as np, pandas as pd
T = pd.read_parquet(sys.argv[1]); out = sys.argv[2]
H = pd.read_csv(os.path.join(KNOWN, "out_1086", "horizons_eph.csv.gz")); H.columns = [c.strip() for c in H.columns]
H["ra"] = H["R.A.___(ICRF)"].astype(float); H["de"] = H["DEC____(ICRF)"].astype(float)
H["V"] = pd.to_numeric(H.APmag, errors="coerce")
groups = {k: g.sort_values("mjd") for k, g in H.groupby("horizons_command")}
names = np.array(list(groups))
ep = np.sort(H.mjd.unique())
RA = np.array([np.interp(ep, g.mjd, g.ra) for g in groups.values()])
DE = np.array([np.interp(ep, g.mjd, g.de) for g in groups.values()])
V = np.array([g.V.median() for g in groups.values()])
sep, kn, kv = [], [], []
for m, ra, de in T[["mjd2", "ra2", "dec2"]].values:
    pr = np.array([np.interp(m, ep, r) for r in RA]); pd_ = np.array([np.interp(m, ep, d) for d in DE])
    s = np.hypot((pr - ra) * np.cos(np.radians(de)), pd_ - de) * 3600; j = np.argmin(s)
    sep.append(s[j]); kn.append(names[j]); kv.append(V[j])
T["known_sep"], T["known"], T["known_V"] = sep, kn, kv
T["is_known"] = T.known_sep < 3.0
T.to_parquet(out)
s = T[(T.sig_min >= 10) & (T.flux_ratio < 3)]
print("tracklets with sig_min>=10, flux_ratio<3:", len(s), " matched to known:", s.is_known.sum(), " unique known objects:", s[s.is_known].known.nunique())
