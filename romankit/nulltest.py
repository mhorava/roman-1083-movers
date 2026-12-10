"""Time-scramble null test: relabel each exposure's detections as a different exposure (and time) of the
same pass, destroying real linear motion while preserving per-exposure source density and static residue."""
import numpy as np, pandas as pd


def scramble_exposures(o: pd.DataFrame, seed: int, pass_col="pass_", exp_col="exp", mjd_col="mjd") -> pd.DataFrame:
    o = o.copy()
    rng = np.random.default_rng(seed)
    newexp = o[exp_col].values.copy(); newmjd = o[mjd_col].values.copy()
    for p, g in o.groupby(pass_col, observed=True):
        ue = np.sort(g[exp_col].unique())
        tm = g.groupby(exp_col)[mjd_col].first().reindex(ue).values
        perm = rng.permutation(len(ue))
        emap = dict(zip(ue, ue[perm])); tmap = dict(zip(ue, tm[perm]))
        m = (o[pass_col] == p).values
        newexp[m] = o.loc[m, exp_col].map(emap).values
        newmjd[m] = o.loc[m, exp_col].map(tmap).values
    o[exp_col] = newexp; o[mjd_col] = newmjd
    return o
