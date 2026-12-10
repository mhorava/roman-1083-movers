"""Assemble the published tables in data/derived/ from the run products in $RMA_WORK.
Usage: 17_tables.py [outdir]   (default: data/derived)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import w, d, KNOWN
import numpy as np, pandas as pd
from names import NEW_CATALOG_OBJECTS, FAST_LETTERS, FAST_MIN_EXP
from romankit.dynamics import rate_curve
out = sys.argv[1] if len(sys.argv) > 1 else d("derived"); os.makedirs(out, exist_ok=True)
o = lambda f: os.path.join(out, f)

# --- catalog search vs Pinho ---------------------------------------------------------------------------
T = pd.read_csv(w("compare_ours.csv")); P = pd.read_csv(w("compare_pinho.csv"))
T.to_csv(o("1083_objects_all.csv"), index=False)
P[["roman_obj_id", "catalog_status", "dyn_class", "n_det", "speed_ashr", "best_ab_f106", "in_ours", "uid", "shared",
   "frac_shared"]].to_csv(o("1083_pinho_vs_ours.csv"), index=False)
L = pd.read_csv(w("lost_orbit_matches.csv"))
def ident(cand):
    m = L[L.candidate == cand]
    if not len(m): return "no usable-orbit match"
    firm = m[(m.ra_3sig_as < 600) & (m.dv_ashr < 1)]
    if len(firm) == 1:
        r = firm.iloc[0]; return f"{r.object} (poor orbit; {np.hypot(r.dra_as, r.ddec_as):.0f} arcsec from prediction, 3-sigma {r.ra_3sig_as:.0f} arcsec)"
    lab = lambda q: ", ".join(f"{r.object} (3-sigma {r.ra_3sig_as / 3600:.0f} deg)" for r in q.itertuples())
    near, wide = m[m.ra_3sig_as < 20000], m[m.ra_3sig_as >= 20000]
    txt = ("possibly " + " or ".join(near.object) + " (very poor orbit)") if len(near) else "no usable-orbit match"
    return txt + (f"; also inside the uncertainty region of lost object(s) {lab(wide)}" if len(wide) else "")
VS = pd.read_csv(w("verify_summary.csv")).set_index("label") if os.path.exists(w("verify_summary.csv")) else None
rows = []
for nm, uid in NEW_CATALOG_OBJECTS.items():
    r = T[T.uid == uid].iloc[0]
    rows.append(dict(name=nm, uid=uid, n=r.n, n_per_pass=r.n_per_pass, arc_h=r.arc_h, rms_mas=r.rms_mas, speed=r.speed,
                     v_lon=r.v_lon, v_lat=r.v_lat, mag_f146=r.mag_f146, mag_f106=r.mag_f106, mag_f158=r.mag_f158,
                     r_solutions=r.r_solutions, dyn_class=r.dyn_class, ra_mid=r.ra_mid, dec_mid=r.dec_mid, mjd_mid=r.mjd_mid,
                     pixel_stack_snr=VS.stack_snr.get("NEW " + uid, np.nan) if VS is not None else np.nan,
                     nearest_known_sep_as=r.sep_med_as, identification=ident(nm)))
pd.DataFrame(rows).to_csv(o("1083_new_vs_pinho.csv"), index=False)
dets = []
for nm, uid in NEW_CATALOG_OBJECTS.items():
    t, i = uid.split(":"); g = pd.read_parquet(w(f"{t}_detections.parquet")); g = g[g.obj == int(i)].copy(); g["name"] = nm
    dets.append(g[["name", "mjd", "filter", "sca", "ra", "dec", "ra_psf", "dec_psf", "kron_abmag", "det_significance"]])
pd.concat(dets).to_csv(o("1083_new_vs_pinho_detections.csv"), index=False)

# --- known objects on a detector --------------------------------------------------------------------------
K = pd.read_csv(w("K_final_known_in_field.csv"))
K = K[K.n_exposures_on_chip > 0].drop(columns=["recovered_obj"])
rec = {}
for t in ["K_final", "Kslow_final"]:
    m = pd.read_csv(w(f"{t}_objects_matched.csv")); m = m[m.matched]
    for kn, g in m.groupby("known"): rec.setdefault(kn, []).extend(f"{t}:{x}" for x in g.obj)
K["recovered_obj"] = K.known.map(lambda x: ",".join(rec[x]) if x in rec else None)

# --- fast movers (jump flags) -----------------------------------------------------------------------------
J = pd.read_csv(w("K_jump_pobjects.csv")); S = pd.read_csv(w("K_jump_phot.csv")); D = pd.read_csv(w("K_jump_objects_dets.csv"))
J = J.merge(S[["pobj", "Veq", "Vsd", "snr"]], on="pobj", how="left")
J = J[J.arc_h > 0.15].copy()                       # drops degenerate chains (all detections within one exposure pair)
K["recovered_jumpflags"] = K.known.isin(set(J.known.dropna()))
K.to_csv(o("1083_known_on_chip.csv"), index=False)
ang = np.radians(12.56); elong = 113.6              # field rotation tangent->ecliptic and solar elongation (05_object_table)
rg, vg = rate_curve(elong)
J["vlon"] = J.vra * np.cos(ang) - J.vde * np.sin(ang); J["vlat"] = J.vra * np.sin(ang) + J.vde * np.cos(ang)
J["r_circ"] = J.vlon.map(lambda v: rg[np.where(np.diff(np.sign(vg - v)) != 0)[0][0]] if (np.diff(np.sign(vg - v)) != 0).any() else np.nan)
unm = J[J.known.isna()].sort_values("pobj")
named = unm[unm.n_exp >= FAST_MIN_EXP].pobj.tolist()
J["name"] = J.pobj.map({p: "RMB-1083-" + FAST_LETTERS[i] for i, p in enumerate(named)}).fillna("")
J["status"] = np.where(J.known.notna(), "known", np.where(J.pobj.isin(named), "unmatched, strong", f"unmatched, weak (<{FAST_MIN_EXP} exposures)"))
lost = L[L.candidate.str.startswith("jump:")].assign(t=lambda q: q.object + " (3-sigma " + (q.ra_3sig_as / 3600).round().astype(int).astype(str) + " deg)").groupby("candidate").t.agg(" or ".join)
J["lost_orbit_possible"] = ("jump:" + J.pobj.astype(str)).map(lost).fillna("")
J["known"] = J.known.fillna("").str.strip("';").str.replace("DES=", "")
J["passes"] = J.pobj.map(D.groupby("pobj").file.agg(lambda s: ",".join(sorted(set(s.str[8:11])))))
cols = ["pobj", "name", "status", "known", "lost_orbit_possible", "n_exp", "passes", "scas", "arc_h", "rate", "pa", "vra", "vde",
        "vlon", "vlat", "rms", "Veq", "Vsd", "r_circ", "frac_in_ours", "frac_in_pinho", "ra", "dec", "mjd"]
J[cols].round(4).to_csv(o("1083_fast_movers.csv"), index=False)
dd = D[D.pobj.isin(J.pobj)].merge(J[["pobj", "name", "known"]], on="pobj")
dd[["pobj", "name", "known", "mjd", "ra", "dec", "filter", "sca", "x", "y", "file"]].sort_values(["pobj", "mjd"]).to_csv(o("1083_fast_movers_detections.csv"), index=False)
S.to_csv(o("1083_fast_movers_photometry.csv"), index=False)
if VS is not None:
    VA = pd.read_csv(w("verify_alignment.csv")) if os.path.exists(w("verify_alignment.csv")) else None
    out_vs = VS.reset_index()
    if VA is not None: out_vs = out_vs.merge(VA, on="label", how="left")
    out_vs.to_csv(o("1083_pixel_stacks.csv"), index=False)
print("tables written to", out)
print(J[cols[:12] + ["Veq"]].round(2).to_string())
