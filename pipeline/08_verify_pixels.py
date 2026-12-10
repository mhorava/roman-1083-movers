"""Pixel-level check of moving-object candidates on L2 cal images.
For each object: up to N epochs; stamp at the predicted pixel position minus the same pixels in the
same-pass exposure where the object is farthest away (removes static sky); median-stack the differences.
Input CSV columns: label, l2key, x, y, ref_l2key. Output: stamps npz + summary csv + png."""
import sys, os, time, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from common import w, d, KNOWN, PINHO, WORK
from romankit import l2fast, bucket
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
inp, out = sys.argv[1], sys.argv[2]
H = 15
L = pd.read_csv(inp)

def stamp(key, x, y):
    fs = bucket.fs(); l2fast.read_rows.__defaults__[0].clear()
    xi, yi = int(round(x)), int(round(y))
    y0, y1 = max(0, yi - H), min(4088, yi + H + 1)
    rows = l2fast.read_rows(fs, key, "data", y0, y1)
    s = np.full((2 * H + 1, 2 * H + 1), np.nan, np.float32)
    x0, x1 = max(0, xi - H), min(4088, xi + H + 1)
    s[(y0 - (yi - H)):(y0 - (yi - H)) + (y1 - y0), (x0 - (xi - H)):(x0 - (xi - H)) + (x1 - x0)] = rows[:, x0:x1]
    return s

def one(r, tries=3):
    for k in range(tries):                       # retry: the bucket occasionally resets a range read
        try:
            a = stamp(r.l2key, r.x, r.y); b = stamp(r.ref_l2key, r.x, r.y)
            return a, b
        except Exception as e:
            print("fail" if k == tries - 1 else "retry", r.label, e); time.sleep(2 * (k + 1))
    return None, None

with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(one, [r for _, r in L.iterrows()]))
L["ok"] = [a is not None for a, b in res]
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]; rr = np.hypot(xx, yy)
rows, stacks = [], {}
for lab, g in L.groupby("label", sort=False):
    idx = g.index[g.ok]
    D = np.array([res[i][0] - res[i][1] for i in idx]); A = np.array([res[i][0] for i in idx])
    if len(D) == 0: continue
    st = np.nanmedian(D, 0); stacks[lab] = (st, np.nanmedian(A, 0))
    ap = np.nansum(st[rr <= 2.5]); bg = st[(rr > 6) & (rr < 13)]
    noise = np.nanstd(bg) * np.sqrt((rr <= 2.5).sum())
    # per-epoch SNR
    per = [np.nansum(d[rr <= 2.5]) / (np.nanstd(d[(rr > 6) & (rr < 13)]) * np.sqrt((rr <= 2.5).sum())) for d in D]
    rows.append(dict(label=lab, n_epochs=len(D), stack_snr=ap / noise, median_epoch_snr=float(np.nanmedian(per)),
                     frac_epochs_snr_gt3=float(np.mean(np.array(per) > 3))))
S = pd.DataFrame(rows); S.to_csv(out + "_summary.csv", index=False)
np.savez_compressed(out + "_stacks.npz", **{k: v[0] for k, v in stacks.items()})
if len(stacks) > 60: stacks_plot = dict(list(stacks.items())[:60])
else: stacks_plot = stacks
n = len(stacks_plot); fig, axs = plt.subplots(int(np.ceil(n / 6)), 6, figsize=(14, 2.5 * np.ceil(n / 6)))
for ax, (lab, (st, raw)) in zip(np.atleast_1d(axs).ravel(), stacks_plot.items()):
    v = np.nanpercentile(st, [5, 99.5]); ax.imshow(st, origin="lower", cmap="gray", vmin=v[0], vmax=v[1])
    snr = S.set_index("label").stack_snr.get(lab, np.nan)
    ax.set_title(f"{lab}\nstack SNR {snr:.0f}", fontsize=7); ax.set_xticks([]); ax.set_yticks([])
for ax in np.atleast_1d(axs).ravel()[n:]: ax.axis("off")
plt.tight_layout(); plt.savefig(out + "_stacks.png", dpi=110)
print(S.to_string())
