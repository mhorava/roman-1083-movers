# Known-object queries (as run on 2026-12-10)

Produced by `pipeline/run_known_check.py`, which needs network access to `ssd.jpl.nasa.gov` (JPL Horizons) and
`ssp.imcce.fr` (SkyBoT). Committed because both services change as orbits are updated.

**Why this is not a plain SkyBoT query.** Roman orbits Sun–Earth L2, about 1.41 million km from Earth during Program 1083.
Seen from there, a main-belt asteroid sits up to ~0.4° away from its geocentric position. SkyBoT only computes geocentric
positions (it ignores a spacecraft location), so it is used only to find candidates:

1. Roman's geocentric ICRF position at each epoch from Horizons (`COMMAND=-211`, `CENTER=500@399`) → `roman_vectors.csv`.
   The times are UTC; the column labelled `jd_tdb` is in fact Horizons' JDUT for these files (queried with `TIME_TYPE=UT`).
2. A 1.5° geocentric SkyBoT cone per epoch, each object shifted to Roman's viewpoint with its SkyBoT distance → candidates
   within 0.45° + margin of the field centre (`candidates.csv`).
3. Precise astrometric ephemerides of every candidate with Roman as the observer (`CENTER=500@-211`, quantities 1,3,9,19,20,36:
   RA/Dec, rates, V, r, Δ, 3σ uncertainties) at the same epochs → `horizons_eph.csv`.

Epoch lists: `inputs/K_epochs.csv` (9 epochs spanning passes 1–3 of 1083), `inputs/1086_epochs.csv` (34 epochs).

| folder | command |
|---|---|
| `out_1083K` | `run_known_check.py --epochs inputs/K_epochs.csv --ra 303.135 --dec -19.861 --out out_1083K` (SkyBoT default: objects with positional uncertainty > 120″ dropped) — 259 candidates |
| `out_1083K_nofilter` | same with `--skybot-filter 0 --margin 0.25` — 281 candidates (the 22 extra all have uncertainties > 120″) |
| `out_1086` | `--epochs inputs/1086_epochs.csv --ra 312.205 --dec -20.004 --cone 3.0` with a field radius widened to cover the 32-tile mosaic (the exact radius was not recorded; `run_log.txt` has the epochs, distances and counts) — 1,920 candidates, `horizons_eph.csv.gz` |

Raw per-epoch SkyBoT responses are not committed (several MB each); rerunning regenerates them.
