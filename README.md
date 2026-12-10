# Moving objects in Roman Space Telescope commissioning data (Program 1083)

> **Status: pre-release (2026-12-10). Not peer reviewed.** Nothing here has been submitted to or designated by the Minor Planet Center. Labels such as `RMB-1083-A` are our own provisional names, not MPC designations.

This repository is an independent search for asteroids and other moving objects in public commissioning data from NASA's Nancy Grace Roman Space Telescope. It covers Program 1083 (an ecliptic field observed for 13.8 h on 30 Sep–1 Oct 2026) and, briefly, the Program 1086 mosaic. It checks the first published moving-object catalog for this field, **Ricardo Pinho's ROMAN-1083E** ([Hugging Face dataset](https://huggingface.co/datasets/rpinho1/roman-1083-ecl-moving-objects), CC BY 4.0). It then extends the search to main-belt asteroids and to fast movers that the pipeline catalogs miss.

## Findings

| Finding | Evidence | Strength |
|---|---|---|
| **Pinho's catalog largely reproduces** | Our pipeline was run blind, with object lists frozen before we opened his files (`data/blind_freeze/`). It recovers 167 of his 176 objects by shared detections: all 48 of his known objects (45 `known_positive_control` + 3 `known_uncertain_recovery`), 76/79 main-belt, 13/13 Hilda/Trojan, 27/30 TNO and 3/4 Centaur candidates, but 0/2 of his `NEA/Hungaria/MarsX_cand` objects. Shared positions agree to a median of 42 mas | Strong |
| 8 of the 9 Pinho objects we missed are real | Difference-image stacks of the L2 pixels: SNR 10–16; the 5 trailed ones are aligned with the motion, the 3 slow ones are untrailed | Strong |
| **One Pinho candidate is probably spurious** (ROMAN-1083E-004) | No signal in the pixel stack (SNR 3; no epoch above 3σ) | Moderate |
| **6 main-belt objects not in Pinho's catalog and matching no usable known orbit** (RMB-1083-A, B, C, E, F, plus G as probable) | 44–100 detections over 7–14 h across 2–3 passes. Pixel stacks have SNR 14–24 with trails aligned to within 12°; G is off by 31°. A false-alarm test that scrambles exposure times gives no track this long | Strong for A–F; G probable |
| A seventh such object is the known **2022 QE120** (formerly RMB-1083-D) | 20″ from its poorly determined prediction (3σ 164″), with the same motion to 0.1″/h | Strong |
| A or B could be the lost object 2022 SH279 | Inside its 2° × 0.5° uncertainty window, with a rate within 2″/h | Unverified |
| **The pipeline catalogs miss faint fast movers** | The known 2012 QD71 (V 22.3, 45″/h) was on a detector for 72 exposures but appears in no L4 catalog. 630636 and 526669 are also absent | Strong |
| **Detector jump flags recover them** | Fast trails are flagged as cosmic-ray "jumps" in the up-the-ramp reads. Linking those flags recovers all 9 known asteroids faster than 28″/h (0.03–0.12″ from JPL predictions). It also finds **10 unmatched objects at 29–43″/h** (RMB-1083-H to Q, V≈22–23) that appear in neither catalog search | Strong (exposure-to-exposure confirmation with a velocity-reversed control) |
| Some of H–Q may be recoveries of lost asteroids | Four lie inside the 14°–50° uncertainty regions of lost objects with similar predicted motion | Unverified; cannot be tested with a single night |
| **No close-approaching NEO in the field** | No mover faster than 80″/h passes the confirmation test; the fastest real object moves at 45″/h | Strong for "nothing fast"; one night cannot classify individual orbits |
| Known-object recovery from Roman's position | Roman is about 1.41 million km from Earth. Using JPL Horizons predictions for Roman's position (`500@-211`), 54 of the 57 known objects that fell on a detector are recovered (51 by catalog, 3 more by jump flags), at a median 85 mas | Strong |
| Program 1086 (32-tile mosaic, 3 × 107 s per tile) | 107 known asteroids recovered and an excess of about 100 unknown 3-point tracklets. Individual objects cannot be confirmed; the trail test fails even for known objects in this pre-focus data | **No discoveries claimed** |

Details, tables and method: [`docs/report.md`](docs/report.md). Object tables: `data/derived/` (see [`data/README.md`](data/README.md)).

## Credit and prior art

- **The moving-object search of Program 1083 is Ricardo Pinho's** (posted 2026-12-09, catalog ROMAN-1083E). This repository reproduces and extends it; it does not claim the field first. His catalog is fetched by `pipeline/fetch_pinho.py` and is not redistributed here. The comparison tables carry his object IDs.
- **Using `jump_indices` to find fast movers is not our idea.** It has been described by W. Schultz (cited in R. Pike's 2026 Sagan Workshop talk) and by Benecchi et al. (2026), and it is the subject of the approved Roman Cycle 1 program "Recovering NEO Streaks from Roman WFI Data" (PI Sasli). What is shown here is its application to the public L2 files with an exposure-to-exposure confirmation test.

## Known limitations

- **Commissioning data.** STScI says commissioning products are not representative of science quality. Photometric zero points are provisional, and the 0.1 Hz pointing jitter inflates jump flagging.
- **One night.** Every object has an arc of at most 13.8 h. That gives rates and directions, not orbits. Distances come from a circular-orbit rate model and are classes, not measurements.
- **Magnitudes.** Kron magnitudes of trailed sources are about 1.2–1.4 mag fainter than the known objects' V. The V values quoted for the fast movers are calibrated against known asteroids in the field, with about ±0.5 mag scatter.
- **Completeness.** Our catalog search is less complete than Pinho's at the faint end and for TNO rates below about 0.8″/h. The jump-flag search only covers motions of about 28–80″/h.
- **Known-object lists.** These come from SkyBoT and JPL Horizons as of 2026-12-10 (`data/known/`). Very recent or very poorly determined orbits can be missing or useless for matching. Only the MPC's identification process is definitive.

## Reproduce

Everything needed is in this repository plus the public bucket `s3://stpubdata/roman/public/` (read anonymously) and Pinho's catalog on Hugging Face. No account is needed.

```bash
pip install -r requirements.txt     # exact versions (Python 3.13); or: conda env create -f environment.yml
make quick                          # ~10 min, no Roman download: rebuilds every table in data/derived/ from data/intermediate/
make full                           # everything from the bucket: ~17 GB transferred, ~2 h on 4 cores
```

Large files go to `$RMA_WORK` (default `./work/`). `make quick` ends by comparing its tables with the committed ones and should report "identical" for each file. `make full` runs the steps below; each can also be run as its own target. It needs about 20 GB of free disk in `$RMA_WORK` and 15 GB of RAM. Set `PINHO_FROM=<dir>` to use an already-downloaded copy of Pinho's catalog (its SHA-256 sums are still checked).

**What to expect.** A full rerun on 2026-12-10 (4 cores, pinned versions, fresh working directory) reproduced every table in `data/derived/` byte for byte, and with them every number in this README. Most of the time goes to the jump-flag track search (`11`, about an hour) and the two linking runs (about 25 min). The known-object match uses the committed ephemerides in `data/known/` rather than live queries, so it gives the same answer every time; rerunning `pipeline/run_known_check.py` against today's orbits can change identifications. The Program 1086 trail-direction test is the only step that does not match its first run exactly: the scripted version passes 10 of 53 known objects where the original inline version passed 7 (`data/derived/1086/pixel_alignment_original.csv`). Both are close to the 22% expected by chance, which is why no 1086 discoveries are claimed.

| Target | Scripts | What it does |
|---|---|---|
| `catalogs` | `00_fetch_catalogs.py` | download the 4,320 L4 per-exposure catalogs of Program 1083 (11.7 GB) and build the exposure table |
| `detections`, `static` | `01`, `02` | 17.6 M detections from passes 1–3; drop sources that repeat in other exposures → 1.09 M orphans |
| `link`, `link-slow` | `03`, `04`, `05` | per-pass linking, cross-pass linking, object tables; each with a time-scrambled null run that sets the "secure" threshold |
| `known` | `06` | match to the committed Roman-centric Horizons ephemerides; list known objects that fell on a detector |
| `compare` | `fetch_pinho.py`, `07` | detection-level comparison with Pinho's catalog |
| `pixels` | `08`, `09` | L2 difference-image stacks for the disagreement list, and the trail-direction test |
| `jumps`, `fast` | `10`–`16` | fetch `jump_indices` from 2,160 L2 files (1.6 GB), link flagged pixels within each exposure, confirm in the adjacent exposure, chain into objects, convert to sky, run trail photometry, and check against poorly determined orbits |
| `tables`, `check` | `17`, `compare_tables.py` | write `data/derived/`, compare with the committed tables |
| `survey1086` | `00`, `01`, `20`, `21`, `08`, `09` | Program 1086 tracklets, known-object match, pixel test |

**Known objects and Roman's position.** Roman orbits the Sun–Earth L2 point, about 1.41 million km from Earth during these observations. That shifts a main-belt asteroid's apparent position by up to about 0.4° relative to a geocentric prediction. All known-object predictions therefore use JPL Horizons with Roman (`-211`) as the observer. SkyBoT, which only works geocentrically, is used just to list candidates in a widened cone, after a geometric correction to Roman's viewpoint. `pipeline/run_known_check.py` reruns these queries. Its outputs as of 2026-12-10, including a run without SkyBoT's 120″ uncertainty filter, are committed in `data/known/` (see [`data/known/README.md`](data/known/README.md)), because the services' contents change.

## Layout

```
romankit/          reusable library: bucket access, catalog metadata, fast range reads of L2 ASDF arrays,
                   jump-flag linking, null tests, Roman-centric known-object queries, rate-distance model
pipeline/          numbered steps (paths in pipeline/common.py; provisional names in pipeline/names.py)
data/derived/      published tables (object lists, Pinho comparison, known objects, fast movers, pixel tests)
data/intermediate/ small inputs for `make quick` (~4 MB)
data/known/        JPL Horizons / SkyBoT outputs used for known-object matching
data/blind_freeze/ SHA-256 sums of the object lists frozen before the comparison with Pinho
docs/              full write-up
```

## Data provenance

- **Roman WFI commissioning data.** Program 1083, passes 001–003 (F146 × 24, F106 × 48, F158 × 48 exposures of 294 s, 2026-09-30 16:20 to 10-01 06:11 UTC, RA 303.14°, Dec −19.86°). Program 1086 (32-tile mosaic, F106, 2026-10-09). Products were processed by STScI with romancal 1.2.0 and read from `s3://stpubdata/roman/public/`.
- **Known objects.** IMCCE SkyBoT and JPL Horizons, queried 2026-12-10.
- **Comparison catalog.** R. Pinho, ROMAN-1083E (CC BY 4.0), the version with the SHA-256 sums listed in `pipeline/fetch_pinho.py`.

## How AI was used

The analysis, code and text were produced by AI agents (Claude, Anthropic) working under the author's direction; see [`AI_USE.md`](AI_USE.md). The author is responsible for the content.

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Derived data and text: CC BY 4.0 ([`LICENSE-DATA`](LICENSE-DATA)). Citation: [`CITATION.cff`](CITATION.cff).
