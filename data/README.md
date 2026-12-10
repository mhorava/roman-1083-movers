# Data

All tables are plain CSV. Times are MJD (UTC), positions ICRS degrees, rates arcsec/hour, separations arcsec.
"Our" object ids look like `K_final:47` (main run) or `Kslow_final:94` (slow-rate run); they are internal to a run.

## derived/ (written by `pipeline/17_tables.py`)

| file | contents |
|---|---|
| `1083_objects_all.csv` | every linked object from the two catalog runs after merging duplicates (451): quality (`secure` = more detections than any null track), detections per pass, arc, astrometric rms, rates (`v_lon`, `v_lat` = ecliptic longitude/latitude rates), Kron magnitudes per filter (not corrected for trailing), circular-orbit distance solutions and class, nearest known object (`known`, `sep_med_as`, `matched`), and the best-matching Pinho object (`pid`, `shared` detections, `in_pinho` = ≥30% shared) |
| `1083_pinho_vs_ours.csv` | Pinho's 176 objects with the best-matching object of ours and the fraction of his detections we share (`in_ours` = ≥30%) |
| `1083_new_vs_pinho.csv`, `..._detections.csv` | the 7 catalog objects not in Pinho's list (RMB-1083-A to G): summary, pixel-stack SNR, nearest usable known orbit, identification against poorly determined orbits; and every detection |
| `1083_known_on_chip.csv` | the 57 known objects predicted on a detector at least once: V, distances, orbit uncertainty, rate, which of our objects recovered it, and whether the jump-flag search did |
| `1083_pixel_stacks.csv` | difference-image stack tests for the disagreement list (`NEW` = ours not in Pinho, `PINHO-ONLY`, `CTRL` = known controls): stack SNR, per-epoch SNR, trail length in pixels, trail-vs-motion angle `dpa` and `aligned` (trail ≥ 6 px and \|dpa\| < 20°) |
| `1083_fast_movers.csv` | jump-flag objects at ≥ 28″/h: name (H–Q for unmatched objects with ≥ 16 exposures), known identity, possible lost-object identity (with its 3σ size), exposures, passes, detectors, arc, rate, position angle, sky and ecliptic rates, quadratic-fit rms (″), V-equivalent magnitude and scatter, circular-orbit distance (indicative only), fraction of detections also in our and Pinho's catalogs |
| `1083_fast_movers_detections.csv` | per-exposure positions of those objects (mid-exposure; pixel x, y on the detector; source file) |
| `1083_fast_movers_photometry.csv` | trail photometry summary (V-equivalent, calibrated per filter on the known objects in the list) |
| `1086/tracklet_counts.csv` | Program 1086 3-exposure tracklets, real vs displaced-middle-exposure null, by minimum detection significance, and how many match known objects |
| `1086/pixel_alignment_original.csv` | trail-direction test for 1086 tracklets as first run (7 of 53 known objects aligned); `make survey1086` recomputes it with `pipeline/09_trail_alignment.py` (10 of 53 in the rerun; both near the 22 % chance rate) |

## intermediate/ (inputs for `make quick`)

`1083_meta.parquet` (exposure table), `K_final_*` and `Kslow_final_*` (object tables and detections of the two catalog runs,
byte-identical to the blind freeze, see `blind_freeze/SHA256SUMS`), `K_jump_objects_dets.csv.gz` and `K_jump_objects_sky.csv`
(jump-flag chains converted to sky), `K_jump_phot.csv` (trail photometry), `verify_summary.csv` and `verify_alignment.csv`
(pixel tests), and the pixel-test input lists `verify_input_1083.csv`, `verify_input_1086.csv`.

## known/ — see known/README.md
