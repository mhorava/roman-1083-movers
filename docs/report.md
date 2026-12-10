# Moving objects in public Roman WFI commissioning data: an independent check of Program 1083, extended to the main belt

*Full write-up, 2026-12-10. All numbers come from our own runs on `s3://stpubdata/roman/public/` with the code in this repository, except where marked "Pinho". Commissioning data: the focus and pointing were not final and photometric calibration was incomplete (STScI caveats).*

## Bottom line

1. **Pinho's Program 1083 result mostly reproduces.** Our pipeline was run blind: the object lists were frozen (SHA-256 sums in `data/blind_freeze/`) at 07:29 UTC on 2026-12-10, before we opened his files. It recovers **167 of his 176 objects** by shared detections. That includes all 48 of his known objects (45 `known_positive_control` plus 3 `known_uncertain_recovery`), 76 of 79 main-belt objects, 13 of 13 Hildas/Trojans and 27 of 30 TNO candidates. On shared detections our positions agree to a median of **42 mas**.
2. **The two lists disagree in both directions, and pixel stacks resolve most of it.**
   - Of his 9 objects we missed, **8 are real** in difference-image stacks of the L2 pixels (stack SNR 10–16). The 5 trailed ones line up with the motion direction within 8.3°; the 3 slow ones (E115, E121, E127) are untrailed, with trails under 1 px, so the direction test does not apply to them. Our misses are at faint magnitudes or slow (TNO) rates.
   - **1 of his is probably spurious:** ROMAN-1083E-004, a "Centaur/SDO" candidate with 15 detections, shows nothing in the pixels (stack SNR 3, no epoch above 3σ).
   - **We find 7 multi-pass objects that are not in his catalog.** Six are strong: 53–100 detections over 7–14 h, stack SNR 14–24, trails aligned with the motion within 12°. One is probable. All are main-belt or outer-belt/Hilda by rate. They are listed below as RMB-1083-A to G.
   - **One of the 7 is a known object with a poor orbit.** Rechecking without SkyBoT's 120″ uncertainty filter, RMB-1083-D is **2022 QE120**: 17″ and 10″ from its prediction (3σ window 164″ × 93″) with the same motion to 0.1″/h. That leaves **6 that match no known orbit**. RMB-1083-A or B (not both) could be **2022 SH279**, whose orbit is very poorly determined (3σ 2.0° × 0.5°). Its predicted rate is within 2″/h of both.
   - **1 of ours was a false link.** It had 32 detections and shows no pixel signal; we removed it.
3. **Known-asteroid check from Roman's own position.** Roman is about 1.41 million km from Earth, which moves a main-belt asteroid by up to roughly 0.4° compared with geocentric predictions. Using JPL Horizons with observer `500@-211`: **57 known objects** fell on a detector during the sequence and we recover **51**, at a median offset of **85 mas** (Pinho: 118 mas). Five of the six misses spent 2–15 exposures on a detector. The sixth, **2012 QD71** (V≈22.3, 45″/h), was on chip for 72 exposures but is **absent from the L4 catalogs**. Its 3.7″ trail is too diluted for the pipeline's source finder, so any L4-catalog search, his or ours, is blind to fast movers this faint. The jump-flag search (point 5) recovers QD71 and two of the other misses, 630636 and 526669, which brings the total to **54 of 57**. The last three were on a detector for only 2–12 exposures, at 13–17″/h.
4. **Program 1086** is a 32-tile HLWAS mosaic at ecliptic latitude −3°, 9 Oct, with 3 × 107 s exposures per tile. The 3-exposure tracklets recover **107 known asteroids**. They also show a statistical excess of about 100 unknown tracklets moving in the asteroid direction. However, 8-minute arcs with 3 points can't confirm objects one by one in this data: the trail-direction test fails even on known objects, because the PSF was blurred before final focus. **We claim no 1086 discoveries.**
5. **Fast movers and NEO-like motion (jump-flag search on all 2,160 exposures of passes 1–3).**
   - **No confirmed mover faster than 80″/h**, and the fastest real object is the known 2012 QD71 at 45″/h. Above 80″/h, forward and velocity-reversed adjacent-exposure tests agree at chance level. The only fast "tracks" are a detector-edge artifact on SCA 7. So there is no close-approaching NEO in this field.
   - **All 9 known asteroids faster than 28″/h are recovered** (r = 1.7–2.3 AU, V 19.1–22.5). Three of them are missing from both L4-catalog searches (2012 QD71, 630636, 526669), and two more are missing from Pinho's (2010 TW75, 2019 RB43).
   - **10 more objects at 29–43″/h match no orbit with a usable uncertainty.** They are RMB-1083-H to Q, with 16–103 exposures, and six of them span all three passes (up to 13.8 h). They are fainter than every known one (V≈22.2–23.0, ±0.5) and appear in neither catalog search. The rates put them at roughly 1.7–2.3 AU (Hungaria, inner belt, Mars-crosser), but a 13-hour arc can't tell a Mars-crosser from an Amor-type NEA, so **we claim nothing NEO-like**. For four of them, a lost object's uncertainty region (3σ of 14° to 50°) covers the field with matching motion, so some may be recoveries rather than discoveries.

## What is actually new here

| Claim | Status |
|---|---|
| Moving objects / TNOs in 1083 | Pinho, Dec 9; independently reproduced here (167/176) |
| Main-belt objects in 1083 | Mostly Pinho's (79 MBA candidates). **7 more here** (A–G), pixel-confirmed and not in his catalog. One is 2022 QE120, a known object with a poor orbit; 6 match no usable orbit |
| Fast inner-belt movers (29–43″/h) in 1083 | **New here:** 10 unmatched (H–Q), plus 9/9 known recovered. Not in either L4-catalog search |
| One Pinho candidate (E-004) likely spurious | New (pixel test) |
| L4 catalogs miss known fast movers (2012 QD71) | New observation for this dataset; consistent with Masiero 2025 and Benecchi 2026 on romancal treating trails as cosmic rays |
| Fast movers from `jump_indices` | **Idea not new** (W. Schultz, cited in R. Pike's 2026 Sagan Workshop talk; Benecchi et al. 2026; approved Cycle 1 program "Recovering NEO Streaks from Roman WFI Data", PI Sasli). Applying it to the public L2 files, with a velocity-reversed control, is shown here |

## New objects relative to Pinho (Program 1083, dataset K)

Kron AB magnitudes (not calibrated for trailing; the absolute zero point is uncertain). The distance comes from a circular, coplanar orbit model at solar elongation 113.6°, so treat it as a class, not an orbit.

| name | det | per pass (F146/F106/F158) | arc h | rms mas | rate ″/h | v_lon / v_lat | F106 | r (AU) | class | stack SNR | nearest known |
|---|---|---|---|---|---|---|---|---|---|---|---|
| RMB-1083-A | 100 | 15/37/48 | 13.8 | 79 | 11.2 | +10.0 / +5.1 | 24.7 | 2.9 | main belt | 19 | 121″ |
| RMB-1083-B | 100 | 16/42/42 | 13.8 | 74 | 11.4 | +9.2 / +6.7 | 24.3 | 3.0 | main belt | 24 | 167″ |
| RMB-1083-C | 76 | 20/29/27 | 13.8 | 132 | 11.8 | +6.7 / +9.7 | 25.3 | 3.3 | outer MB/Hilda | 14 | 49″ |
| ~~RMB-1083-D~~ = 2022 QE120 | 58 | 13/30/15 | 13.5 | 156 | 24.9 | +11.5 / +22.1 | 24.1 | 2.7* | main belt, high inclination | 14 | 2022 QE120, 20″ (poor orbit, 3σ 164″) |
| RMB-1083-E | 54 | 0/11/43 | 7.0 | 74 | 10.2 | +2.4 / +9.9 | 24.7 | 4.5* | outer MB/Hilda | 23 | 116″ |
| RMB-1083-F | 53 | 21/32/0 | 7.8 | 125 | 11.2 | +11.1 / −1.5 | 25.4 | 2.8 | main belt | 16 | 117″ |
| RMB-1083-G (probable) | 44 | 14/3/27 | 12.6 | 84 | 7.9 | +5.2 / +6.0 | 25.5 | 3.6 | outer MB/Hilda | 19 | 188″ |

\*The coplanar model is a poor fit when the latitude rate is large.
"Nearest known" is for orbits with a usable uncertainty. **Recheck with no uncertainty filter** (281 objects, 22 more than the first run, all with SkyBoT errors above 120″): D is 2022 QE120. A or B may be 2022 SH279: A is 5″ and 1374″ off in RA/Dec and B is 1899″ and 1577″ off, against a 3σ window of 7244″ × 1724″, with rate differences of 2.1 and 0.8″/h. The other lost objects (3σ over 2°) have rates that don't fit C, E or F; G sits inside the windows of 2013 WQ8 and 2014 HX464, which are 33° to 55° wide, so they say nothing. Only the MPC's own identification process can settle these.

## Fast movers from jump flags (Program 1083, dataset K)

`romancal` flags a fast trail as a cosmic-ray "jump" because the trail crosses each pixel in a few seconds. We read `jump_indices` from all 2,160 L2 files and grouped the flagged pixels of each up-the-ramp read into events. We then linked events that move linearly within one exposure (≥5 reads). A track counts as confirmed only if the same mover appears where predicted in the next exposure of the same detector. The data are undithered, so the pixel frame is shared. The same prediction with the velocity reversed serves as the control. At 10–80″/h, about 98% of tracks are confirmed and almost none of the reversed predictions match. Above 80″/h the two are equal, so nothing there is real. Confirmed tracks at ≥28″/h are chained across exposures, converted to sky with a local fit to the same exposure's L4 catalog, and linked across detectors and passes. Known objects come out at 0.03–0.12″ from their Horizons predictions, and the per-object quadratic residuals are about 10 mas. Magnitudes come from trail photometry on difference images, calibrated per filter against the known objects in the same list. That is crude, with ±0.5 mag scatter.

| name | exp | passes | arc h | rate ″/h | PA ° | v_lon / v_lat | V (±0.5) | possible lost-orbit identity |
|---|---|---|---|---|---|---|---|---|
| RMB-1083-H | 103 | 1,2,3 | 12.6 | 32.0 | 71 | +27.3 / +16.9 | 22.4 | 2016 UJ181 (3σ 45°) |
| RMB-1083-I | 92 | 1,2,3 | 13.8 | 34.6 | 65 | +27.4 / +21.2 | 22.3 | none |
| RMB-1083-J | 58 | 1,2,3 | 9.7 | 28.7 | 46 | +15.9 / +23.9 | 22.2 | none |
| RMB-1083-K | 42 | 1,2,3 | 13.0 | 29.9 | 22 | +5.0 / +29.5 | 22.6 | none |
| RMB-1083-L | 40 | 1,2,3 | 12.3 | 29.9 | 70 | +25.1 / +16.3 | 22.5 | 2016 UJ181 |
| RMB-1083-M | 32 | 1,2 | 4.5 | 43.4 | 49 | +25.7 / +35.0 | 22.4 | none |
| RMB-1083-N | 24 | 1 | 2.0 | 36.7 | 86 | +35.3 / +10.2 | 22.7 | 2020 HW168 (3σ 50°) |
| RMB-1083-O | 21 | 1 | 1.7 | 40.9 | 28 | +11.2 / +39.3 | 22.9 | none |
| RMB-1083-P | 20 | 1 | 1.8 | 38.6 | 73 | +33.5 / +19.2 | 23.0 | 2015 GA79 or 2019 OZ63 (3σ 14°–18°) |
| RMB-1083-Q | 16 | 1 | 1.8 | 41.5 | 84 | +39.5 / +13.0 | 22.9 | none |

Four more unmatched chains have only 3–5 exposures and are not claimed. A single lost object can be at most one of these. With known objects nearby at r≈2 AU and phase ≈28°, V≈22.2–23.0 means H≈19–20, so roughly 0.3–0.5 km. Several latitude rates are large (+20 to +39″/h), which points to high inclinations, as with the known 322752 and 2012 QD71. The circular model puts the known fast objects 0.2–0.3 AU too close, so we don't quote individual distances.

## Method (short)

1. **Static removal.** We took 17.57 M L4 detections from 120 exposures × 18 SCAs. A detection is static if another detection lies within 0.15″ in at least 2 of 24 reference exposures taken ≥0.75 h away. That removes 94% and leaves 1.09 M orphans.
2. **Per-pass linking.** Seed pairs of detections three exposures apart (≤100″/h). Then 4-D (position at reference time, velocity) grid-hash clustering, then iterative predict, match within 0.35″ and refit across the pass.
3. **Cross-pass linking.** Tracklets are predicted with their mean velocity, which is exact for constant acceleration. Each linked track is then regrown with a quadratic over all 120 exposures.
4. **Null test.** We permuted exposure labels within each pass and reran everything. Null tracks reach at most 29 detections (36 in the slow-rate run), so "secure" means more detections than any null track.
5. **Known objects.** For each epoch: Roman's position from Horizons `-211`, a SkyBoT 1.5° geocentric cone, conversion to Roman-centric directions, then precise Horizons ephemerides for 259 candidates (281 in the rerun without the uncertainty filter). The outputs are committed in `data/known/`, because the services change over time; `pipeline/run_known_check.py` reruns them.
6. **Jump-flag search.** Described in its own section above; scripts 10–15.
7. **Pixel check.** For each object, 12 epochs of 31×31 L2 stamps, each minus the same pixels in the same-pass exposure where the object is farthest away. The differences are median-stacked. Trail orientation against motion direction is a check that doesn't depend on how detections were selected.

## Limits and honest caveats

- Our pipeline is less complete than Pinho's at the faint end and at TNO rates below about 0.8″/h. That is where our 8 real misses sit.
- Photometry is Kron on trailed sources and is about 1.2 mag fainter than V for known asteroids. Use it for ranking only.
- The single-pass "secure" class turned out to include static-star residue at rates of 0.4–3″/h, so we make no claims from single-pass catalog objects.
- Jump-flag magnitudes are calibrated against Horizons V of known objects in the same field, with ±0.5 mag scatter per filter.
- Every bit of this is commissioning data. STScI specifically warns that jump flagging was too aggressive during the 0.1 Hz pointing oscillation.

## Files

See the repository README for the layout. Tables are in `data/derived/`.
