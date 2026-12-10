# How AI was used

## Tools

- **Claude (Anthropic), run as autonomous agents via Claude Code**, in several parallel sessions on 9–10 December 2026.  
The main analysis and this repository were produced by Claude Opus 5.5. Separate agent sessions  
ran the network-dependent known-object queries (JPL Horizons, SkyBoT), fetched the comparison catalog and read the  
MPC documentation.

## What the agents did

| Stage                | Done by agents                                                                             | Human role                                                                       |
| -------------------- | ------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------- |
| Question             | Proposed the main-belt extension and the comparison with Pinho's catalog                   | Asked for it; set the priorities (comparison first, NEO risk as a side interest) |
| Data access and code | Wrote all code in `romankit/` and `pipeline/`                                              |                                                                                  |
| Analysis             | Designed and ran linking, null tests, pixel tests, jump-flag search, known-object matching |                                                                                  |
| Blind comparison     | Froze the object lists before opening Pinho's files (`data/blind_freeze/`)                 |                                                                                  |
| Writing              | Drafted README, report                                                                     | Reviewed                                                                         |

## Known failure modes we looked for

LLM agents can state inferences as facts, choose analysis steps that confirm what they expect, and mislabel data.  
Countermeasures used here: a blind freeze before the comparison; time-scrambled null runs that set the detection  
thresholds; a selection-independent pixel test (trail direction vs motion); an exposure-to-exposure confirmation with a  
velocity-reversed control for the jump-flag tracks; an independent re-query of the spacecraft positions; and a full rerun  
of the pipeline from the public bucket. Several errors were caught this way and are noted in the  
text (for example a false link removed after the pixel test). None of this replaces expert review.
