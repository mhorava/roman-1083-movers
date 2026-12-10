# Reproduce the Roman Program 1083/1086 moving-object results from the public STScI bucket.
#   make quick   rebuild every table in data/derived/ from the small committed intermediates (~10 min, mostly the known-object match; fetches
#                Pinho's catalog, 1.3 MB, from Hugging Face)
#   make full    everything from raw public data (~13 GB transferred for 1083 + 3.5 GB for 1086; ~2 h on 4 cores)
# Large files go to $(RMA_WORK) (default ./work).
SHELL := /bin/bash
PY ?= python
export RMA_WORK ?= $(CURDIR)/work
W := $(RMA_WORK)
P := pipeline
KN := data/known
PASSES := 001 002 003

.PHONY: quick pinho full catalogs detections static link link-slow known compare pixels jumps fast tables survey1086 check

pinho:
	$(PY) $(P)/fetch_pinho.py $(if $(PINHO_FROM),--from-dir $(PINHO_FROM))

# ---- quick path: committed intermediates -> tables ------------------------------------------------------
quick: pinho
	mkdir -p $(W) && cp data/intermediate/* $(W)/
	gunzip -f $(W)/*.gz
	$(PY) $(P)/06_match_known.py $(W)/K_final $(KN)/out_1083K/horizons_eph.csv $(W)/1083_meta.parquet 001,002,003 $(W)/K_final
	$(PY) $(P)/06_match_known.py $(W)/Kslow_final $(KN)/out_1083K/horizons_eph.csv $(W)/1083_meta.parquet 001,002,003 $(W)/Kslow_final
	$(PY) $(P)/07_compare_pinho.py
	$(PY) $(P)/14_jump_link_unknown.py
	$(PY) $(P)/16_lost_orbit_check.py
	$(PY) $(P)/17_tables.py $(W)/derived
	$(PY) $(P)/compare_tables.py $(W)/derived data/derived

# ---- full path ------------------------------------------------------------------------------------------
catalogs:                                   # 4,320 L4 catalogs, ~11 GB
	$(PY) $(P)/00_fetch_catalogs.py 1083
detections: catalogs                        # 17.6 M detections -> K_det.parquet (2 GB)
	$(PY) $(P)/01_load_detections.py $(W)/1083_meta.parquet $(W)/K_det.parquet 001,002,003
static: detections                          # 1.09 M orphans
	$(PY) $(P)/02_static_filter.py $(W)/K_det.parquet $(W)/K_orph.parquet
link: static                                # main run (>=0.5"/h per pass, >=0.8"/h across passes) and its null
	for p in $(PASSES); do $(PY) $(P)/03_link_pass.py $(W)/K_orph.parquet $$p $(W)/K_p$$((10#$$p)) || exit 1; \
	  $(PY) $(P)/03_link_pass.py $(W)/K_orph.parquet $$p $(W)/K_p$$((10#$$p))null scramble $$((10#$$p)) || exit 1; done
	$(PY) $(P)/04_link_passes.py $(W)/K_orph.parquet $(W)/K_p1,$(W)/K_p2,$(W)/K_p3 $(W)/K_link 0.8
	$(PY) $(P)/04_link_passes.py $(W)/K_orph.parquet $(W)/K_p1null,$(W)/K_p2null,$(W)/K_p3null $(W)/K_linknull 0.8 scramble
	$(PY) $(P)/05_object_table.py $(W)/K_link $(W)/K_linknull $(W)/K_final
link-slow: static                           # slow run (>=0.25"/h, >=0.3"/h) for TNO rates
	for p in $(PASSES); do VMIN=0.25 $(PY) $(P)/03_link_pass.py $(W)/K_orph.parquet $$p $(W)/Kslow_p$$((10#$$p)) || exit 1; \
	  VMIN=0.25 $(PY) $(P)/03_link_pass.py $(W)/K_orph.parquet $$p $(W)/Kslow_p$$((10#$$p))null scramble $$((10#$$p)) || exit 1; done
	$(PY) $(P)/04_link_passes.py $(W)/K_orph.parquet $(W)/Kslow_p1,$(W)/Kslow_p2,$(W)/Kslow_p3 $(W)/Kslow_link 0.3
	$(PY) $(P)/04_link_passes.py $(W)/K_orph.parquet $(W)/Kslow_p1null,$(W)/Kslow_p2null,$(W)/Kslow_p3null $(W)/Kslow_linknull 0.3 scramble
	$(PY) $(P)/05_object_table.py $(W)/Kslow_link $(W)/Kslow_linknull $(W)/Kslow_final
known: link link-slow                       # uses the committed Horizons ephemerides (see data/known/README.md)
	$(PY) $(P)/06_match_known.py $(W)/K_final $(KN)/out_1083K/horizons_eph.csv $(W)/1083_meta.parquet 001,002,003 $(W)/K_final
	$(PY) $(P)/06_match_known.py $(W)/Kslow_final $(KN)/out_1083K/horizons_eph.csv $(W)/1083_meta.parquet 001,002,003 $(W)/Kslow_final
compare: known pinho
	$(PY) $(P)/07_compare_pinho.py
pixels: catalogs                            # L2 difference-image stacks for the disagreement list (range reads)
	$(PY) $(P)/08_verify_pixels.py data/intermediate/verify_input_1083.csv $(W)/verify
	$(PY) $(P)/09_trail_alignment.py data/intermediate/verify_input_1083.csv $(W)/verify $(W)/1083_meta.parquet
jumps:                                      # jump_indices from 2,160 L2 files (1.6 GB), tracks, confirmation
	$(PY) $(P)/10_fetch_jumps.py 1083 $(W)/1083_jumps 001,002,003
	$(PY) $(P)/11_jump_tracks.py $(W)/1083_jumps $(W)/K_jumptracks.parquet 0.1
	$(PY) $(P)/12_jump_consistency.py $(W)/K_jumptracks.parquet $(W)/K_jumptracks_conf.parquet
fast: jumps catalogs compare
	$(PY) $(P)/13_jump_objects_sky.py
	$(PY) $(P)/14_jump_link_unknown.py
	$(PY) $(P)/15_jump_photometry.py
	$(PY) $(P)/16_lost_orbit_check.py
tables: compare pixels fast
	$(PY) $(P)/17_tables.py $(W)/derived
check:
	$(PY) $(P)/compare_tables.py $(W)/derived data/derived
survey1086:                                 # Program 1086 mosaic: 3-exposure tracklets, known match, pixel test
	$(PY) $(P)/00_fetch_catalogs.py 1086
	$(PY) $(P)/01_load_detections.py $(W)/1086_meta.parquet $(W)/1086_det.parquet
	$(PY) $(P)/20_tracklets_3exp.py $(W)/1086_det.parquet $(W)/1086_meta.parquet $(W)/1086
	$(PY) $(P)/21_1086_known.py $(W)/1086_tracklets.parquet $(W)/1086_tracklets_known.parquet
	$(PY) $(P)/08_verify_pixels.py data/intermediate/verify_input_1086.csv $(W)/verify1086
	$(PY) $(P)/09_trail_alignment.py data/intermediate/verify_input_1086.csv $(W)/verify1086 $(W)/1086_meta.parquet
full: tables check survey1086
