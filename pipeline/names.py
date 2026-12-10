"""Provisional labels used in the write-up (not MPC designations).
Catalog-linked objects not in Pinho's list are identified by their run-internal ids; the jump-flag objects are
named in order of their linked-object index (deterministic for a given input; a full rerun gives the same ids)."""
NEW_CATALOG_OBJECTS = {"RMB-1083-A": "K_final:47", "RMB-1083-B": "K_final:46", "RMB-1083-C": "Kslow_final:94",
                       "RMB-1083-D": "K_final:114", "RMB-1083-E": "K_final:120", "RMB-1083-F": "Kslow_final:127",
                       "RMB-1083-G": "K_final:131"}
FAST_LETTERS = "HIJKLMNOPQRSTUVWXYZ"
FAST_MIN_EXP = 16   # unmatched jump objects with at least this many exposures get a name
