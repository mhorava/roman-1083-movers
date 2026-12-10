"""Paths shared by the pipeline scripts. Large files go to $RMA_WORK (default ./work at the repo root)."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
WORK = os.environ.get("RMA_WORK", os.path.join(ROOT, "work"))
DATA = os.path.join(ROOT, "data")
KNOWN = os.path.join(DATA, "known")          # committed JPL Horizons / SkyBoT outputs (external services change)
PINHO = os.path.join(WORK, "pinho")          # Pinho's ROMAN-1083E catalog, fetched by fetch_pinho.py
os.makedirs(WORK, exist_ok=True)


def w(*p):
    return os.path.join(WORK, *p)


def d(*p):
    return os.path.join(DATA, *p)
