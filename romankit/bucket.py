"""Anonymous access to the STScI public Roman bucket and WFI filename parsing."""
from __future__ import annotations
import os, re
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import s3fs

BUCKET_ROOT = "stpubdata/roman/public"

# r<prog:5><plan:2><pass:3><seg:3><obs:3><visit:3>_<exp:4>_wfi<sca:2>_<filter>_<kind>.<ext>
_EXP_RE = re.compile(r"r(\d{5})(\d{2})(\d{3})(\d{3})(\d{3})(\d{3})_(\d{4})_wfi(\d\d)_(f\d+)_(\w+?)\.(\w+)$")


def fs() -> s3fs.S3FileSystem:
    return s3fs.S3FileSystem(anon=True)


def parse_exposure_name(name: str) -> dict | None:
    """Parse a per-exposure (L2 or L4) WFI filename into its fields, or None."""
    m = _EXP_RE.match(os.path.basename(name))
    if not m:
        return None
    keys = "program plan pass_ segment observation visit exposure sca filter kind ext".split()
    d = dict(zip(keys, m.groups()))
    d["visit_id"] = "".join(m.groups()[:6])
    d["exposure_key"] = f"{d['visit_id']}_{d['exposure']}"
    return d


def list_level(pid: int | str, level: str, kind: str | None = None) -> pd.DataFrame:
    """List per-exposure files of a program at level L2/L4, optionally filtered by kind (cal, cat, wcs, segm)."""
    f = fs()
    rows = []
    for x in f.ls(f"{BUCKET_ROOT}/{int(pid)}/{level}", detail=True):
        d = parse_exposure_name(x["name"])
        if d is None or (kind and d["kind"] != kind):
            continue
        d["key"] = x["name"]
        d["size"] = x["size"]
        rows.append(d)
    return pd.DataFrame(rows)


def download(keys, dest_dir: str, threads: int = 16, skip_existing: bool = True) -> list[str]:
    """Download bucket keys to dest_dir (flat). Returns local paths."""
    os.makedirs(dest_dir, exist_ok=True)
    f = fs()

    def one(k):
        out = os.path.join(dest_dir, os.path.basename(k))
        if not (skip_existing and os.path.exists(out) and os.path.getsize(out) > 0):
            f.get(k, out + ".part")
            os.replace(out + ".part", out)
        return out

    with ThreadPoolExecutor(threads) as ex:
        return list(ex.map(one, list(keys)))
