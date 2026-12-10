"""Readers for L4 per-exposure source catalogs (ImageSourceCatalogModel parquet)."""
from __future__ import annotations
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import pyarrow.parquet as pq
from astropy.time import Time

META_KEYS = {
    "start": "roman.meta.exposure.start_time",
    "end": "roman.meta.exposure.end_time",
    "exptime": "roman.meta.exposure.exposure_time",
    "filter": "roman.meta.instrument.optical_element",
    "sca": "roman.meta.instrument.detector",
    "visit_id": "roman.meta.observation.visit_id",
    "exposure": "roman.meta.observation.exposure",
    "ra_ref": "roman.meta.wcsinfo.ra_ref",
    "dec_ref": "roman.meta.wcsinfo.dec_ref",
    "pa_v3": "roman.meta.pointing.pa_v3",
    "s_region": "roman.meta.wcsinfo.s_region",
    "title": "roman.meta.program.title",
    "eng_quality": "roman.meta.exposure.engineering_quality",
    "zp_mjy": "roman.meta.photometry.conversion_megajanskys",
}

DEFAULT_COLS = ["label", "ra", "dec", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err",
                "x_psf", "y_psf", "psf_flux", "psf_flux_err", "psf_gof", "psf_flags",
                "aper02_flux", "kron_abmag", "segment_area", "fwhm", "ellipticity",
                "sharpness", "roundness1", "is_extended", "det_significance",
                "warning_flags", "image_flags", "nn_distance"]


def read_meta(path_or_file, filesystem=None) -> dict:
    """Header metadata of one catalog (reads only the parquet footer)."""
    md = pq.read_metadata(path_or_file, filesystem=filesystem).metadata or {}
    out = {}
    for k, mk in META_KEYS.items():
        v = md.get(mk.encode())
        out[k] = v.decode() if v is not None else None
    for k in ("exptime", "ra_ref", "dec_ref", "pa_v3", "zp_mjy"):
        if out[k] is not None:
            out[k] = float(out[k])
    if out["start"] and out["end"]:
        t0, t1 = Time(out["start"], scale="utc"), Time(out["end"], scale="utc")
        out["mjd_mid"] = float((t0.mjd + t1.mjd) / 2)
    return out


def read_meta_many(paths, filesystem=None, threads: int = 32) -> pd.DataFrame:
    with ThreadPoolExecutor(threads) as ex:
        rows = list(ex.map(lambda p: {"path": p, **read_meta(p, filesystem)}, paths))
    return pd.DataFrame(rows)


def read_catalog(path, columns=DEFAULT_COLS) -> pd.DataFrame:
    t = pq.read_table(path, columns=[c for c in columns if c in pq.read_schema(path).names])
    return t.to_pandas()


def njy_to_abmag(flux_njy):
    """L4 psf_flux / aperture fluxes are in nJy. AB mag = 31.4 - 2.5 log10(f/nJy)."""
    import numpy as np
    return 31.4 - 2.5 * np.log10(flux_njy)
