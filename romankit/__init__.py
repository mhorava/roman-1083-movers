"""romankit: small reusable helpers for public Roman WFI data on s3://stpubdata/roman/public/.

Modules
- bucket:   list and download files from the anonymous STScI bucket, parse WFI filenames
- catalogs: read L4 per-exposure source catalogs (parquet) and their header metadata
- skybot:   cone/field queries of known Solar System objects (IMCCE SkyBoT)
- geometry: small sky-geometry helpers (ecliptic coordinates, tangent-plane projection)
"""
