"""Small sky-geometry helpers."""
import numpy as np


def gnomonic(ra, dec, ra0, dec0):
    """Project RA/Dec (deg) onto the tangent plane at (ra0, dec0). Returns xi, eta in arcsec (xi along +RA)."""
    ra, dec = np.radians(ra), np.radians(dec)
    ra0, dec0 = np.radians(ra0), np.radians(dec0)
    cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / cosc
    eta = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    return np.degrees(xi) * 3600.0, np.degrees(eta) * 3600.0


def inverse_gnomonic(xi, eta, ra0, dec0):
    xi, eta = np.radians(np.asarray(xi) / 3600.0), np.radians(np.asarray(eta) / 3600.0)
    ra0, dec0 = np.radians(ra0), np.radians(dec0)
    rho = np.hypot(xi, eta)
    c = np.arctan(rho)
    with np.errstate(invalid="ignore", divide="ignore"):
        dec = np.arcsin(np.cos(c) * np.sin(dec0) + np.where(rho > 0, eta * np.sin(c) * np.cos(dec0) / rho, 0))
    ra = ra0 + np.arctan2(xi * np.sin(c), rho * np.cos(dec0) * np.cos(c) - eta * np.sin(dec0) * np.sin(c))
    return np.degrees(ra) % 360.0, np.degrees(dec)


def ecliptic(ra, dec):
    """ICRS RA/Dec (deg) -> geocentric true-ecliptic lon/lat (deg), via astropy."""
    from astropy.coordinates import SkyCoord, GeocentricTrueEcliptic
    import astropy.units as u
    c = SkyCoord(ra=np.atleast_1d(ra) * u.deg, dec=np.atleast_1d(dec) * u.deg).transform_to(GeocentricTrueEcliptic())
    return c.lon.deg, c.lat.deg


def ecliptic_rate_rotation(ra, dec):
    """Angle (rad) to rotate tangent-plane (xi east, eta north) vectors into (ecliptic lon, lat) at this position."""
    l0, b0 = ecliptic(ra, dec)
    l1, b1 = ecliptic(ra, dec + 1e-3)   # north step
    dl = (l1 - l0) * np.cos(np.radians(b0)); db = b1 - b0
    return float(np.arctan2(dl, db)[0])  # angle of north wrt ecliptic-lat axis
