"""Crude distance classes from apparent ecliptic rates (circular, coplanar, prograde orbits; observer on Earth's orbit).
Good enough to sort MBA / Hilda-Trojan / Centaur / TNO; not an orbit."""
import numpy as np
GM = 4 * np.pi**2   # AU^3/yr^2


def lon_rate_circular(r, elong_deg):
    """Apparent geocentric ecliptic-longitude rate (arcsec/hr) of a circular coplanar prograde orbit of radius r (AU)
    seen at solar elongation elong_deg (eastern or western irrelevant for r>1 when using magnitude convention)."""
    eps = np.radians(elong_deg)
    E = np.array([1.0, 0.0]); vE = np.array([0.0, 2 * np.pi])
    # line of sight direction u at angle eps from the anti-Sun... Sun direction from Earth is -E (angle pi)
    ang = np.pi - eps   # direction of target from Earth (counter-clockwise from +x), eastern elongation
    u = np.array([np.cos(ang), np.sin(ang)])
    # solve |E + d u| = r
    b = 2 * E @ u; c = 1 - r**2
    d = (-b + np.sqrt(b * b - 4 * c)) / 2
    P = E + d * u
    vP = np.sqrt(GM / r) * np.array([-P[1], P[0]]) / r
    rel = vP - vE
    lam_dot = (u[0] * rel[1] - u[1] * rel[0]) / d   # rad/yr
    return np.degrees(lam_dot) * 3600 / (365.25 * 24)


def rate_curve(elong_deg, rgrid=None):
    rgrid = np.geomspace(1.05, 150, 4000) if rgrid is None else rgrid
    return rgrid, np.array([lon_rate_circular(r, elong_deg) for r in rgrid])


def classify_r(r):
    if r is None or not np.isfinite(r): return "unknown"
    if r < 2.0: return "NEA/Hungaria/Mars-crosser-like"
    if r < 3.3: return "main belt"
    if r < 4.5: return "outer MB / Hilda"
    if r < 6.0: return "Jupiter Trojan"
    if r < 30: return "Centaur"
    return "TNO"
