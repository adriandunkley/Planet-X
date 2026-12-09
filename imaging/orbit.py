"""Keplerian propagation from Adrian Dunkley's frozen Planet Nine study."""
from pathlib import Path
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

HERE = Path(__file__).resolve().parent
D2R, R2D = np.pi / 180, 180 / np.pi
EPS = 23.4392911 * D2R
REP = {'index': 5906, 'mass': 7.2, 'a': 602.01, 'e': 0.375, 'inc': 17.01, 'Omega': 95.31, 'varpi': 237.45, 'omega': 142.14, 'M_epoch': 197.97, 'period': 14770.85238910067}

def kepler_E(M, e, tol=1e-12):
    M = np.mod(M, 2 * np.pi); E = np.where(e < 0.8, M, np.pi * np.ones_like(M))
    for _ in range(60):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E = E - dE
        if np.max(np.abs(dE)) < tol: break
    return E

def helio_ecl_xyz(a, e, inc_deg, Om_deg, w_deg, M_deg):
    """Heliocentric ecliptic-J2000 position (AU) from Keplerian elements (arrays ok)."""
    i, O, w = np.asarray(inc_deg) * D2R, np.asarray(Om_deg) * D2R, np.asarray(w_deg) * D2R
    E = kepler_E(np.asarray(M_deg) * D2R, np.asarray(e))
    xp = a * (np.cos(E) - e); yp = a * np.sqrt(1 - e * e) * np.sin(E)
    cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(O), np.sin(O), np.cos(i), np.sin(i)
    x = (cO * cw - sO * sw * ci) * xp + (-cO * sw - sO * cw * ci) * yp
    y = (sO * cw + cO * sw * ci) * xp + (-sO * sw + cO * cw * ci) * yp
    z = (sw * si) * xp + (cw * si) * yp
    return np.stack([x, y, z], -1)

def ecl_to_eq(v):
    c, s = np.cos(EPS), np.sin(EPS)
    return np.stack([v[..., 0], c * v[..., 1] - s * v[..., 2], s * v[..., 1] + c * v[..., 2]], -1)

def eq_to_ecl(v):
    c, s = np.cos(EPS), np.sin(EPS)
    return np.stack([v[..., 0], c * v[..., 1] + s * v[..., 2], -s * v[..., 1] + c * v[..., 2]], -1)

def radec(v):
    r = np.linalg.norm(v, axis=-1)
    return (np.arctan2(v[..., 1], v[..., 0]) * R2D) % 360, np.arcsin(v[..., 2] / r) * R2D, r

def orbit(jd, scale="utc"):
    """J2000 geocentric RA and declination in degrees."""
    t = Time(jd, format="jd", scale=scale).tdb
    mean = REP["M_epoch"] + 360 * (t.jd - 2458270.0) / (365.25 * REP["period"])
    xyz = ecl_to_eq(helio_ecl_xyz(REP["a"], REP["e"], REP["inc"], REP["Omega"], REP["omega"], mean))
    observer = (get_body_barycentric("earth", t).xyz - get_body_barycentric("sun", t).xyz).to_value("au")
    return tuple(map(float, radec(xyz - observer)[:2]))
