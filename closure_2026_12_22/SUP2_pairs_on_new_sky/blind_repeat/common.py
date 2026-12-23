"""Shared constants and helpers of the blind second program (written from scratch)."""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(ROOT, '_external_data')
STORE = os.path.join(EXT, 'sup2_blind')
CAT = os.path.join(EXT, 'mss1', 'shadow', 'repo', '_external_data',
                   'desi_dr1_bgs_groups_v1.0', 'bgs-groups-dr1-v1.0.fits')
RAW = os.path.join(EXT, 'sup2', 'raw')
FETCHLOG = os.path.join(EXT, 'sup2', 'fetch.log')
KIDS = os.path.join(EXT, 'fsk1', 'sky.npz')
NEED = os.path.join(EXT, 'sup1', 'need.npy')

C_KMS = 299792.458
OM, H0 = 0.3, 70.0
EDGES = np.array([100., 160., 250., 400., 630., 1000.])      # kpc, physical
SHAPE = np.array([17.5, 16.8, 11.7, 7.6, 4.7])                # frozen model shape
ZS = np.array([0.33, 0.505, 0.715, 0.91])                     # source bin means
RESP = np.array([[0.844, 0.778, 0.748, 0.626],                # south Galactic cap
                 [0.836, 0.771, 0.741, 0.621]])               # north Galactic cap
DZ_BEHIND = 0.2

# comoving distance table, Mpc
_zg = np.linspace(0, 1.2, 2401)
_e = 1 / np.sqrt(OM * (1 + _zg) ** 3 + 1 - OM)
_chi = np.concatenate([[0], np.cumsum((_e[1:] + _e[:-1]) / 2 * np.diff(_zg))]) * C_KMS / H0


def chi(z):
    return np.interp(z, _zg, _chi)


def da(z):
    """Angular diameter distance in Mpc."""
    return chi(z) / (1 + np.asarray(z))


def inv_sigcrit(zl):
    """1/Sigma_crit in pc^2/Msun, shape (n, 4); zero where the source bin is not usable."""
    zl = np.atleast_1d(zl)
    dl = da(zl)[:, None]
    ds = da(ZS)[None]
    dls = (chi(ZS)[None] - chi(zl)[:, None]) / (1 + ZS[None])
    # c^2/(4 pi G) in Msun/Mpc, with G in Mpc (km/s)^2 / Msun; 1e12 pc^2 in a Mpc^2
    c2_4pig = C_KMS ** 2 / (4 * np.pi * 4.300917270e-9) / 1e12
    out = np.clip(dls, 0, None) * dl / ds / c2_4pig
    out[(ZS[None] - zl[:, None]) <= DZ_BEHIND] = 0.
    return out


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)


def vec2rd(p):
    p = p / np.linalg.norm(p, axis=1)[:, None]
    return np.degrees(np.arctan2(p[:, 1], p[:, 0])) % 360, np.degrees(np.arcsin(p[:, 2]))


def offset(ra, dec, ang_deg, phi):
    """Point at angular distance ang_deg and angle phi (from east towards north)."""
    v = unit(ra, dec)
    r, d = np.radians(ra), np.radians(dec)
    e = np.stack([-np.sin(r), np.cos(r), 0 * r], 1)
    n = np.stack([-np.sin(d) * np.cos(r), -np.sin(d) * np.sin(r), np.cos(d)], 1)
    a = np.radians(ang_deg)[:, None]
    p = v * np.cos(a) + np.sin(a) * (e * np.cos(phi)[:, None] + n * np.sin(phi)[:, None])
    return vec2rd(p)


def north(ra, dec):
    """1 in the north Galactic cap, 0 in the south."""
    r, d = np.radians(ra), np.radians(dec)
    rp, dp = np.radians(192.85948), np.radians(27.12825)
    return (np.sin(d) * np.sin(dp) + np.cos(d) * np.cos(dp) * np.cos(r - rp) > 0).astype(int)


def in_kids(ra, dec):
    with np.load(KIDS) as s:
        m = s['FRESH'] | s['OLD']
        r0, d0, c = float(s['R0']), float(s['D0']), float(s['C'])
    i = np.floor((ra - r0) / c).astype(int)
    j = np.floor((dec - d0) / c).astype(int)
    ok = (i >= 0) & (i < m.shape[0]) & (j >= 0) & (j < m.shape[1])
    out = np.zeros(len(ra), bool)
    out[ok] = m[i[ok], j[ok]]
    return out


def g2sign():
    """Sign of g2 found on single galaxies (written by check_singles.py)."""
    with open(os.path.join(HERE, 'g2sign.json')) as f:
        return int(json.load(f)['sign'])
