"""Slope of the reading on direction. Built on the RFS1 second program's tools (same discs, map distances, clean-up)."""
import os, sys, importlib.util
_h = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('rfs', os.path.join(_h, '..', '..', 'RFS1_speed_through_the_cosmos', 'second_program', 's_1_tools.py'))
rfs = importlib.util.module_from_spec(_s); _s.loader.exec_module(rfs)
from s_0_common import GAL
from scipy.stats import chi2
np, pd, SETS, FOOT, fit, redraw, shuffle, unit = rfs.np, rfs.pd, rfs.SETS, rfs.FOOT, rfs.fit, rfs.redraw, rfs.shuffle, rfs.unit
prepare = rfs.prepare; L10 = np.log(10); FL = 0.012; KEYS = ('c40', 'c80', 'p20')

def from_lb(l, b):
    l, b = np.radians([l, b]); return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]) @ GAL
def to_lb(v):
    g = GAL @ v / np.linalg.norm(v); return np.degrees(np.arctan2(g[1], g[0])) % 360, np.degrees(np.arcsin(g[2]))
CLAIM = {'Zhou': (from_lb(175.5, -6.5), 0.37), 'Chang': (from_lb(171.3, -15.4), 0.25)}

def load(name='map.npz'):
    d, M = rfs.load(name); d = rfs.put_speed(d, M)
    for k, (p, _) in CLAIM.items(): d['n' + k] = d[['nx', 'ny', 'nz']].values @ p
    b = np.floor((d.dec.values + 90) / 20).astype(int); w = np.maximum(np.round(360 * np.cos(np.radians(b * 20 - 80)) / 20), 1)
    d['p20'] = b * 100 + np.floor(d.ra.values / 360 * w).astype(int)
    for i, a in enumerate('xyz'): d['f' + a] = d['n' + a] * 60 / d.Dz      # an unknown outside flow: falls as 1 / cz
    d['b'] = np.degrees(np.arcsin(d[['nx', 'ny', 'nz']].values @ GAL[2])); return d, M

def cols(*k): return lambda p: p['q'][list(k)].values

def covs(P, c, k, rng, nb=200, ns=300):
    """Best values and the four spreads (as tables): cubes 40, cubes 80, sky patches, misses dealt again."""
    b, A = fit(P, c); H = np.linalg.pinv(A)[:k]
    C = [np.atleast_2d(np.cov(redraw(P, c, key, rng, nb)[:, :k].T)) for key in KEYS]
    sh = np.array([H @ np.concatenate([shuffle(p['u'], p['g'], rng) for p in P]) for _ in range(ns)])
    return b, np.array(C + [np.atleast_2d(np.cov(sh.T))])

_i = np.arange(4000) + .5; _z = 1 - 2 * _i / 4000; _a = np.pi * (1 + 5 ** .5) * _i
BALL = np.c_[np.sqrt(1 - _z ** 2) * np.cos(_a), np.sqrt(1 - _z ** 2) * np.sin(_a), _z]

def claim_word(D, s, D0):
    e = np.hypot(s, FL * L10); t = np.hypot(e, 0.04)
    return ('RULED OUT' if D0 - D >= 3 * t and D < D0 / 2 else 'CONFIRMED' if abs(D - D0) <= 2 * t and D >= 3 * e else 'CANNOT TELL'), e, (D0 - D) / t

def free_word(d, C, angle=None):
    ch = min(d @ np.linalg.inv(c + FL ** 2 * np.eye(3)) @ d for c in C); pr = chi2.sf(ch, 3)     # smallest of the four: the safest for a claim of a dipole
    ep = np.sqrt(np.max([np.einsum('ij,jk,ik->i', BALL, c, BALL) for c in C], 0) + FL ** 2); up = L10 * (np.abs(BALL @ d) + 2 * ep); i = up.argmax()
    w = 'SAME IN ALL DIRECTIONS, BELOW 10 PER CENT' if pr > .0455 and up[i] < .10 else 'NOT THE SAME' if pr < .0027 and (angle is None or angle < 60) else 'CANNOT TELL'
    return w, ch, pr, up[i], to_lb(BALL[i])

def study(P, rng, extra=('y',), nb=200, ns=300):
    out = {}
    for k in CLAIM:
        b, C = covs(P, cols('n' + k, *extra), 1, rng, nb, ns); out[k] = (b[0] * L10, np.sqrt(C[:, 0, 0]) * L10)
    b, C = covs(P, cols('nx', 'ny', 'nz', *extra), 3, rng, nb, ns); out['free'] = (b[:3], C); return out
def angle(a, b): return np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))
