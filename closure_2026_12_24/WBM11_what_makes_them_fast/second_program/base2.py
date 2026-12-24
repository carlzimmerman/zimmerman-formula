"""WBM11, second program: reading the pairs and the relative motion. Information only."""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(ROOT, '_external_data')
OUT = os.path.join(EXT, 'wbm11_second')
K = 4.740470463
A0 = 9.3603e-11
GMSUN = 1.32712440018e20
AU = 1.495978707e11
LISTS = ['U', 'R', 'cU', 'cR', 'N', 'cN']
_z = {}


def _npz(n):
    if n not in _z:
        _z[n] = np.load(os.path.join(EXT, n), allow_pickle=True)
    return _z[n]


def load(L):
    s = _npz('wbm11/stars.npz')
    p = _npz('wbm7/pairs7.npz' if L in ('N', 'cN') else 'wbm_shared/pairs.npz')
    P = {k[len(L) + 1:]: s[k] for k in s.files if k.startswith(L + '|')}
    for k in ('M1_msun', 'M2_msun', 'sep_kAU', 'd_pc', 'v_perp_kms', 'pa_deg', 'q'):
        P[k] = p[L + '_main|' + k]
    return finish(P)


def finish(P):
    M = P['M1_msun'] + P['M2_msun']
    sa = P['sep_kAU'] * 1e3
    P['vc'] = 29.7847 * np.sqrt(M / sa)
    P['gN'] = GMSUN * M / (sa * AU) ** 2
    P['strong'] = P['gN'] > 4 * A0
    P['vt'] = P['v_perp_kms'] / P['vc']
    P['kd'] = K * P['d_pc'] / 1000.          # mas/yr to km/s
    P['plx'] = 1000. / P['d_pc']
    P['theta'] = sa / P['d_pc']
    ea1, ed1, ea2, ed2 = (P[k] for k in ('pmra_error1', 'pmdec_error1', 'pmra_error2', 'pmdec_error2'))
    P['Caa'] = ea1 ** 2 + ea2 ** 2
    P['Cdd'] = ed1 ** 2 + ed2 ** 2
    P['Cad'] = P['pmra_pmdec_corr1'] * ea1 * ed1 + P['pmra_pmdec_corr2'] * ea2 * ed2
    h = np.hypot((P['Caa'] - P['Cdd']) / 2, P['Cad'])
    m = (P['Caa'] + P['Cdd']) / 2
    f = P['kd'] / P['vc']
    P['sa'] = np.sqrt(m + h) * f             # long and short axis over circular speed
    P['sb'] = np.sqrt(np.maximum(m - h, 0)) * f
    P['s'] = np.sqrt(m) * f                  # mean one-axis error over circular speed
    P['ax'] = 0.5 * np.arctan2(2 * P['Cad'], P['Caa'] - P['Cdd'])   # long axis, from east toward north
    P['pa_en'] = np.pi / 2 - np.radians(P['pa_deg'])                # pair direction, same way round
    return P


def cut(P, m):
    return {k: v[m] for k, v in P.items()}


def triad(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    r = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1)
    e = np.stack([-np.sin(a), np.cos(a), 0 * a], 1)
    n = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1)
    return r, e, n


def relmotion(P, rv=True):
    """Star 2 minus star 1, east and north, mas/yr. One common space motion seen in the two directions is taken off.
    Returns corrected (2) and plain (2)."""
    r1, e1, n1 = triad(P['ra1'], P['dec1'])
    r2, e2, n2 = triad(P['ra2'], P['dec2'])
    k = P['kd'][:, None]
    top = np.zeros(len(k))
    w = np.zeros(len(k))
    if rv:
        for i in '12':
            g = np.isfinite(P['radial_velocity' + i]) & np.isfinite(P['radial_velocity_error' + i])
            ww = np.where(g, 1 / np.maximum(np.where(g, P['radial_velocity_error' + i], 1), .2) ** 2, 0)
            top += ww * np.where(g, P['radial_velocity' + i], 0)
            w += ww
    rvm = np.where(w > 0, top / np.where(w > 0, w, 1), 0)
    v1 = k * (P['pmra1'][:, None] * e1 + P['pmdec1'][:, None] * n1)
    v2 = k * (P['pmra2'][:, None] * e2 + P['pmdec2'][:, None] * n2)
    rm = r1 + r2
    rm /= np.linalg.norm(rm, axis=1)[:, None]
    t = (v1 + v2) / 2
    t = t - (t * rm).sum(1)[:, None] * rm
    V = t + rvm[:, None] * rm
    pe = ((V * e2).sum(1) - (V * e1).sum(1)) / k[:, 0]
    pn = ((V * n2).sum(1) - (V * n1).sum(1)) / k[:, 0]
    de = P['pmra2'] - P['pmra1']
    dn = P['pmdec2'] - P['pmdec1']
    return de - pe, dn - pn, de, dn


def finder_limit(P, ux, uy, corr=False):
    """Largest plain difference (mas/yr) the pair finder allows for a motion along the unit direction ux, uy."""
    S = P if ux.ndim == 1 else {k: P[k][:, None] for k in ('Caa', 'Cdd', 'Cad', 'plx', 'theta')}
    c = 2 * S['Cad'] * ux * uy if corr else 0
    sg = np.sqrt(np.maximum(S['Caa'] * ux ** 2 + S['Cdd'] * uy ** 2 + c, 0))
    return 0.44428 * S['plx'] ** 1.5 * S['theta'] ** -0.5 + 2 * sg
