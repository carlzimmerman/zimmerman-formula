"""The potential W of LINE_LOCAL.md, whose level surfaces are weighed: (1 - l^2 D^2)(D^2 - 1/Lr^2) W = 4 pi G (all matter). Round bodies and waves P_l(cos angle) on them, on shells evenly spaced in ln r; and the W of one soft lump."""
import math
import numpy as np
from scipy.linalg import solve_banded
G = 4.49850e-6
def _solve(r, l, a2, src, vol, out):
    """-(r^2 y')' + l(l+1) y + r^2 y/a2 = src per shell; slope at the outer end -out y"""
    rf = np.sqrt(r[1:] * r[:-1]); c = rf**2 / np.diff(r); n = len(r); d = l * (l + 1) * _w(r) + vol / a2; d[:-1] += c; d[1:] += c; d[-1] += r[-1]**2 * out; d[0] += r[0] * l; A = np.zeros((3, n)); A[0, 1:] = -c; A[1] = d; A[2, :-1] = -c; return solve_banded((1, 1), A, src)
def _w(r): f = np.concatenate([[r[0]], np.sqrt(r[1:] * r[:-1]), [r[-1]]]); return np.diff(f)
def _vol(r): f = np.concatenate([[r[0]], np.sqrt(r[1:] * r[:-1]), [r[-1]]]); return np.diff(f**3) / 3
def smooth(r, l, dm, soft, reach):
    """W on shells r from the matter dm in each shell over 4 pi (for l > 0: times the wave's own profile)"""
    v = _vol(r); V = _solve(r, l, reach**2, -4 * math.pi * G * dm, v, (l + 1) / r[-1] + 1 / reach)
    if not soft: return V
    return _solve(r, l, soft**2, V * v / soft**2, v, (l + 1) / r[-1] + 1 / reach)
def round_(r, m, soft, reach):
    """W and its slope for a round body with all matter m inside r"""
    mf = np.concatenate([[0], np.sqrt(m[1:] * m[:-1]), [m[-1]]]); W = smooth(r, 0, np.diff(mf) / (4 * math.pi), soft, reach); return W, np.gradient(W, np.log(r)) / r
def kern(z, soft, reach):
    """W of one Msun at distance sqrt(z)"""
    d = np.sqrt(z)
    if not soft: return -G * np.exp(-d / reach) / d
    return -G / (1 - (soft / reach)**2) * (np.exp(-d / reach) - np.exp(-d / soft)) / d
if __name__ == '__main__':
    r = np.geomspace(.05, 20000, 6000); b = 3.; m = 1e11 * r**3 / (r * r + b * b)**1.5       # known answer: a soft lump much smaller than l against its W summed over the lump by hand
    for soft, reach in ((5., 200.), (0., 200.), (5., 1e7), (0., 1e7)):
        W = round_(r, m, soft, reach)[0]; s = np.geomspace(.02, 3000, 1500); w = np.gradient(1e11 * s**3 / (s * s + b * b)**1.5, s); mu, wm = np.polynomial.legendre.leggauss(400); o = []
        for R in (12., 60., 300.): o.append(np.interp(math.log(R), np.log(r), W) / np.trapz(w * (kern(R * R + s[:, None]**2 - 2 * R * s[:, None] * mu + 1e-6, soft, reach) @ wm) / 2, s))
        print(f'soft lump, l = {soft:g}, reach {reach:g} kpc: W from the shells over W added up at 12, 60, 300 kpc ' + ' '.join(f'{v:.4f}' for v in o))
